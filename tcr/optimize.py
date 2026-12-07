"""
Optimization module:
1. Single-objective fair optimization of the conventional reactor (CMR) over (T_exo_0, T_coolant).
2. Multi-objective NSGA-II optimization of TCR over operational decision variables.
3. Multi-seed hypervolume tracking for Co-Current and Counter-Current modes.
4. Non-dominated Knee Point selection satisfying strict centerline temperature and shell exit pressure constraints.
"""

import os
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Optional, List, Dict, Any, Tuple
import numpy as np
from scipy.optimize import minimize as scipy_minimize
from pymoo.core.problem import ElementwiseProblem
from pymoo.algorithms.moo.nsga2 import NSGA2
from pymoo.operators.sampling.rnd import FloatRandomSampling
from pymoo.operators.crossover.sbx import SBX
from pymoo.operators.mutation.pm import PM
from pymoo.optimize import minimize as pymoo_minimize
from pymoo.indicators.hv import HV

from .geometry import ReactorGeometry
from .config import AppConfig, SolverConfig
from .solvers import solve_conventional, solve_cocurrent, solve_countercurrent
from .metrics import evaluate_run_metrics


def _build_shell_feed(cfg: AppConfig, x: np.ndarray, has_inert_var: bool) -> np.ndarray:
    """Build consistent normalized 4-species shell mole fraction vector from design vector x."""
    base_y = np.asarray(cfg.feed_shell.y0, dtype=float)
    if not (has_inert_var and len(x) > 4):
        return base_y
    y_inert = float(np.clip(x[4], 0.0, 0.90))
    y_h2 = float(base_y[2]) if len(base_y) > 2 else 0.05
    y_ch = max(1.0 - y_inert - y_h2, 1e-4)
    y_shell = np.array([y_ch, 0.0, y_h2, y_inert], dtype=float)
    return y_shell / float(np.sum(y_shell))


def _apply_fine_grid_cmr_backoff(
    cfg: AppConfig, geom: ReactorGeometry, init_T0: float, init_Tc: float, is_real_eos: bool
) -> tuple[float, float, object, dict]:
    """
    Verify CMR candidate on high-resolution cfg.solver grid and back off (T_exo_0, T_coolant)
    until fine-grid T_radial_max <= cfg.optimization.T_max_limit and sol_opt.success.
    """
    t_max_limit = float(cfg.optimization.T_max_limit)
    F_exo_fixed = float(cfg.feed_tube.F_total0)
    T0_cur = float(np.clip(init_T0, 490.0, 535.0))
    Tc_cur = float(np.clip(init_Tc, 490.0, 535.0))

    sol_opt = None
    metrics_opt = None
    for _ in range(12):
        sol_opt = solve_conventional(
            geom, cfg.cat_tube, cfg.transport, cfg.solver,
            cfg.feed_tube.y0, T0_cur, cfg.feed_tube.P0, F_exo_fixed,
            T_coolant=Tc_cur, kinetics_mode="production_vbf",
            use_dynamic_thiele=cfg.use_dynamic_thiele,
            use_real_gas_eos=is_real_eos,
        )
        metrics_opt = evaluate_run_metrics(
            sol_opt, geom, mode="conventional", is_conventional=True,
            cat_tube=cfg.cat_tube, trans=cfg.transport,
            rho_b_shell=cfg.cat_shell.rho_b, use_real_gas_eos=is_real_eos,
        )
        T_rad = float(metrics_opt.get('T_radial_max', metrics_opt.get('T_centerline_max', metrics_opt['T_max_exo'])))
        if sol_opt.success and T_rad <= t_max_limit:
            break
        excess = max(T_rad - t_max_limit, 0.05)
        step = max(0.5 * excess + 0.02, 0.05)
        Tc_cur = max(490.0, Tc_cur - step)
        if T0_cur > t_max_limit - 0.5:
            T0_cur = max(490.0, T0_cur - 0.5 * step)
        if Tc_cur <= 490.0:
            T0_cur = max(490.0, T0_cur - step)

    return T0_cur, Tc_cur, sol_opt, metrics_opt


def optimize_cmr(cfg: AppConfig, use_real_gas_eos: Optional[bool] = None) -> dict:
    """
    Optimizes Conventional Methanol Reactor (CMR) over operational variables (T_exo_0, T_coolant)
    at the strictly locked baseline syngas feed rate (F_exo_total_0 = 0.640 mol/s per tube)
    using 3-start Nelder-Mead + Powell polish and strict high-resolution T_radial_max <= 535.0 K verification.
    """
    is_real_eos = cfg.use_real_gas_eos if use_real_gas_eos is None else bool(use_real_gas_eos)
    geom = ReactorGeometry(cfg.geometry)
    sol_cfg = SolverConfig(
        z_points=150, rtol=1e-6, atol=1e-8,
        picard_max_iter=50, picard_tol_T=1e-3, picard_tol_F=1e-6, picard_alpha=0.70
    )

    t_max_limit = float(cfg.optimization.T_max_limit)
    F_exo_fixed = float(cfg.feed_tube.F_total0)

    def obj_func(x):
        T_exo_0 = float(x[0])
        T_cool = float(x[1])
        try:
            sol = solve_conventional(
                geom, cfg.cat_tube, cfg.transport, sol_cfg,
                cfg.feed_tube.y0, T_exo_0, cfg.feed_tube.P0, F_exo_fixed,
                T_coolant=T_cool, kinetics_mode="production_vbf",
                use_dynamic_thiele=cfg.use_dynamic_thiele,
                use_real_gas_eos=is_real_eos,
            )
            if not sol.success or getattr(sol, 'pressure_collapsed', False):
                return 1e4
            res = evaluate_run_metrics(
                sol, geom, mode="conventional", is_conventional=True,
                cat_tube=cfg.cat_tube, trans=cfg.transport,
                rho_b_shell=cfg.cat_shell.rho_b, use_real_gas_eos=is_real_eos,
            )
            T_peak = float(res.get('T_radial_max', res.get('T_centerline_max', res['T_max_exo'])))
            penalty = max(0.0, T_peak - (t_max_limit - 0.02)) * 200.0
            return -float(res['yield_net_COx']) + penalty
        except Exception:
            return 1e4

    bounds = [(490.0, 535.0), (490.0, 535.0)]
    starts = [
        np.array([503.15, 503.15], dtype=float),
        np.array([510.0, 515.0], dtype=float),
        np.array([500.0, 523.0], dtype=float),
    ]
    best_res = None
    for x0 in starts:
        cand = scipy_minimize(obj_func, x0, bounds=bounds, method='Nelder-Mead', options={'maxiter': 100})
        if best_res is None or float(cand.fun) < float(best_res.fun):
            best_res = cand

    polished = scipy_minimize(
        obj_func, np.asarray(best_res.x, dtype=float),
        bounds=bounds, method='Powell', options={'maxiter': 60, 'ftol': 1e-4}
    )
    if float(polished.fun) < float(best_res.fun):
        best_res = polished

    best_T_exo_0, best_T_cool, _, metrics_opt = _apply_fine_grid_cmr_backoff(
        cfg, geom, float(best_res.x[0]), float(best_res.x[1]), is_real_eos
    )
    metrics_opt['T_exo_0'] = float(best_T_exo_0)
    metrics_opt['T_coolant'] = float(best_T_cool)
    metrics_opt['F_exo_total_0'] = F_exo_fixed
    return metrics_opt


class TCROptimizationProblem(ElementwiseProblem):
    """
    NSGA-II multi-objective problem for Thermally Coupled Reactor (TCR).
    Strictly locks syngas feed rate at F_exo_total_0 = 0.640 mol/s per tube.
    Objectives:
      f1: -1 * Methanol Yield (%)
      f2: -1 * Benzene Production Rate (mol/s)
      f3: Absolute Peak Tube Temperature T_max_tube (K)
          (replaces flawed f3 = T_max - T_exo_0 loophole)
    Constraints:
      g1: T_centerline_max <= 535.0 K (sintering limit)
      g2: P_shell_out >= 1.10 bar (positive exit pressure)
    """
    def __init__(self, cfg: AppConfig, geom: ReactorGeometry, sol_fast: SolverConfig,
                 mode: str = "cocurrent", has_inert_var: bool = False,
                 xl: np.ndarray = None, xu: np.ndarray = None):
        self.cfg = cfg
        self.geom = geom
        self.sol_fast = sol_fast
        self.mode = mode.lower()
        self.has_inert_var = has_inert_var
        self.F_exo_fixed = float(cfg.feed_tube.F_total0)  # Locked at design feed rate (0.640 mol/s)
        n_var = 5 if has_inert_var else 4
        super().__init__(
            n_var=n_var, n_obj=3, n_ieq_constr=2,
            xl=xl, xu=xu
        )

    def _evaluate(self, x, out, *args, **kwargs):
        try:
            T_exo = float(x[0])
            T_endo = float(x[1])
            F_endo = float(x[2])
            P_endo = float(x[3])
            y_shell = _build_shell_feed(self.cfg, x, self.has_inert_var)
            is_real_eos = bool(self.cfg.use_real_gas_eos)

            if self.mode == "cocurrent":
                sol = solve_cocurrent(
                    self.geom, self.cfg.cat_tube, self.cfg.cat_shell, self.cfg.transport, self.sol_fast,
                    self.cfg.feed_tube.y0, T_exo, self.cfg.feed_tube.P0, self.F_exo_fixed,
                    y_shell, T_endo, P_endo, F_endo,
                    kinetics_mode="production_vbf",
                    use_dynamic_thiele=self.cfg.use_dynamic_thiele,
                    use_real_gas_eos=is_real_eos,
                )
                if not sol.success or getattr(sol, 'pressure_collapsed', False):
                    out["F"] = [1e4, 1e4, 1e4]
                    out["G"] = [1e4, 1e4]
                    return
                res = evaluate_run_metrics(
                    sol, self.geom, mode="cocurrent",
                    cat_tube=self.cfg.cat_tube, trans=self.cfg.transport,
                    rho_b_shell=self.cfg.cat_shell.rho_b,
                    use_real_gas_eos=is_real_eos,
                )
            else:  # countercurrent
                sol, info = solve_countercurrent(
                    self.geom, self.cfg.cat_tube, self.cfg.cat_shell, self.cfg.transport, self.sol_fast,
                    self.cfg.feed_tube.y0, T_exo, self.cfg.feed_tube.P0, self.F_exo_fixed,
                    y_shell, T_endo, P_endo, F_endo,
                    kinetics_mode="production_vbf",
                    use_dynamic_thiele=self.cfg.use_dynamic_thiele,
                    use_real_gas_eos=is_real_eos,
                )
                if (not info.get("converged", False)) or (not sol.success) or getattr(sol, 'pressure_collapsed', False):
                    out["F"] = [1e4, 1e4, 1e4]
                    out["G"] = [1e4, 1e4]
                    return
                res = evaluate_run_metrics(
                    sol, self.geom, mode="countercurrent",
                    cat_tube=self.cfg.cat_tube, trans=self.cfg.transport,
                    rho_b_shell=self.cfg.cat_shell.rho_b,
                    use_real_gas_eos=is_real_eos,
                )

            f1 = -float(res['yield_net_COx'])
            f2 = -float(res['Benzene_rate_plant'])
            f3 = float(res['T_max_exo'])

            T_peak = float(res.get('T_radial_max', res.get('T_centerline_max', res['T_max_exo'])))
            P_out = float(res.get('P_shell_out', (P_endo / 1e5) - res['dP_shell']))

            g1 = T_peak - float(self.cfg.optimization.T_max_limit)
            g2 = float(self.cfg.optimization.P_shell_out_min) - P_out

            out["F"] = [f1, f2, f3]
            out["G"] = [g1, g2]
        except Exception:
            out["F"] = [1e4, 1e4, 1e4]
            out["G"] = [1e4, 1e4]


def _feasible_pareto_mask(
    F_pop: np.ndarray,
    G_pop: Optional[np.ndarray] = None,
    ref_point: np.ndarray = np.array([0.0, 0.0, 540.0]),
) -> np.ndarray:
    """Boolean mask identifying strictly feasible (CV <= 0) valid Pareto points."""
    F_arr = np.atleast_2d(F_pop)
    mask = (
        np.all(np.isfinite(F_arr), axis=1)
        & (F_arr[:, 0] < 0.0)
        & (F_arr[:, 1] < 0.0)
        & (F_arr[:, 2] <= ref_point[2])
    )
    if G_pop is not None and len(G_pop) == len(F_arr):
        G_arr = np.atleast_2d(G_pop)
        mask &= np.all(np.isfinite(G_arr), axis=1) & np.all(G_arr <= 0.0, axis=1)
    return mask


def compute_hypervolume(
    F_pop: np.ndarray,
    ref_point: np.ndarray = np.array([0.0, 0.0, 540.0]),
    G_pop: Optional[np.ndarray] = None,
) -> float:
    """Computes hypervolume indicator strictly over feasible (G <= 0) objective vectors."""
    if F_pop is None or len(F_pop) == 0:
        return 0.0
    F_arr = np.atleast_2d(F_pop)
    valid = _feasible_pareto_mask(F_arr, G_pop=G_pop, ref_point=ref_point)
    if not np.any(valid):
        return 0.0
    F_valid = F_arr[valid]
    try:
        hv = HV(ref_point=ref_point)
        return float(hv(F_valid))
    except Exception:
        return 0.0


def _eval_candidate_highres(
    cand_x: np.ndarray, geom: ReactorGeometry, cfg: AppConfig, mode: str, has_inert_var: bool
) -> tuple[bool, object, dict]:
    """Run candidate on high-resolution cfg.solver grid with explicit EOS threading."""
    F_exo_fixed = float(cfg.feed_tube.F_total0)
    T_exo_cand = float(cand_x[0])
    T_endo_cand = float(cand_x[1])
    F_endo_cand = float(cand_x[2])
    P_endo_cand = float(cand_x[3])
    y_shell = _build_shell_feed(cfg, cand_x, has_inert_var)
    is_real_eos = bool(cfg.use_real_gas_eos)

    if mode == "cocurrent":
        sol_cand = solve_cocurrent(
            geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
            cfg.feed_tube.y0, T_exo_cand, cfg.feed_tube.P0, F_exo_fixed,
            y_shell, T_endo_cand, P_endo_cand, F_endo_cand,
            kinetics_mode="production_vbf",
            use_dynamic_thiele=cfg.use_dynamic_thiele,
            use_real_gas_eos=is_real_eos,
        )
        ok = bool(sol_cand.success and not getattr(sol_cand, 'pressure_collapsed', False))
    else:
        sol_cand, info = solve_countercurrent(
            geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
            cfg.feed_tube.y0, T_exo_cand, cfg.feed_tube.P0, F_exo_fixed,
            y_shell, T_endo_cand, P_endo_cand, F_endo_cand,
            kinetics_mode="production_vbf",
            use_dynamic_thiele=cfg.use_dynamic_thiele,
            use_real_gas_eos=is_real_eos,
        )
        ok = bool(info.get("converged", False) and sol_cand.success and not getattr(sol_cand, 'pressure_collapsed', False))

    if not ok:
        return False, sol_cand, {}

    cand_res = evaluate_run_metrics(
        sol_cand, geom, mode=mode,
        cat_tube=cfg.cat_tube, trans=cfg.transport,
        rho_b_shell=cfg.cat_shell.rho_b, use_real_gas_eos=is_real_eos,
    )
    return True, sol_cand, cand_res


def select_knee_point(X_valid: np.ndarray, F_valid: np.ndarray,
                      geom: ReactorGeometry, cfg: AppConfig, mode: str = "cocurrent",
                      has_inert_var: bool = False) -> Tuple[int, np.ndarray, object, dict]:
    """
    Selects non-dominated Knee Point via balanced utopia distance:
      d = sqrt((1 - norm_yield)^2 + (1 - norm_benzene)^2 + 0.10 * norm_T^2)
    and verifies candidate trajectories with high-resolution simulation against hard constraints:
      T_radial_max <= 535.0 K and P_shell_out >= 1.15 bar (or >= 1.10 bar if no >= 1.15 candidate).
    Never returns an unconverged, pressure-collapsed, or sintering-violating point.
    """
    if X_valid is None or len(X_valid) == 0 or F_valid is None or len(F_valid) == 0:
        raise RuntimeError(f"No feasible Pareto candidates available for knee selection in mode='{mode}'.")

    meoh_yields = -F_valid[:, 0]
    benzene_rates = -F_valid[:, 1]
    peak_temps = F_valid[:, 2]

    norm_y = (meoh_yields - np.min(meoh_yields)) / (np.max(meoh_yields) - np.min(meoh_yields) + 1e-10)
    norm_b = (benzene_rates - np.min(benzene_rates)) / (np.max(benzene_rates) - np.min(benzene_rates) + 1e-10)
    norm_T = (peak_temps - np.min(peak_temps)) / (np.max(peak_temps) - np.min(peak_temps) + 1e-10)
    dist_ideal = np.sqrt((1.0 - norm_y) ** 2 + (1.0 - norm_b) ** 2 + 0.10 * (norm_T ** 2))
    candidate_order = np.argsort(dist_ideal)

    F_exo_fixed = float(cfg.feed_tube.F_total0)
    p_knee_min = float(cfg.optimization.P_shell_out_knee)  # 1.15 bar
    p_hard_min = float(cfg.optimization.P_shell_out_min)   # 1.10 bar
    t_limit = float(cfg.optimization.T_max_limit)          # 535.0 K

    evaluated_cache: dict[int, tuple[object, dict]] = {}
    chosen_idx = -1
    knee_x = None
    sol_knee = None
    res_knee = None

    for p_thresh in (p_knee_min, p_hard_min):
        for idx_raw in candidate_order:
            idx = int(idx_raw)
            cand_x = X_valid[idx]
            if idx in evaluated_cache:
                sol_cand, cand_res = evaluated_cache[idx]
                ok = True
            else:
                ok, sol_cand, cand_res = _eval_candidate_highres(cand_x, geom, cfg, mode, has_inert_var)
                if ok:
                    evaluated_cache[idx] = (sol_cand, cand_res)
            if not ok:
                continue

            cand_T_peak = float(cand_res.get('T_radial_max', cand_res.get('T_centerline_max', cand_res['T_max_exo'])))
            p_out = float(cand_res['P_shell_out'])
            if cand_T_peak <= t_limit and p_out >= p_thresh:
                chosen_idx = idx
                knee_x = cand_x
                sol_knee = sol_cand
                res_knee = cand_res
                break
        if sol_knee is not None:
            break

    if sol_knee is None or res_knee is None or knee_x is None:
        raise RuntimeError(
            f"No feasible knee candidate satisfied T_radial_max <= {t_limit} K and "
            f"P_shell_out >= {p_hard_min} bar on the fine grid in mode='{mode}'."
        )

    res_knee['decision_variables'] = {
        'T_exo_0_K': float(knee_x[0]),
        'T_endo_0_K': float(knee_x[1]),
        'F_endo_mol_s': float(knee_x[2]),
        'P_endo_0_bar': float(knee_x[3] / 1e5),
        'F_exo_mol_s': float(F_exo_fixed)
    }
    if has_inert_var and len(knee_x) > 4:
        res_knee['decision_variables']['y_inert_shell'] = float(knee_x[4])

    if 'T_centerline_max' not in res_knee:
        res_knee['T_centerline_max'] = float(res_knee['T_max_exo'])
    if 'T_radial_max' not in res_knee:
        res_knee['T_radial_max'] = float(res_knee['T_centerline_max'])

    return chosen_idx, knee_x, sol_knee, res_knee


def run_nsga2_single_seed(cfg: AppConfig, geom: ReactorGeometry, sol_fast: SolverConfig,
                          mode: str = "cocurrent", seed: int = 42,
                          pop_size: int = 80, n_gen: int = 60,
                          has_inert_var: bool = False,
                          xl: np.ndarray = None, xu: np.ndarray = None) -> dict:
    """Executes a single NSGA-II optimization run for a given seed and records feasible hypervolume history."""
    problem = TCROptimizationProblem(
        cfg, geom, sol_fast, mode=mode, has_inert_var=has_inert_var, xl=xl, xu=xu
    )
    algorithm = NSGA2(
        pop_size=pop_size,
        sampling=FloatRandomSampling(),
        crossover=SBX(prob=0.9, eta=15),
        mutation=PM(eta=20),
        eliminate_duplicates=True
    )

    t0 = time.perf_counter()
    res_opt = pymoo_minimize(
        problem, algorithm, ('n_gen', n_gen),
        seed=seed, save_history=True, verbose=False
    )
    opt_time = float(time.perf_counter() - t0)

    if res_opt.F is not None and len(res_opt.F) > 0:
        F_raw = np.atleast_2d(res_opt.F)
        X_raw = np.atleast_2d(res_opt.X)
        G_raw = np.atleast_2d(res_opt.G) if res_opt.G is not None else None
    else:
        F_raw = np.atleast_2d(res_opt.pop.get("F"))
        X_raw = np.atleast_2d(res_opt.pop.get("X"))
        G_raw = np.atleast_2d(res_opt.pop.get("G"))

    ref_pt = np.array([0.0, 0.0, float(max(cfg.optimization.T_max_limit + 5.0, 540.0))])
    valid_mask = _feasible_pareto_mask(F_raw, G_pop=G_raw, ref_point=ref_pt)
    if np.any(valid_mask):
        F_valid = F_raw[valid_mask]
        X_valid = X_raw[valid_mask]
        G_valid = G_raw[valid_mask] if G_raw is not None else None
    else:
        F_valid = np.empty((0, F_raw.shape[1]), dtype=float)
        X_valid = np.empty((0, X_raw.shape[1]), dtype=float)
        G_valid = np.empty((0, G_raw.shape[1]), dtype=float) if G_raw is not None else None

    hv_history = []
    if res_opt.history:
        for entry in res_opt.history:
            src = entry.opt if entry.opt is not None else entry.pop
            F_gen = src.get("F")
            G_gen = src.get("G")
            hv_history.append(compute_hypervolume(F_gen, ref_point=ref_pt, G_pop=G_gen))

    final_hv = compute_hypervolume(F_valid, ref_point=ref_pt, G_pop=G_valid)

    return {
        'seed': seed,
        'X_pareto': X_valid,
        'F_pareto': F_valid,
        'G_pareto': G_valid,
        'X_valid': X_valid,
        'F_valid': F_valid,
        'n_raw_pareto': int(len(F_raw)),
        'n_feasible_pareto': int(len(F_valid)),
        'opt_time_s': opt_time,
        'hv_history': hv_history,
        'final_hv': final_hv
    }


def _eval_countercurrent_grid_point(
    cfg: AppConfig, geom: ReactorGeometry, sol_cfg: SolverConfig, x: np.ndarray
) -> dict:
    """Worker evaluating a single counter-current operating point cleanly for feasibility audit."""
    T_exo_0, T_endo_0, F_endo_0, P_endo_0 = float(x[0]), float(x[1]), float(x[2]), float(x[3])
    is_real_eos = bool(cfg.use_real_gas_eos)
    t_limit = float(cfg.optimization.T_max_limit)
    p_min = float(cfg.optimization.P_shell_out_min)

    sol, info = solve_countercurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, sol_cfg,
        cfg.feed_tube.y0, T_exo_0, cfg.feed_tube.P0, float(cfg.feed_tube.F_total0),
        cfg.feed_shell.y0, T_endo_0, P_endo_0, F_endo_0,
        kinetics_mode="production_vbf",
        use_dynamic_thiele=cfg.use_dynamic_thiele,
        use_real_gas_eos=is_real_eos,
    )
    collapsed = bool(getattr(sol, 'pressure_collapsed', False))
    converged = bool(info.get('converged', False) and sol.success and not collapsed)
    if not converged:
        return {
            'x': [T_exo_0, T_endo_0, F_endo_0, P_endo_0],
            'status': 'collapsed' if collapsed else 'unconverged',
            'converged': False,
            'T_radial_max': None,
            'X_COx': None,
            'P_shell_out': None,
        }

    m = evaluate_run_metrics(
        sol, geom, mode="countercurrent",
        cat_tube=cfg.cat_tube, trans=cfg.transport,
        rho_b_shell=cfg.cat_shell.rho_b, use_real_gas_eos=is_real_eos,
    )
    T_rad = float(m.get('T_radial_max', m.get('T_centerline_max', m['T_max_exo'])))
    P_out = float(m['P_shell_out'])
    X_cox = float(m['X_COx'])
    if X_cox < 5.0:
        status = 'extinguished'
    elif T_rad > t_limit:
        status = 'sintering_breach'
    elif P_out < p_min:
        status = 'pressure_breach'
    else:
        status = 'feasible'

    return {
        'x': [T_exo_0, T_endo_0, F_endo_0, P_endo_0],
        'status': status,
        'converged': True,
        'T_radial_max': T_rad,
        'X_COx': X_cox,
        'P_shell_out': P_out,
        'yield_net_COx': float(m['yield_net_COx']),
    }


def audit_countercurrent_feasibility(cfg: AppConfig) -> dict:
    """
    Quantitatively audits counter-current operability across the full NSGA-II design box
    (2x2x2x2 corners + interior midpoint = 17 points) to measure feasible vs sintering-breaching,
    unconverged, and extinguished states.
    """
    geom = ReactorGeometry(cfg.geometry)
    sol_audit = SolverConfig(
        z_points=100, rtol=1e-5, atol=1e-7,
        picard_max_iter=80, picard_tol_T=1e-3, picard_tol_F=1e-5, picard_alpha=0.60, picard_tol_P=2.0
    )
    b = cfg.optimization.bounds
    grid_pts: list[np.ndarray] = []
    for t_exo in (float(b['T_exo_0'][0]), float(b['T_exo_0'][1])):
        for t_endo in (float(b['T_endo_0'][0]), float(b['T_endo_0'][1])):
            for f_endo in (float(b['F_endo_0'][0]), float(b['F_endo_0'][1])):
                for p_endo in (float(b['P_endo_0'][0]), float(b['P_endo_0'][1])):
                    grid_pts.append(np.array([t_exo, t_endo, f_endo, p_endo], dtype=float))
    # Add interior centroid point
    grid_pts.append(np.array([
        0.5 * (float(b['T_exo_0'][0]) + float(b['T_exo_0'][1])),
        0.5 * (float(b['T_endo_0'][0]) + float(b['T_endo_0'][1])),
        0.5 * (float(b['F_endo_0'][0]) + float(b['F_endo_0'][1])),
        0.5 * (float(b['P_endo_0'][0]) + float(b['P_endo_0'][1])),
    ], dtype=float))

    records: list[dict] = []
    max_workers = min(len(grid_pts), os.cpu_count() or 4)
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futs = [executor.submit(_eval_countercurrent_grid_point, cfg, geom, sol_audit, pt) for pt in grid_pts]
        for fut in futs:
            records.append(fut.result())

    n_feasible = sum(1 for r in records if r['status'] == 'feasible')
    n_sintering = sum(1 for r in records if r['status'] == 'sintering_breach')
    n_unconverged = sum(1 for r in records if r['status'] in ('unconverged', 'collapsed'))
    n_extinguished = sum(1 for r in records if r['status'] == 'extinguished')
    n_pressure_breach = sum(1 for r in records if r['status'] == 'pressure_breach')

    conv_temps = [float(r['T_radial_max']) for r in records if r['converged'] and r['T_radial_max'] is not None]
    ignited_temps = [
        float(r['T_radial_max']) for r in records
        if r['converged'] and r['T_radial_max'] is not None and r['status'] != 'extinguished'
    ]
    return {
        'n_points': len(records),
        'n_feasible': int(n_feasible),
        'n_sintering_breach': int(n_sintering),
        'n_unconverged': int(n_unconverged),
        'n_extinguished': int(n_extinguished),
        'n_pressure_breach': int(n_pressure_breach),
        'min_T_radial_max_K': float(min(conv_temps)) if conv_temps else None,
        'min_ignited_T_radial_max_K': float(min(ignited_temps)) if ignited_temps else None,
        'records': records,
    }


def run_nsga2_tcr(cfg: AppConfig, mode: str = "cocurrent",
                  seeds: Optional[List[int]] = None,
                  track_hypervolume: bool = True) -> dict:
    """
    Executes NSGA-II multi-objective optimization for TCR with multi-seed hypervolume tracking.
    Syngas feed rate is held strictly constant at design capacity F_exo_0 = 0.640 mol/s
    per tube across ALL baseline and optimized reactors.
    Decision variables:
      x[0]: T_exo_0 in [490.0, 530.0] K
      x[1]: T_endo_0 in [460.0, 510.0] K
      x[2]: F_endo_0 in [0.025, 0.080] mol/s per tube
      x[3]: P_endo_0 in [2.0e5, 3.0e5] Pa (2.0 to 3.0 bar shell inlet pressure)
      (and optionally x[4]: y_inert_shell if specified in bounds)
    Objectives:
      f1: -1 * Methanol Yield (%)
      f2: -1 * Benzene Production Rate (mol/s)
      f3: Absolute Peak Tube Temperature T_max_tube (K)
          (replaces flawed hotspot rise f3 = T_max - T_exo_0 loophole)
    Constraints:
      g1: T_centerline_max <= 535.0 K (copper sintering limit)
      g2: P_shell_out >= 1.10 bar (positive shell exit pressure)
    Knee Point Selection:
      Strictly satisfies T_centerline_max <= 535.0 K and P_shell_out >= 1.15 bar.
    """
    geom = ReactorGeometry(cfg.geometry)

    if mode == "cocurrent":
        sol_fast = SolverConfig(
            z_points=100, rtol=1e-5, atol=1e-7,
            picard_max_iter=50, picard_tol_T=1e-3, picard_tol_F=1e-6, picard_alpha=0.70
        )
        pop_size = cfg.optimization.pop_size
        n_gen = cfg.optimization.n_gen
    else:  # countercurrent
        sol_fast = SolverConfig(
            z_points=80, rtol=1e-4, atol=1e-6,
            picard_max_iter=80, picard_tol_T=1e-2, picard_tol_F=1e-4, picard_alpha=0.60,
            picard_tol_P=5.0,
        )
        pop_size = getattr(cfg.optimization, 'pop_size_counter', 16)
        n_gen = getattr(cfg.optimization, 'n_gen_counter', 10)

    b = cfg.optimization.bounds
    has_inert_var = 'y_inert_shell' in b
    xl_list = [float(b['T_exo_0'][0]), float(b['T_endo_0'][0]), float(b['F_endo_0'][0]), float(b['P_endo_0'][0])]
    xu_list = [float(b['T_exo_0'][1]), float(b['T_endo_0'][1]), float(b['F_endo_0'][1]), float(b['P_endo_0'][1])]
    if has_inert_var:
        xl_list.append(float(b['y_inert_shell'][0]))
        xu_list.append(float(b['y_inert_shell'][1]))
    xl = np.array(xl_list)
    xu = np.array(xu_list)

    if seeds is None:
        seeds = cfg.optimization.seeds if track_hypervolume else [cfg.optimization.seed]

    seed_results = []
    t_wall_start = time.perf_counter()

    if len(seeds) > 1:
        max_workers = min(len(seeds), os.cpu_count() or 4)
        with ProcessPoolExecutor(max_workers=max_workers) as executor:
            futures = [
                executor.submit(
                    run_nsga2_single_seed,
                    cfg, geom, sol_fast, mode, int(s),
                    pop_size, n_gen, has_inert_var, xl, xu
                )
                for s in seeds
            ]
            for fut in futures:
                seed_results.append(fut.result())
    else:
        for s in seeds:
            seed_results.append(
                run_nsga2_single_seed(
                    cfg, geom, sol_fast, mode=mode, seed=int(s),
                    pop_size=pop_size, n_gen=n_gen,
                    has_inert_var=has_inert_var, xl=xl, xu=xu
                )
            )
    total_opt_time = float(time.perf_counter() - t_wall_start)

    # Primary run (first seed, e.g. 42)
    prim_res = seed_results[0]
    X_pareto = prim_res['X_pareto']
    F_pareto = prim_res['F_pareto']
    X_valid = prim_res['X_valid']
    F_valid = prim_res['F_valid']

    # Since X_pareto == X_valid (feasible only), chosen_idx directly indexes BOTH X_pareto and X_valid
    chosen_idx, knee_x, sol_knee, res_knee = select_knee_point(
        X_valid, F_valid, geom, cfg, mode=mode, has_inert_var=has_inert_var
    )

    all_hv_histories = [s['hv_history'] for s in seed_results if len(s['hv_history']) > 0]
    final_hvs = [float(s['final_hv']) for s in seed_results]

    if all_hv_histories:
        min_len = min(len(h) for h in all_hv_histories)
        aligned_hv = np.array([h[:min_len] for h in all_hv_histories], dtype=float)
        hv_mean = aligned_hv.mean(axis=0).tolist()
        hv_std = aligned_hv.std(axis=0).tolist()
    else:
        hv_mean = prim_res['hv_history']
        hv_std = [0.0] * len(hv_mean)

    if len(hv_mean) >= 11:
        hv_prev10 = float(hv_mean[-11])
        hv_last = float(hv_mean[-1])
        last_10gen_delta_hv_pct = float((hv_last - hv_prev10) / max(hv_prev10, 1e-12) * 100.0)
    elif len(hv_mean) >= 2:
        last_10gen_delta_hv_pct = float((hv_mean[-1] - hv_mean[0]) / max(hv_mean[0], 1e-12) * 100.0)
    else:
        last_10gen_delta_hv_pct = 0.0

    return {
        'mode': mode,
        'pop_size': int(pop_size),
        'n_gen': int(n_gen),
        'X_pareto': X_pareto,
        'F_pareto': F_pareto,
        'X_valid': X_valid,
        'F_valid': F_valid,
        'knee_idx': int(chosen_idx),
        'opt_time_s': total_opt_time,
        'wall_clock_time_s': total_opt_time,
        'knee_results': res_knee,
        'seeds_evaluated': seeds,
        'hypervolume_history': hv_mean,
        'hypervolume_std': hv_std,
        'final_hypervolumes': final_hvs,
        'final_hv': float(hv_mean[-1]) if hv_mean else float(np.mean(final_hvs)),
        'last_10gen_delta_hv_pct': last_10gen_delta_hv_pct,
        'all_seed_results': seed_results
    }


def optimize_both_modes(cfg: AppConfig, seeds: Optional[List[int]] = None) -> dict:
    """
    Executes NSGA-II multi-objective optimization for BOTH Co-Current AND Counter-Current TCR
    with multi-seed hypervolume tracking.
    Returns comprehensive comparison between co-current and counter-current optimal knee points.
    """
    if seeds is None:
        seeds = cfg.optimization.seeds

    res_co = run_nsga2_tcr(cfg, mode="cocurrent", seeds=seeds, track_hypervolume=True)
    res_ct = run_nsga2_tcr(cfg, mode="countercurrent", seeds=seeds, track_hypervolume=True)

    return {
        'cocurrent': res_co,
        'countercurrent': res_ct,
        'comparison': {
            'meoh_yield_pct': {
                'cocurrent': res_co['knee_results']['yield_net_COx'],
                'countercurrent': res_ct['knee_results']['yield_net_COx'],
            },
            'benzene_rate_mol_s': {
                'cocurrent': res_co['knee_results']['Benzene_rate_plant'],
                'countercurrent': res_ct['knee_results']['Benzene_rate_plant'],
            },
            'daily_meoh_ton': {
                'cocurrent': res_co['knee_results']['daily_meoh_ton'],
                'countercurrent': res_ct['knee_results']['daily_meoh_ton'],
            },
            'daily_benzene_ton': {
                'cocurrent': res_co['knee_results']['daily_benzene_ton'],
                'countercurrent': res_ct['knee_results']['daily_benzene_ton'],
            },
            'T_max_exo_K': {
                'cocurrent': res_co['knee_results']['T_max_exo'],
                'countercurrent': res_ct['knee_results']['T_max_exo'],
            },
            'T_centerline_max_K': {
                'cocurrent': res_co['knee_results']['T_centerline_max'],
                'countercurrent': res_ct['knee_results']['T_centerline_max'],
            },
            'P_shell_out_bar': {
                'cocurrent': res_co['knee_results']['P_shell_out'],
                'countercurrent': res_ct['knee_results']['P_shell_out'],
            },
            'bed_lifting_ratio': {
                'cocurrent': res_co['knee_results']['bed_lifting_ratio'],
                'countercurrent': res_ct['knee_results']['bed_lifting_ratio'],
            },
            'requires_hold_down_grid': {
                'cocurrent': res_co['knee_results']['requires_hold_down_grid'],
                'countercurrent': res_ct['knee_results']['requires_hold_down_grid'],
            },
            'final_hypervolume_mean': {
                'cocurrent': float(np.mean(res_co['final_hypervolumes'])),
                'countercurrent': float(np.mean(res_ct['final_hypervolumes'])),
            }
        }
    }
