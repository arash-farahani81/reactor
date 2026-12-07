"""
Benchmark module against Khademi et al. (2009).
Implements exact operating conditions (Tables 6-9) under two sub-modes:
1. 'khademi_literal': Graaf (1988) kinetics + Khademi Table 4 dehydrogenation Kp with
   endothermic minus sign restored (Table 4 literally prints +3190/T; testing -3190/T isolates
   the 7.7x van 't Hoff slope typo giving Kp ~ 1e32 Pa^3).
2. 'khademi_thermo': Graaf (1988) kinetics + exact Kirchhoff thermodynamically consistent Kp.

Also evaluates:
- Intraparticle diffusion effectiveness factor sensitivities for tube (eta_exo) and shell (eta_endo).
- Axial Thiele modulus Phi(z) and dynamic effectiveness factor eta(z) profiles.
- Theoretical Methanol Yield Ceiling (Optimal Temperature Profile - OTP & Best Isothermal).
- Real-Gas Peng-Robinson EOS vs. Ideal-Gas comparison.
"""

from typing import Dict, Any, Optional
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize, minimize_scalar

from .geometry import ReactorGeometry
from .config import AppConfig, GeometryConfig, CatalystBedConfig, SolverConfig
from .solvers import (
    solve_conventional, solve_cocurrent, calc_tube_kinetics_radial_quadrature, SPECIES_TUBE
)
from .metrics import evaluate_run_metrics, calc_centerline_temp
from .kinetics import (
    set_itoh_benchmark_mode,
    get_itoh_benchmark_mode,
    calc_axial_thiele_profile,
    kinetics_vbf_production,
)
from .thermo import (
    R_GAS,
    MW,
    calc_cp_species,
    calc_dH_rxn_meoh,
    calc_dH_rxn_rwgs,
    calc_compressibility_factor_pr,
    calc_pr_eos,
    calc_K_phi,
)
from .transport import calc_ergun_dp, calc_hw_tube


def _extract_eq28_and_net_yields(sol: object, metrics: Dict[str, Any]) -> tuple[float, float]:
    """
    Returns (yield_eq28_gross_pct, yield_net_pct):
    - Gross Khademi Eq. 28 definition: F_MeOH_out / (F_CO_in + F_CO2_in) * 100.0
    - Net COx-based yield definition: (F_MeOH_out - F_MeOH_in) / (F_CO_in + F_CO2_in) * 100.0
    """
    F_co2_in = float(sol.y[1, 0])
    F_co_in = float(sol.y[2, 0])
    F_meoh_out = float(sol.y[3, -1])
    denom_cox = max(F_co2_in + F_co_in, 1e-15)
    yield_eq28_gross = float(F_meoh_out / denom_cox * 100.0)
    yield_net = float(metrics["yield_net_COx"])
    return yield_eq28_gross, yield_net


def run_otp_and_eos_audit(
    base_cfg: AppConfig,
    T0_eos: float = 505.0,
    T_cool_eos: float = 500.0,
    tcr_knee_vars: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """
    Computes:
    1. Theoretical Methanol Yield Ceiling (Optimal Temperature Profile - OTP & Best Isothermal)
       using VBF kinetics on the tube side (L, P0, F0, y0 from base_cfg, ceiling T_max = 535.0 K)
       for eta_exo in [0.35, 1.0].
    2. Full Dual Real-Gas Peng-Robinson EOS vs. Ideal-Gas comparison on BOTH CMR_opt
       (T0_eos, T_cool_eos) AND TCR_knee across all 3 levels:
         (a) Ideal Gas (use_real_gas_eos=False)
         (b) PR-EOS Equilibrium/Hydrodynamic Only (use_real_gas_eos=True, full_fugacity_vbf=False)
         (c) PR-EOS Full Fugacity (use_real_gas_eos=True, full_fugacity_vbf=True)
       with eta_exo = 0.35, plus representative inlet/hotspot phi_i, K_phi1, K_phi2, and kij = 0.0.
    """
    geom = ReactorGeometry(base_cfg.geometry)
    cat_tube = base_cfg.cat_tube
    trans = base_cfg.transport

    feed_prod = getattr(base_cfg, "feed_exo", base_cfg.feed_tube)
    L = float(geom.L)
    P0 = float(feed_prod.P0)
    F0 = float(feed_prod.F_total0)
    y0 = np.asarray(feed_prod.y0, dtype=float)

    F_init = y0 * F0
    F_co2_in = float(F_init[1])
    F_co_in = float(F_init[2])
    F_meoh_in = float(F_init[3])
    denom_cox = max(F_co_in + F_co2_in, 1e-15)
    S0_tube = np.concatenate([F_init, [P0]])

    def _eval_prescribed_T_profile(
        T_nodes: np.ndarray,
        eta_val: float,
        enforce_radial_cl: bool = False,
        cat_override: Optional[CatalystBedConfig] = None,
    ) -> tuple[float, float, float]:
        """
        Integrates the 8 tube mass/momentum ODEs (F_exo[0:7], P_exo) from z = 0 to L
        with T_exo(z) linearly interpolated from T_nodes across [0, L].
        Returns (net_yield_pct, eq28_yield_pct, T_peak_K).
        When enforce_radial_cl=True, evaluates 2-pt Gauss-Legendre radial kinetics and returns
        max_z T_radial(z) including parabolic centerline excursion q_v * R_in^2 / (8 * k_er).
        """
        nodes = np.asarray(T_nodes, dtype=float).ravel()
        z_nodes = np.linspace(0.0, L, len(nodes))
        dT_dz_nodes = np.diff(nodes) / max(z_nodes[1] - z_nodes[0], 1e-9) if len(nodes) > 1 else np.array([0.0])
        cat_eff = cat_override if cat_override is not None else CatalystBedConfig(
            dp=cat_tube.dp, rho_b=cat_tube.rho_b, eps=cat_tube.eps, eta=eta_val
        )

        def _interp_dTdz(z_val: float) -> float:
            if len(nodes) <= 1:
                return 0.0
            seg = int(np.clip(np.searchsorted(z_nodes, z_val, side="right") - 1, 0, len(dT_dz_nodes) - 1))
            return float(dT_dz_nodes[seg])

        def odes_prescribed_T(z: float, S: np.ndarray) -> np.ndarray:
            F_exo = np.maximum(S[0:7], 1e-15)
            P_z = max(float(S[7]), 1e4)
            F_tot = float(np.sum(F_exo))
            y_z = F_exo / F_tot
            T_z = float(np.interp(z, z_nodes, nodes)) if len(nodes) > 1 else float(nodes[0])

            if enforce_radial_cl:
                r_m0, r_r0 = kinetics_vbf_production(
                    T_z, P_z, y_z, eta_exo=eta_val, use_real_gas_eos=False
                )
                dH_m0 = calc_dH_rxn_meoh(T_z)
                dH_r0 = calc_dH_rxn_rwgs(T_z)
                FCp = sum(float(F_exo[i]) * calc_cp_species(SPECIES_TUBE[i], T_z) for i in range(7))
                Q_rxn_0 = geom.A_tube * cat_eff.rho_b * ((-dH_m0) * r_m0 + (-dH_r0) * r_r0)
                Q_wall_est = Q_rxn_0 - FCp * _interp_dTdz(z)
                r_meoh, r_rwgs, _, _ = calc_tube_kinetics_radial_quadrature(
                    T_z, P_z, y_z, cat_eff, geom, kinetics_mode="production_vbf",
                    use_dynamic_thiele=False, trans=trans, F_exo_tot=F_tot,
                    Q_wall=Q_wall_est, full_fugacity_vbf=False, use_real_gas_eos=False,
                )
            else:
                r_meoh, r_rwgs = kinetics_vbf_production(
                    T_z, P_z, y_z, eta_exo=eta_val, use_real_gas_eos=False
                )

            dF = np.zeros(7)
            dF[0] = geom.A_tube * cat_eff.rho_b * (-3.0 * r_meoh - r_rwgs)
            dF[1] = geom.A_tube * cat_eff.rho_b * (-r_meoh - r_rwgs)
            dF[2] = geom.A_tube * cat_eff.rho_b * (r_rwgs)
            dF[3] = geom.A_tube * cat_eff.rho_b * (r_meoh)
            dF[4] = geom.A_tube * cat_eff.rho_b * (r_meoh + r_rwgs)

            mw_avg = sum(y_z[i] * MW[SPECIES_TUBE[i]] for i in range(7))
            rho_g = (P_z * mw_avg) / (R_GAS * T_z)
            u_s = (F_tot * R_GAS * T_z) / (P_z * geom.A_tube)
            dP = calc_ergun_dp(u_s, rho_g, trans.mu_exo, cat_eff.dp, cat_eff.eps, Dh=geom.Dh_tube)

            return np.concatenate([dF, [dP]])

        t_grid = np.linspace(0.0, L, 150) if enforce_radial_cl else None
        sol = solve_ivp(
            odes_prescribed_T,
            (0.0, L),
            S0_tube,
            t_eval=t_grid,
            method="Radau",
            rtol=1e-7,
            atol=1e-9,
        )
        if not sol.success:
            return 0.0, 0.0, 999.0

        F_meoh_out = float(sol.y[3, -1])
        net_yield = float((F_meoh_out - F_meoh_in) / denom_cox * 100.0)
        eq28_yield = float(F_meoh_out / denom_cox * 100.0)

        if not enforce_radial_cl:
            return net_yield, eq28_yield, float(np.max(nodes))

        # Reconstruct peak radial temperature max(T_cl, T_wall_in) along axial profile
        T_rad_max = float(nodes[0])
        for j, z_j in enumerate(sol.t):
            F_j = np.maximum(sol.y[0:7, j], 1e-15)
            P_j = max(float(sol.y[7, j]), 1e4)
            F_tot_j = float(np.sum(F_j))
            y_j = F_j / F_tot_j
            T_j = float(np.interp(z_j, z_nodes, nodes)) if len(nodes) > 1 else float(nodes[0])
            r_m, r_r = kinetics_vbf_production(T_j, P_j, y_j, eta_exo=eta_val, use_real_gas_eos=False)
            FCp_j = sum(float(F_j[i]) * calc_cp_species(SPECIES_TUBE[i], T_j) for i in range(7))
            Q_rxn_j = geom.A_tube * cat_eff.rho_b * ((-calc_dH_rxn_meoh(T_j)) * r_m + (-calc_dH_rxn_rwgs(T_j)) * r_r)
            q_vol_j = (Q_rxn_j - FCp_j * _interp_dTdz(float(z_j))) / geom.A_tube
            k_er_j = float(
                calc_hw_tube(T_j, P_j, F_j, SPECIES_TUBE, geom, cat_eff, trans, return_details=True)["k_er"]
            )
            T_cl_j = calc_centerline_temp(T_j, q_vol_j, geom.R_in, k_er=k_er_j)
            T_wall_j = T_j - q_vol_j * (geom.R_in ** 2) / (8.0 * max(k_er_j, 1e-3))
            T_rad_max = max(T_rad_max, T_cl_j, T_wall_j)

        return net_yield, eq28_yield, float(T_rad_max)

    audit_res: Dict[str, Any] = {}

    # Part (a): Fine 0.5 K Isothermal + Bounded Brent + Bulk-535 K OTP & Centerline-Constrained <= 535 K OTP
    t_ceiling = float(base_cfg.optimization.T_max_limit)
    for eta_val in [0.35, 1.0]:
        iso_grid = np.arange(495.0, t_ceiling + 0.01, 0.5)
        iso_nets = np.array([
            _eval_prescribed_T_profile(np.array([t, t], dtype=float), eta_val, enforce_radial_cl=False)[0]
            for t in iso_grid
        ])
        best_idx_grid = int(np.argmax(iso_nets))
        lo_b = max(495.0, float(iso_grid[best_idx_grid]) - 1.5)
        hi_b = min(t_ceiling, float(iso_grid[best_idx_grid]) + 1.5)
        brent_res = minimize_scalar(
            lambda t: -_eval_prescribed_T_profile(np.array([t, t], dtype=float), eta_val, enforce_radial_cl=False)[0],
            bounds=(lo_b, hi_b), method="bounded", options={"xatol": 1e-3}
        )
        best_T_iso = float(brent_res.x)
        best_iso_net, best_iso_eq28, _ = _eval_prescribed_T_profile(
            np.array([best_T_iso, best_T_iso], dtype=float), eta_val, enforce_radial_cl=False
        )

        # Idealized Bulk <= 535 K (infinite k_er) 5-node OTP
        def _otp_obj_bulk(T_vec: np.ndarray) -> float:
            y_net_val, _, _ = _eval_prescribed_T_profile(T_vec, eta_val, enforce_radial_cl=False)
            return -y_net_val

        x0_bulk = np.array([t_ceiling, 530.0, 525.0, 520.0, 515.0], dtype=float)
        bounds_bulk = [(480.0, t_ceiling)] * 5
        opt_res = minimize(
            _otp_obj_bulk, x0=x0_bulk, method="L-BFGS-B", bounds=bounds_bulk,
            options={"maxiter": 45, "eps": 1e-2, "ftol": 1e-8}
        )
        if not opt_res.success:
            pol_res = minimize(
                _otp_obj_bulk, x0=np.asarray(opt_res.x, dtype=float), method="Powell",
                bounds=bounds_bulk, options={"maxiter": 60, "ftol": 1e-6}
            )
            if float(pol_res.fun) < float(opt_res.fun):
                opt_res = pol_res
        otp_nodes = np.clip(np.asarray(opt_res.x, dtype=float), 480.0, t_ceiling)
        otp_net, otp_eq28, _ = _eval_prescribed_T_profile(otp_nodes, eta_val, enforce_radial_cl=False)

        # Apples-to-apples Centerline-Constrained <= 535.0 K (finite k_er + radial GL quadrature) 5-node OTP
        cat_eta = CatalystBedConfig(dp=cat_tube.dp, rho_b=cat_tube.rho_b, eps=cat_tube.eps, eta=eta_val)

        def _otp_obj_cl(T_vec: np.ndarray) -> float:
            y_net_val, _, T_rad_pk = _eval_prescribed_T_profile(
                T_vec, eta_val, enforce_radial_cl=True, cat_override=cat_eta
            )
            pen = max(0.0, T_rad_pk - (t_ceiling - 0.05)) * 200.0
            return -y_net_val + pen

        x0_cl = np.array([531.0, 528.0, 524.0, 519.0, 514.0], dtype=float)
        cl_res = minimize(
            _otp_obj_cl, x0=x0_cl, method="Powell", bounds=bounds_bulk,
            options={"maxiter": 45, "ftol": 1e-4}
        )
        cl_nodes = np.clip(np.asarray(cl_res.x, dtype=float), 480.0, t_ceiling)
        cl_net, cl_eq28, cl_T_rad = _eval_prescribed_T_profile(
            cl_nodes, eta_val, enforce_radial_cl=True, cat_override=cat_eta
        )
        # Strict fine safety backoff so T_radial_max <= t_ceiling holds without violation
        for _ in range(10):
            if cl_T_rad <= t_ceiling:
                break
            shift = max(0.6 * (cl_T_rad - t_ceiling) + 0.02, 0.05)
            cl_nodes = np.clip(cl_nodes - shift, 480.0, t_ceiling)
            cl_net, cl_eq28, cl_T_rad = _eval_prescribed_T_profile(
                cl_nodes, eta_val, enforce_radial_cl=True, cat_override=cat_eta
            )

        audit_res[f"eta_{eta_val}"] = {
            "best_isothermal_yield_net": float(best_iso_net),
            "best_isothermal_yield_eq28": float(best_iso_eq28),
            "best_T_iso": float(best_T_iso),
            "otp_yield_net": float(otp_net),
            "otp_yield_eq28": float(otp_eq28),
            "otp_T_nodes": [float(t) for t in otp_nodes],
            "otp_converged": bool(opt_res.success),
            "otp_cl_constrained_yield_net": float(cl_net),
            "otp_cl_constrained_yield_eq28": float(cl_eq28),
            "otp_cl_constrained_T_nodes": [float(t) for t in cl_nodes],
            "otp_cl_constrained_T_cl_max": float(cl_T_rad),
        }

    # Part (b): Dual Real-Gas PR-EOS (incl. H_dep, Cp_dep, H_bar_dep, Z_endo) vs Ideal Gas & Feasible Full-Fug CMR Re-opt
    cat_exo_035 = CatalystBedConfig(
        dp=cat_tube.dp, rho_b=cat_tube.rho_b, eps=cat_tube.eps, eta=0.35
    )
    sol_cfg_eos = SolverConfig(
        z_points=base_cfg.solver.z_points,
        rtol=base_cfg.solver.rtol,
        atol=base_cfg.solver.atol,
        picard_max_iter=base_cfg.solver.picard_max_iter,
        picard_tol_T=base_cfg.solver.picard_tol_T,
        picard_tol_F=base_cfg.solver.picard_tol_F,
        picard_alpha=base_cfg.solver.picard_alpha,
        picard_tol_P=base_cfg.solver.picard_tol_P,
    )

    if tcr_knee_vars is not None:
        knee_T_exo_0 = float(tcr_knee_vars.get("T_exo_0_K", base_cfg.feed_tube.T0))
        knee_T_endo_0 = float(tcr_knee_vars.get("T_endo_0_K", base_cfg.feed_shell.T0))
        knee_F_endo_0 = float(tcr_knee_vars.get("F_endo_mol_s", base_cfg.feed_shell.F_total0))
        knee_P_endo_0 = float(tcr_knee_vars.get("P_endo_0_bar", base_cfg.feed_shell.P0 / 1e5)) * 1e5
    else:
        knee_T_exo_0 = float(base_cfg.feed_tube.T0)
        knee_T_endo_0 = float(base_cfg.feed_shell.T0)
        knee_F_endo_0 = float(base_cfg.feed_shell.F_total0)
        knee_P_endo_0 = float(base_cfg.feed_shell.P0)

    def _extract_eos_state_props(T_K: float, P_Pa: float, y_arr: np.ndarray) -> Dict[str, Any]:
        Z_val, phi_dict = calc_pr_eos(T_K, P_Pa, y_arr, species_list=SPECIES_TUBE, P_unit='Pa')
        kphi_dict = calc_K_phi(T_K, P_Pa, y_arr, species_list=SPECIES_TUBE, P_unit='Pa')
        return {
            "T_K": float(T_K),
            "P_bar": float(P_Pa / 1e5),
            "Z": float(Z_val),
            "phi": {k: float(v) for k, v in phi_dict.items()},
            "K_phi1": float(kphi_dict["K_phi_1"]),
            "K_phi2": float(kphi_dict["K_phi_2"]),
        }

    # --- CMR_opt across all 3 levels (explicitly threading use_real_gas_eos) ---
    sol_cmr_ideal = solve_conventional(
        geom, cat_exo_035, trans, sol_cfg_eos, y0, float(T0_eos), P0, F0,
        T_coolant=float(T_cool_eos), kinetics_mode="production_vbf",
        use_dynamic_thiele=False, full_fugacity_vbf=False, use_real_gas_eos=False,
    )
    m_cmr_ideal = evaluate_run_metrics(
        sol_cmr_ideal, geom, mode="conventional", is_conventional=True,
        cat_tube=cat_exo_035, trans=trans, use_real_gas_eos=False,
    )

    sol_cmr_kphi = solve_conventional(
        geom, cat_exo_035, trans, sol_cfg_eos, y0, float(T0_eos), P0, F0,
        T_coolant=float(T_cool_eos), kinetics_mode="production_vbf",
        use_dynamic_thiele=False, full_fugacity_vbf=False, use_real_gas_eos=True,
    )
    m_cmr_kphi = evaluate_run_metrics(
        sol_cmr_kphi, geom, mode="conventional", is_conventional=True,
        cat_tube=cat_exo_035, trans=trans, use_real_gas_eos=True,
    )

    sol_cmr_full = solve_conventional(
        geom, cat_exo_035, trans, sol_cfg_eos, y0, float(T0_eos), P0, F0,
        T_coolant=float(T_cool_eos), kinetics_mode="production_vbf",
        use_dynamic_thiele=False, full_fugacity_vbf=True, use_real_gas_eos=True,
    )
    m_cmr_full = evaluate_run_metrics(
        sol_cmr_full, geom, mode="conventional", is_conventional=True,
        cat_tube=cat_exo_035, trans=trans, use_real_gas_eos=True,
    )

    # Strictly feasible <= 535 K constrained re-optimization of CMR under PR-EOS full_fugacity_vbf=True
    sol_cfg_fast = SolverConfig(
        z_points=120, rtol=1e-6, atol=1e-8,
        picard_max_iter=50, picard_tol_T=1e-3, picard_tol_F=1e-6, picard_alpha=0.70
    )

    def _cmr_reopt_obj(x_vec: np.ndarray) -> float:
        s = solve_conventional(
            geom, cat_exo_035, trans, sol_cfg_fast, y0, float(x_vec[0]), P0, F0,
            T_coolant=float(x_vec[1]), kinetics_mode="production_vbf",
            use_dynamic_thiele=False, full_fugacity_vbf=True, use_real_gas_eos=True,
        )
        if not s.success:
            return 1e4
        m_s = evaluate_run_metrics(
            s, geom, mode="conventional", is_conventional=True,
            cat_tube=cat_exo_035, trans=trans, use_real_gas_eos=True,
        )
        t_rad = float(m_s.get("T_radial_max", m_s.get("T_centerline_max", m_s["T_max_exo"])))
        return -float(m_s["yield_net_COx"]) + max(0.0, t_rad - (t_ceiling - 0.05)) * 200.0

    reopt_res = minimize(
        _cmr_reopt_obj,
        x0=np.array([min(float(T0_eos), 520.0), min(float(T_cool_eos), 520.0)], dtype=float),
        method="Nelder-Mead", bounds=[(490.0, 535.0), (490.0, 535.0)],
        options={"maxiter": 60}
    )
    T0_reopt = float(reopt_res.x[0])
    Tc_reopt = float(reopt_res.x[1])
    for _ in range(10):
        sol_cmr_reopt = solve_conventional(
            geom, cat_exo_035, trans, sol_cfg_eos, y0, T0_reopt, P0, F0,
            T_coolant=Tc_reopt, kinetics_mode="production_vbf",
            use_dynamic_thiele=False, full_fugacity_vbf=True, use_real_gas_eos=True,
        )
        m_cmr_reopt = evaluate_run_metrics(
            sol_cmr_reopt, geom, mode="conventional", is_conventional=True,
            cat_tube=cat_exo_035, trans=trans, use_real_gas_eos=True,
        )
        T_rad_reopt = float(m_cmr_reopt.get("T_radial_max", m_cmr_reopt.get("T_centerline_max", m_cmr_reopt["T_max_exo"])))
        if T_rad_reopt <= t_ceiling:
            break
        step_r = max(0.6 * (T_rad_reopt - t_ceiling) + 0.02, 0.05)
        Tc_reopt = max(490.0, Tc_reopt - step_r)
        T0_reopt = max(490.0, T0_reopt - 0.3 * step_r)

    # --- TCR_knee across all 3 levels (explicitly threading use_real_gas_eos) ---
    sol_tcr_ideal = solve_cocurrent(
        geom, cat_exo_035, base_cfg.cat_shell, trans, sol_cfg_eos,
        y0, knee_T_exo_0, P0, F0,
        base_cfg.feed_shell.y0, knee_T_endo_0, knee_P_endo_0, knee_F_endo_0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False,
        full_fugacity_vbf=False, use_real_gas_eos=False,
    )
    m_tcr_ideal = evaluate_run_metrics(
        sol_tcr_ideal, geom, mode="cocurrent", cat_tube=cat_exo_035, trans=trans,
        rho_b_shell=base_cfg.cat_shell.rho_b, use_real_gas_eos=False,
    )

    sol_tcr_kphi = solve_cocurrent(
        geom, cat_exo_035, base_cfg.cat_shell, trans, sol_cfg_eos,
        y0, knee_T_exo_0, P0, F0,
        base_cfg.feed_shell.y0, knee_T_endo_0, knee_P_endo_0, knee_F_endo_0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False,
        full_fugacity_vbf=False, use_real_gas_eos=True,
    )
    m_tcr_kphi = evaluate_run_metrics(
        sol_tcr_kphi, geom, mode="cocurrent", cat_tube=cat_exo_035, trans=trans,
        rho_b_shell=base_cfg.cat_shell.rho_b, use_real_gas_eos=True,
    )

    sol_tcr_full = solve_cocurrent(
        geom, cat_exo_035, base_cfg.cat_shell, trans, sol_cfg_eos,
        y0, knee_T_exo_0, P0, F0,
        base_cfg.feed_shell.y0, knee_T_endo_0, knee_P_endo_0, knee_F_endo_0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False,
        full_fugacity_vbf=True, use_real_gas_eos=True,
    )
    m_tcr_full = evaluate_run_metrics(
        sol_tcr_full, geom, mode="cocurrent", cat_tube=cat_exo_035, trans=trans,
        rho_b_shell=base_cfg.cat_shell.rho_b, use_real_gas_eos=True,
    )

    # Representative fugacities at inlet & hotspots
    idx_cmr_hot = int(np.argmax(sol_cmr_full.y[7, :]))
    y_cmr_hot = sol_cmr_full.y[0:7, idx_cmr_hot] / np.sum(sol_cmr_full.y[0:7, idx_cmr_hot])
    len_endo_tcr = sol_tcr_full.y.shape[0] - 11
    idx_tcr_hot = int(np.argmax(sol_tcr_full.y[7 + len_endo_tcr, :]))
    y_tcr_hot = sol_tcr_full.y[0:7, idx_tcr_hot] / np.sum(sol_tcr_full.y[0:7, idx_tcr_hot])

    rep_fugs = {
        "cmr_inlet": _extract_eos_state_props(float(T0_eos), P0, y0),
        "cmr_hotspot": _extract_eos_state_props(
            float(sol_cmr_full.y[7, idx_cmr_hot]), float(sol_cmr_full.y[8, idx_cmr_hot]), y_cmr_hot
        ),
        "tcr_knee_hotspot": _extract_eos_state_props(
            float(sol_tcr_full.y[7 + len_endo_tcr, idx_tcr_hot]),
            float(sol_tcr_full.y[9 + len_endo_tcr, idx_tcr_hot]),
            y_tcr_hot,
        ),
    }

    cmr_ideal_y = float(m_cmr_ideal["yield_net_COx"])
    cmr_kphi_y = float(m_cmr_kphi["yield_net_COx"])
    cmr_full_y = float(m_cmr_full["yield_net_COx"])

    tcr_ideal_y = float(m_tcr_ideal["yield_net_COx"])
    tcr_kphi_y = float(m_tcr_kphi["yield_net_COx"])
    tcr_full_y = float(m_tcr_full["yield_net_COx"])

    cmr_reopt_y = float(m_cmr_reopt["yield_net_COx"])

    audit_res["eos_comparison"] = {
        "T0_K": float(T0_eos),
        "T_cool_K": float(T_cool_eos),
        "eta_exo": 0.35,
        "kij": 0.0,
        "mixing_rule": "van_der_Waals_quadratic_kij_0",
        # Canonical keys (full fugacity f_i = phi_i * p_i for real-gas column)
        "yield_net_ideal": cmr_ideal_y,
        "yield_net_kphi_z": cmr_kphi_y,
        "yield_net_real_eos": cmr_full_y,
        "yield_net_real_eos_full_fug_reopt": cmr_reopt_y,
        "T0_reopt_K": T0_reopt,
        "T_cool_reopt_K": Tc_reopt,
        "T_radial_max_reopt_K": float(T_rad_reopt),
        "diff_kphi_z_pp": float(cmr_kphi_y - cmr_ideal_y),
        "diff_pct_points": float(cmr_full_y - cmr_ideal_y),
        "diff_reopt_vs_ideal_pp": float(cmr_reopt_y - cmr_ideal_y),
        "T_max_ideal": float(m_cmr_ideal["T_max_exo"]),
        "T_max_kphi_z": float(m_cmr_kphi["T_max_exo"]),
        "T_max_real_eos": float(m_cmr_full["T_max_exo"]),
        "cmr_optimized": {
            "T0_K": float(T0_eos),
            "T_cool_K": float(T_cool_eos),
            "ideal": {
                "yield_net_COx": cmr_ideal_y,
                "yield_eq28": float(m_cmr_ideal["yield_khademi_eq28"]),
                "T_max_exo": float(m_cmr_ideal["T_max_exo"]),
                "T_centerline_max": float(m_cmr_ideal["T_centerline_max"]),
            },
            "pr_eos_kphi_z_only": {
                "yield_net_COx": cmr_kphi_y,
                "yield_eq28": float(m_cmr_kphi["yield_khademi_eq28"]),
                "T_max_exo": float(m_cmr_kphi["T_max_exo"]),
                "T_centerline_max": float(m_cmr_kphi["T_centerline_max"]),
                "diff_vs_ideal_pp": float(cmr_kphi_y - cmr_ideal_y),
            },
            "pr_eos_full_fugacity": {
                "yield_net_COx": cmr_full_y,
                "yield_eq28": float(m_cmr_full["yield_khademi_eq28"]),
                "T_max_exo": float(m_cmr_full["T_max_exo"]),
                "T_centerline_max": float(m_cmr_full["T_centerline_max"]),
                "diff_vs_ideal_pp": float(cmr_full_y - cmr_ideal_y),
            },
            "pr_eos_full_fugacity_constrained": {
                "T0_reopt_K": T0_reopt,
                "T_cool_reopt_K": Tc_reopt,
                "yield_net_COx": cmr_reopt_y,
                "yield_eq28": float(m_cmr_reopt["yield_khademi_eq28"]),
                "T_max_exo": float(m_cmr_reopt["T_max_exo"]),
                "T_centerline_max": float(m_cmr_reopt["T_centerline_max"]),
                "T_radial_max_reopt_K": float(T_rad_reopt),
                "diff_vs_ideal_pp": float(cmr_reopt_y - cmr_ideal_y),
            },
        },
        "tcr_knee": {
            "T_exo_0_K": knee_T_exo_0,
            "T_endo_0_K": knee_T_endo_0,
            "F_endo_mol_s": knee_F_endo_0,
            "P_endo_0_bar": float(knee_P_endo_0 / 1e5),
            "ideal": {
                "yield_net_COx": tcr_ideal_y,
                "yield_eq28": float(m_tcr_ideal["yield_khademi_eq28"]),
                "X_CH": float(m_tcr_ideal["X_CH"]),
                "T_max_exo": float(m_tcr_ideal["T_max_exo"]),
                "T_centerline_max": float(m_tcr_ideal["T_centerline_max"]),
            },
            "pr_eos_kphi_z_only": {
                "yield_net_COx": tcr_kphi_y,
                "yield_eq28": float(m_tcr_kphi["yield_khademi_eq28"]),
                "X_CH": float(m_tcr_kphi["X_CH"]),
                "T_max_exo": float(m_tcr_kphi["T_max_exo"]),
                "T_centerline_max": float(m_tcr_kphi["T_centerline_max"]),
                "diff_vs_ideal_pp": float(tcr_kphi_y - tcr_ideal_y),
            },
            "pr_eos_full_fugacity": {
                "yield_net_COx": tcr_full_y,
                "yield_eq28": float(m_tcr_full["yield_khademi_eq28"]),
                "X_CH": float(m_tcr_full["X_CH"]),
                "T_max_exo": float(m_tcr_full["T_max_exo"]),
                "T_centerline_max": float(m_tcr_full["T_centerline_max"]),
                "diff_vs_ideal_pp": float(tcr_full_y - tcr_ideal_y),
            },
        },
        "representative_fugacities": rep_fugs,
    }

    return audit_res


def run_khademi_benchmark(
    base_cfg: AppConfig,
    T0_eos: float = 505.0,
    T_cool_eos: float = 500.0,
    run_otp: bool = True,
) -> Dict[str, Any]:
    """
    Runs the Khademi et al. (2009) benchmark comparison using Table 7 exact shell geometry
    (D_shell_eff = 0.060 m, A_shell = 1.44199e-3 m^2, shell bed voidage eps = 0.39):
    - CMR benchmark (Khademi Fig. 9a / Table 6): T0 = 503.15 K, T_cool = 515.0 K
    - DE-optimized OTCR benchmark (Khademi Table 9):
      Tube: T0 = 527.8 K, P0 = 76.98 bar, F0 = 0.640 mol/s
      Shell: T0 = 423.0 K, P0 = 1.01325 bar, F0 = 0.111 mol/s (10% C6H12 + 90% Ar)
    """
    geom = ReactorGeometry(base_cfg.geometry)

    # Khademi et al. (2009) Table 7 exact benchmark shell geometry and catalyst voidage
    geom_cfg_bench = GeometryConfig(
        L=base_cfg.geometry.L,
        D_in=base_cfg.geometry.D_in,
        D_out=base_cfg.geometry.D_out,
        D_shell_eff=0.060,
        N_tubes=base_cfg.geometry.N_tubes,
        Kw=base_cfg.geometry.Kw,
        p_t=None,
    )
    geom_bench = ReactorGeometry(geom_cfg_bench)
    geom_bench.A_shell = float((np.pi / 4.0) * (0.060 ** 2 - geom.D_out ** 2))
    geom_bench.A_flow_shell_per_tube = geom_bench.A_shell
    geom_bench.A_flow_shell = float(geom_bench.A_shell * geom_bench.N_tubes)
    geom_bench.Dh_shell_unit_cell = float(4.0 * geom_bench.A_shell / (np.pi * geom_bench.D_out))
    geom_bench.Dh_shell = geom_bench.Dh_shell_unit_cell

    cat_shell_bench = CatalystBedConfig(
        dp=base_cfg.cat_shell.dp,
        rho_b=base_cfg.cat_shell.rho_b,
        eps=0.39,
        eta=base_cfg.cat_shell.eta,
    )

    # Tight solver tolerances and axial grid for accurate benchmark integration
    sol_cfg = SolverConfig(
        z_points=1001, rtol=1e-9, atol=1e-11,
        picard_max_iter=100, picard_tol_T=1e-3, picard_tol_F=1e-6, picard_alpha=0.70
    )

    feed_t = base_cfg.feed_tube_bench
    feed_s = base_cfg.feed_shell_bench

    # Benchmark operating temperatures:
    # CMR: industrial Lurgi boiling-water regime (Khademi Fig. 9a / Table 6)
    T0_cmr = 503.15
    T_cool_cmr = 515.0
    # OTCR: DE-optimized inlet temperatures (Khademi Table 9)
    T0_tcr = 527.8
    T_endo_0_tcr = 423.0

    # 1. Conventional Reactor Benchmark (1D pseudo-homogeneous benchmark point eta_exo = 1.0 over Graaf 1988; Khademi used 1D heterogeneous DGM)
    cat_exo_10 = CatalystBedConfig(
        dp=base_cfg.cat_tube.dp, rho_b=base_cfg.cat_tube.rho_b, eps=base_cfg.cat_tube.eps, eta=1.0
    )
    sol_cmr_bench = solve_conventional(
        geom_bench, cat_exo_10, base_cfg.transport, sol_cfg,
        feed_t.y0, T0_cmr, feed_t.P0, feed_t.F_total0,
        T_coolant=T_cool_cmr, kinetics_mode="benchmark_graaf", use_real_gas_eos=False
    )
    res_cmr_bench = evaluate_run_metrics(
        sol_cmr_bench, geom_bench, is_conventional=True, use_real_gas_eos=False
    )
    cmr_yield_eq28, cmr_yield_net = _extract_eq28_and_net_yields(sol_cmr_bench, res_cmr_bench)

    # 2. Co-Current TCR Benchmark — Sub-mode: khademi_thermo (Kirchhoff-corrected mode)
    # Khademi et al. (2009) Sec. 4 & Table 8 maintain the atmospheric shell at 101.325 kPa
    # (isobaric_shell=True prevents Ergun vacuum collapse at P0=1.01325 bar, F0=0.111 mol/s).
    orig_itoh_mode = get_itoh_benchmark_mode()
    try:
        set_itoh_benchmark_mode("khademi_thermo")
        sol_tcr_thermo = solve_cocurrent(
            geom_bench, cat_exo_10, cat_shell_bench, base_cfg.transport, sol_cfg,
            feed_t.y0, T0_tcr, feed_t.P0, feed_t.F_total0,
            feed_s.y0, T_endo_0_tcr, feed_s.P0, feed_s.F_total0,
            kinetics_mode="benchmark_graaf", isobaric_shell=True, use_real_gas_eos=False
        )
        res_tcr_thermo = evaluate_run_metrics(
            sol_tcr_thermo, geom_bench, mode="cocurrent", use_real_gas_eos=False
        )
    finally:
        set_itoh_benchmark_mode(orig_itoh_mode)
    thermo_yield_eq28, thermo_yield_net = _extract_eq28_and_net_yields(sol_tcr_thermo, res_tcr_thermo)

    # 3. Co-Current TCR Benchmark — Sub-mode: khademi_literal (Literal Table 4 mode with printed typo)
    try:
        set_itoh_benchmark_mode("khademi_literal")
        sol_tcr_literal = solve_cocurrent(
            geom_bench, cat_exo_10, cat_shell_bench, base_cfg.transport, sol_cfg,
            feed_t.y0, T0_tcr, feed_t.P0, feed_t.F_total0,
            feed_s.y0, T_endo_0_tcr, feed_s.P0, feed_s.F_total0,
            kinetics_mode="benchmark_graaf", isobaric_shell=True, use_real_gas_eos=False
        )
        res_tcr_literal = evaluate_run_metrics(
            sol_tcr_literal, geom_bench, mode="cocurrent", use_real_gas_eos=False
        )
    finally:
        set_itoh_benchmark_mode(orig_itoh_mode)
    literal_yield_eq28, literal_yield_net = _extract_eq28_and_net_yields(sol_tcr_literal, res_tcr_literal)

    # 4. Effect of tube intraparticle diffusion effectiveness factor eta_exo in {1.0, 0.7, 0.5, 0.35}
    eta_exo_sweep = {}
    for eta_val in [1.0, 0.7, 0.5, 0.35]:
        cat_var = CatalystBedConfig(
            dp=base_cfg.cat_tube.dp, rho_b=base_cfg.cat_tube.rho_b, eps=base_cfg.cat_tube.eps, eta=eta_val
        )
        sol_eta = solve_cocurrent(
            geom_bench, cat_var, cat_shell_bench, base_cfg.transport, sol_cfg,
            feed_t.y0, T0_tcr, feed_t.P0, feed_t.F_total0,
            feed_s.y0, T_endo_0_tcr, feed_s.P0, feed_s.F_total0,
            kinetics_mode="benchmark_graaf", isobaric_shell=True, use_real_gas_eos=False
        )
        res_eta = evaluate_run_metrics(sol_eta, geom_bench, mode="cocurrent", use_real_gas_eos=False)
        eta_eq28, _ = _extract_eq28_and_net_yields(sol_eta, res_eta)
        eta_exo_sweep[f"eta_{eta_val}"] = {
            "yield_khademi_eq28": eta_eq28,
            "X_CO2": res_eta["X_CO2"],
            "X_CH": res_eta["X_CH"],
            "T_max": res_eta["T_max_exo"]
        }

    # 5. Effect of shell intraparticle diffusion effectiveness factor eta_endo in {1.0, 0.85, 0.70, 0.50}
    eta_endo_sweep = {}
    for eta_endo_val in [1.0, 0.85, 0.70, 0.50]:
        cat_shell_var = CatalystBedConfig(
            dp=cat_shell_bench.dp, rho_b=cat_shell_bench.rho_b, eps=cat_shell_bench.eps, eta=eta_endo_val
        )
        sol_eta_endo = solve_cocurrent(
            geom_bench, cat_exo_10, cat_shell_var, base_cfg.transport, sol_cfg,
            feed_t.y0, T0_tcr, feed_t.P0, feed_t.F_total0,
            feed_s.y0, T_endo_0_tcr, feed_s.P0, feed_s.F_total0,
            kinetics_mode="benchmark_graaf", isobaric_shell=True, use_real_gas_eos=False
        )
        res_eta_endo = evaluate_run_metrics(sol_eta_endo, geom_bench, mode="cocurrent", use_real_gas_eos=False)
        eta_endo_eq28, _ = _extract_eq28_and_net_yields(sol_eta_endo, res_eta_endo)
        eta_endo_sweep[f"eta_{eta_endo_val}"] = {
            "yield_khademi_eq28": eta_endo_eq28,
            "X_CO2": res_eta_endo["X_CO2"],
            "X_CH": res_eta_endo["X_CH"],
            "T_max": res_eta_endo["T_max_exo"]
        }

    # 6. Axial Thiele Modulus and Dynamic Effectiveness Factor Analysis (authentic Graaf benchmark rates!)
    thiele_prof = calc_axial_thiele_profile(
        sol_tcr_thermo, geom_bench, cat_exo_10, cat_shell_bench,
        kinetics_mode="benchmark_graaf", bench_mode="khademi_thermo", use_real_gas_eos=False,
    )
    thiele_analysis = {
        "tube_eta_mean": thiele_prof["eta_tube_mean"],
        "tube_eta_min": thiele_prof["eta_tube_min"],
        "tube_Phi_max": float(np.max(thiele_prof["Phi_tube"])),
        "shell_eta_mean": thiele_prof["shell_eta_mean"],
        "shell_eta_min": thiele_prof["shell_eta_min"],
        "shell_Phi_max": float(np.max(thiele_prof["Phi_shell"])),
    }

    # 7. Theoretical Methanol Yield Ceiling (OTP) & Real-Gas PR-EOS vs Ideal-Gas Audit
    otp_and_eos_audit = (
        run_otp_and_eos_audit(base_cfg, T0_eos=T0_eos, T_cool_eos=T_cool_eos)
        if run_otp
        else None
    )

    # Reference literature values from Khademi et al. (2009) Table 9 / text:
    # CMR Yield Eq. 28 = 0.3883 (38.83%)
    # OTCR Yield Eq. 28 = 0.4002 (40.02%)
    # Relative improvement = +3.06%
    return {
        "khademi_published": {
            "cmr_yield_pct": 38.83,
            "tcr_yield_pct": 40.02,
            "relative_improvement_pct": 3.06,
            "X_CH_pct": 100.0,
            "T_max_K": 531.0
        },
        "simulation_cmr": {
            "yield_pct": cmr_yield_eq28,
            "yield_net_pct": cmr_yield_net,
            "X_CO2_pct": res_cmr_bench["X_CO2"],
            "T_max_K": res_cmr_bench["T_max_exo"],
            "clamp_violations": int(res_cmr_bench.get("clamp_violations", 0)),
        },
        "simulation_tcr_thermo": {
            "yield_pct": thermo_yield_eq28,
            "yield_net_pct": thermo_yield_net,
            "X_CO2_pct": res_tcr_thermo["X_CO2"],
            "X_CH_pct": res_tcr_thermo["X_CH"],
            "T_max_K": res_tcr_thermo["T_max_exo"],
            "P_shell_out_bar": float(res_tcr_thermo["P_shell_out"]),
            "clamp_violations": int(res_tcr_thermo.get("clamp_violations", 0)),
            "relative_improvement_vs_cmr_pct": (
                (thermo_yield_eq28 - cmr_yield_eq28) / cmr_yield_eq28 * 100.0
            )
        },
        "simulation_tcr_literal": {
            "yield_pct": literal_yield_eq28,
            "yield_net_pct": literal_yield_net,
            "X_CO2_pct": res_tcr_literal["X_CO2"],
            "X_CH_pct": res_tcr_literal["X_CH"],
            "T_max_K": res_tcr_literal["T_max_exo"],
            "P_shell_out_bar": float(res_tcr_literal["P_shell_out"]),
            "clamp_violations": int(res_tcr_literal.get("clamp_violations", 0)),
            "relative_improvement_vs_cmr_pct": (
                (literal_yield_eq28 - cmr_yield_eq28) / cmr_yield_eq28 * 100.0
            )
        },
        "shell_pressure_assumption": (
            "isobaric_1.01325_bar (matches Khademi et al. 2009 Sec. 4 & Table 8 atmospheric "
            "pressure; unmitigated Ergun dP at 1.01325 bar, 0.111 mol/s collapses to vacuum)"
        ),
        "eta_exo_sensitivity": eta_exo_sweep,
        "eta_endo_sensitivity": eta_endo_sweep,
        "thiele_analysis": thiele_analysis,
        "table4_typo_proof": {
            "printed_Kp_formula": "4.89e35 * exp(+3190 / T) Pa^3 (tested with restored minus sign: exp(-3190 / T))",
            "apparent_delta_H_over_R": -3190.0,
            "true_delta_H_over_R": -205400.0 / 8.31446,
            "discrepancy_explanation": "Khademi Table 4 literally prints B = +3190 K (missing minus sign); even with the endothermic minus sign restored (-3190 K vs NIST Kirchhoff -24704 K), the slope is 7.7x too shallow and Kp ~ 1e32 Pa^3 removes the equilibrium ceiling."
        },
        "otp_and_eos_audit": otp_and_eos_audit,
    }
