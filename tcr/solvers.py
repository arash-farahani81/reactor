"""
Numerical solvers for:
1. Conventional Jacketed Reactor (CMR)
2. Co-Current Thermally Coupled Reactor (Radau IIA IVP)
3. Counter-Current Thermally Coupled Reactor (Under-relaxed Picard BVP + solve_bvp cross-check)
"""

import numpy as np
from scipy.integrate import solve_ivp, solve_bvp
from scipy.interpolate import PchipInterpolator
from .thermo import (
    R_GAS, calc_cp_species, calc_dH_rxn_meoh, calc_dH_rxn_rwgs, calc_dH_rxn_ch, MW,
    is_use_real_gas_eos, calc_pr_eos, calc_pr_departure_thermo,
    _calc_pr_mixture_H_dep, _parse_pr_composition,
)
from .geometry import ReactorGeometry
from .config import CatalystBedConfig, TransportConfig, SolverConfig
from .kinetics import (
    kinetics_vbf_production, kinetics_ch_production,
    kinetics_graaf_benchmark, kinetics_itoh_benchmark
)
from .transport import (
    calc_U_tcr, calc_U_cmr, calc_ergun_dp, calc_hw_tube, calc_shell_mu_wilke
)

SPECIES_TUBE = ['H2', 'CO2', 'CO', 'CH3OH', 'H2O', 'CH4', 'N2']
SPECIES_SHELL = ['C6H12', 'C6H6', 'H2', 'Ar']

# Exact tube reaction stoichiometries along SPECIES_TUBE = [H2, CO2, CO, CH3OH, H2O, CH4, N2]
_NU_MEOH_TUBE = np.array([-3.0, -1.0, 0.0, 1.0, 1.0, 0.0, 0.0], dtype=float)
_NU_RWGS_TUBE = np.array([-1.0, -1.0, 1.0, 0.0, 1.0, 0.0, 0.0], dtype=float)
_NU_CH_SHELL = np.array([-1.0, 1.0, 3.0, 0.0], dtype=float)
_PRESSURE_COLLAPSE_PA = 1.5e4


def _resolve_eos_flag(use_real_gas_eos: bool | None) -> bool:
    """Resolve explicit EOS flag safely without hidden multiprocessing global reliance."""
    return bool(is_use_real_gas_eos()) if use_real_gas_eos is None else bool(use_real_gas_eos)


def _calc_pr_dH_dep_dP(
    T: float, P_Pa: float, y: np.ndarray, species_list: list[str]
) -> float:
    """Isothermal pressure derivative (d H_dep / d P)_{T,y} [J/(mol*Pa)] via central difference."""
    comps, y_norm = _parse_pr_composition(y, species_list=species_list)
    if len(comps) == 0 or float(P_Pa) <= 0.0:
        return 0.0
    T_K = max(float(T), 10.0)
    P_val = float(P_Pa)
    dP = max(1e-3 * P_val, 10.0)
    P_minus = max(P_val - dP, 1.0)
    P_plus = P_val + dP
    H_plus, _, _ = _calc_pr_mixture_H_dep(T_K, P_plus, comps, y_norm)
    H_minus, _, _ = _calc_pr_mixture_H_dep(T_K, P_minus, comps, y_norm)
    return float((H_plus - H_minus) / (P_plus - P_minus))


def _compute_tube_thermo_real_gas(
    T_exo: float, P_exo: float, F_exo: np.ndarray, y_exo: np.ndarray,
    dH_meoh_ig: float, dH_rwgs_ig: float, is_real_eos: bool
) -> tuple[float, float, float, float, float]:
    """
    Compute (FCp, dH_meoh, dH_rwgs, Z_exo, dHdP_exo) for the tube stream.
    When is_real_eos=True, adds PR departure Cp_dep, partial molar enthalpy departures
    sum(nu_i * H_bar_dep_i), and isothermal (dH_dep/dP)_T to the energy balance alongside Z_exo.
    """
    FCp_ig = sum(F_exo[i] * calc_cp_species(SPECIES_TUBE[i], T_exo) for i in range(7))
    if not is_real_eos:
        return float(FCp_ig), float(dH_meoh_ig), float(dH_rwgs_ig), 1.0, 0.0

    F_tot = float(np.sum(F_exo))
    _, Cp_dep, H_bar_dep, Z_exo, _ = calc_pr_departure_thermo(
        T_exo, P_exo, y_exo, species_list=SPECIES_TUBE
    )
    dHdP_exo = _calc_pr_dH_dep_dP(T_exo, P_exo, y_exo, SPECIES_TUBE)
    FCp_real = FCp_ig + F_tot * Cp_dep
    dH_meoh_real = dH_meoh_ig + float(np.dot(_NU_MEOH_TUBE, H_bar_dep))
    dH_rwgs_real = dH_rwgs_ig + float(np.dot(_NU_RWGS_TUBE, H_bar_dep))
    return float(FCp_real), float(dH_meoh_real), float(dH_rwgs_real), float(Z_exo), float(dHdP_exo)


def _compute_shell_thermo_real_gas(
    T_endo: float, P_endo: float, F_endo: np.ndarray, y_endo: np.ndarray,
    species_shell: list[str], dH_ch_ig: float, is_real_eos: bool
) -> tuple[float, float, float, float, float, float]:
    """
    Return (FCp_endo, dH_ch_eff, Z_endo, mu_endo, mw_endo, dHdP_endo) for the shell stream.
    When is_real_eos=True, computes exact PR departure Cp_dep, partial molar departure
    enthalpies sum(nu_i * H_bar_dep_i), isothermal (dH_dep/dP)_T, and Z_endo.
    """
    n_sp = len(species_shell)
    FCp_ig = sum(F_endo[i] * calc_cp_species(species_shell[i], T_endo) for i in range(n_sp))
    mw_endo = sum(y_endo[i] * MW[species_shell[i]] for i in range(n_sp))
    mu_endo = calc_shell_mu_wilke(T_endo, y_endo, species_list=species_shell)
    if not is_real_eos:
        return float(FCp_ig), float(dH_ch_ig), 1.0, float(mu_endo), float(mw_endo), 0.0

    F_tot = float(np.sum(F_endo))
    _, Cp_dep, H_bar_dep, Z_endo, _ = calc_pr_departure_thermo(
        T_endo, P_endo, y_endo, species_list=species_shell
    )
    dHdP_endo = _calc_pr_dH_dep_dP(T_endo, P_endo, y_endo, species_shell)
    FCp_real = FCp_ig + F_tot * Cp_dep
    dH_ch_real = dH_ch_ig + float(np.dot(_NU_CH_SHELL[:n_sp], H_bar_dep))
    return float(FCp_real), float(dH_ch_real), float(Z_endo), float(mu_endo), float(mw_endo), float(dHdP_endo)


def calc_tube_kinetics_radial_quadrature(T_exo: float, P_exo: float, y_exo: np.ndarray,
                                         cat_exo: CatalystBedConfig, geom: ReactorGeometry,
                                         kinetics_mode: str = "production_vbf",
                                         use_dynamic_thiele: bool = False,
                                         trans: TransportConfig | None = None,
                                         F_exo_tot: float = 0.640,
                                         Q_wall: float | None = None,
                                         full_fugacity_vbf: bool = False,
                                         use_real_gas_eos: bool | None = None) -> tuple[float, float, float, float]:
    """
    Evaluates tube-side reaction rates using 2-point Gauss-Legendre quadrature
    across the parabolic radial temperature profile:
        T(r, z) = T_mean(z) + Delta_T_rad(z) * (1 - 2*(r/R)^2)
    at radial quadrature nodes (r/R)^2 = 0.5 - sqrt(3)/6 and 0.5 + sqrt(3)/6,
    using dynamic Bauer-Schluender k_er(z) and signed local radial wall heat flux
    q_v = Q_wall / A_tube (Fourier's Law: q_v > 0 cooling -> T_cl > T_wall;
    q_v < 0 heating -> T_cl < T_wall), consistent with tcr.metrics.

    Returns:
        (r_meoh, r_rwgs, dH_meoh, dH_rwgs)
    """
    is_real_eos = _resolve_eos_flag(use_real_gas_eos)
    if kinetics_mode != "production_vbf":
        r1, r2, r3 = kinetics_graaf_benchmark(
            T_exo, P_exo, y_exo, cat_exo.eta, use_real_gas_eos=is_real_eos
        )
        return float(r1 + r3), float(r2 - r1), calc_dH_rxn_meoh(T_exo), calc_dH_rxn_rwgs(T_exo)

    eff_eta = "dynamic" if use_dynamic_thiele else cat_exo.eta
    dH_m = calc_dH_rxn_meoh(T_exo)
    dH_r = calc_dH_rxn_rwgs(T_exo)

    trans_eff = (
        trans
        if trans is not None
        else TransportConfig(
            h_cool=6000.0, T_coolant=503.15,
            Kg_exo=0.12, Kg_endo=0.04, mu_exo=1.8e-5, mu_endo=1.2e-5,
        )
    )
    F_arr = np.asarray(y_exo, dtype=float) * float(F_exo_tot)
    k_er = float(
        calc_hw_tube(
            T_exo, P_exo, F_arr, SPECIES_TUBE, geom, cat_exo, trans_eff, return_details=True
        )["k_er"]
    )

    if Q_wall is not None:
        q_v = float(Q_wall) / geom.A_tube
    else:
        r_m_pre, r_r_pre = kinetics_vbf_production(
            T_exo, P_exo, y_exo, eff_eta,
            full_fugacity_vbf=full_fugacity_vbf, use_real_gas_eos=is_real_eos,
        )
        q_v = cat_exo.rho_b * ((-dH_m) * r_m_pre + (-dH_r) * r_r_pre)

    delta_T_rad = q_v * (geom.R_in ** 2) / (8.0 * max(k_er, 1e-4))

    # 2-point Gauss-Legendre quadrature nodes across parabolic radial profile:
    sqrt3_over_3 = 0.5773502691896257
    T1 = max(T_exo + delta_T_rad * sqrt3_over_3, 273.15)
    T2 = max(T_exo - delta_T_rad * sqrt3_over_3, 273.15)

    r_m1, r_r1 = kinetics_vbf_production(
        T1, P_exo, y_exo, eff_eta,
        full_fugacity_vbf=full_fugacity_vbf, use_real_gas_eos=is_real_eos,
    )
    r_m2, r_r2 = kinetics_vbf_production(
        T2, P_exo, y_exo, eff_eta,
        full_fugacity_vbf=full_fugacity_vbf, use_real_gas_eos=is_real_eos,
    )

    r_meoh_eff = 0.5 * (r_m1 + r_m2)
    r_rwgs_eff = 0.5 * (r_r1 + r_r2)

    return float(r_meoh_eff), float(r_rwgs_eff), dH_m, dH_r


class FluxArray(np.ndarray):
    """
    Numpy array representing spatial flux or state profiles along the reactor axis.
    Acts as a standard np.ndarray while also supporting direct function calls
    obj(z) to evaluate continuous interpolated values at arbitrary axial positions z.
    """
    def __new__(cls, input_array, z_grid=None):
        obj = np.asarray(input_array).view(cls)
        obj.z_grid = z_grid
        return obj

    def __array_finalize__(self, obj):
        if obj is None:
            return
        self.z_grid = getattr(obj, 'z_grid', None)

    def __reduce__(self):
        state = super().__reduce__()
        return (state[0], state[1], (state[2], getattr(self, 'z_grid', None)))

    def __setstate__(self, state):
        nd_state, z_grid = state
        super().__setstate__(nd_state)
        self.z_grid = z_grid

    def __call__(self, z):
        z_grid = getattr(self, 'z_grid', None)
        if z_grid is not None:
            return np.interp(z, z_grid, self)
        raise TypeError("z_grid not provided for spatial interpolation.")


class CounterSolution:
    """Rigorous solution object for Counter-Current Two-Point BVP."""
    def __init__(self):
        self.t = None
        self.y = None
        self.Q_wall_arr = None
        self.Q_wall_tube = None
        self.Q_wall_shell = None
        self.Q_wall_tube_arr = None
        self.Q_wall_shell_arr = None
        self.U_arr = None
        self.q_vol_arr = None
        self.T_centerline_arr = None
        self.P_shell_out = None
        self.clamp_violations = 0
        self.bvp_cross_check = None

    def get_local_heat_fluxes(self):
        """Returns (Q_wall_tube, Q_wall_shell, U_arr)."""
        return self.Q_wall_tube, self.Q_wall_shell, self.U_arr


def calc_local_heat_fluxes(sol: object, geom: ReactorGeometry,
                           cat_exo: CatalystBedConfig, cat_endo: CatalystBedConfig,
                           trans: TransportConfig,
                           ho_factor: float = 1.0) -> tuple[FluxArray, FluxArray, FluxArray]:
    """
    Evaluates local U(z), Q_wall_tube(z), and Q_wall_shell(z) across all axial coordinates z
    using the converged local interpolated states (F_exo(z), T_exo(z), P_exo(z), F_endo(z), T_endo(z), P_endo(z)).
    Guarantees strict local heat flux conservation across the tube wall:
        |Q_wall_tube(z) + Q_wall_shell(z)| <= 1e-10 everywhere.
    """
    z_grid = sol.t
    z_points = len(z_grid)
    len_endo = sol.y.shape[0] - 11
    species_shell = SPECIES_SHELL[:len_endo]

    U_arr = np.zeros(z_points)
    Q_wall_arr = np.zeros(z_points)
    for i in range(z_points):
        T_e = sol.y[7+len_endo, i]
        T_n = sol.y[8+len_endo, i]
        P_e = sol.y[9+len_endo, i]
        P_n = sol.y[10+len_endo, i]
        F_e = sol.y[0:7, i]
        F_n = sol.y[7:7+len_endo, i]
        U_loc = calc_U_tcr(T_e, P_e, F_e, SPECIES_TUBE,
                           T_n, P_n, F_n, species_shell,
                           geom, cat_exo, cat_endo, trans, ho_factor=ho_factor)
        U_arr[i] = U_loc
        Q_wall_arr[i] = U_loc * geom.a_H * (T_e - T_n)

    q_tube = FluxArray(-Q_wall_arr, z_grid=z_grid)
    q_shell = FluxArray(Q_wall_arr, z_grid=z_grid)
    u_flux = FluxArray(U_arr, z_grid=z_grid)
    return q_tube, q_shell, u_flux


def cross_check_countercurrent_bvp(sol_picard: object, geom: ReactorGeometry,
                                   cat_exo: CatalystBedConfig, cat_endo: CatalystBedConfig,
                                   trans: TransportConfig,
                                   y_exo_0: np.ndarray, T_exo_0: float, P_exo_0: float, F_exo_total_0: float,
                                   y_endo_0: np.ndarray, T_endo_0: float, P_endo_0: float, F_endo_total_0: float,
                                   kinetics_mode: str = "production_vbf",
                                   max_rel_dev_tol: float = 0.002,
                                   bvp_tol: float = 1e-3,
                                   max_nodes: int = 1000,
                                   assert_pass: bool = True,
                                   use_dynamic_thiele: bool = False,
                                   ho_factor: float = 1.0,
                                   full_fugacity_vbf: bool = False,
                                   use_real_gas_eos: bool | None = None,
                                   full_fugacity_shell: bool = False) -> dict:
    """
    Cross-verifies the Under-Relaxed Picard BVP solution against scipy.integrate.solve_bvp (collocation)
    across all 14 state variables (< 0.2% maximum relative deviation).
    """
    is_real_eos = _resolve_eos_flag(use_real_gas_eos)
    z_grid = sol_picard.t
    len_endo = len(y_endo_0)
    species_shell = SPECIES_SHELL[:len_endo]
    total_states = 7 + len_endo + 4

    F_exo_init = y_exo_0 * F_exo_total_0
    F_endo_init = y_endo_0 * F_endo_total_0

    def bvp_ode(z, S):
        m = S.shape[1]
        dS = np.zeros_like(S)
        for j in range(m):
            F_t = np.maximum(S[0:7, j], 1e-15)
            F_s = np.maximum(S[7:7+len_endo, j], 0.0)
            T_t = max(S[7+len_endo, j], 200.0)
            T_s = max(S[8+len_endo, j], 200.0)
            P_t = max(S[9+len_endo, j], 1e4)
            P_s = max(S[10+len_endo, j], 1e4)

            F_tot_t = float(np.sum(F_t))
            F_tot_s = max(float(np.sum(F_s)), 1e-15)
            y_t = F_t / F_tot_t
            y_s = F_s / F_tot_s

            U_loc = calc_U_tcr(T_t, P_t, F_t, SPECIES_TUBE, T_s, P_s, F_s, species_shell, geom, cat_exo, cat_endo, trans, ho_factor=ho_factor)
            Q_wall = U_loc * geom.a_H * (T_t - T_s)

            if kinetics_mode == "production_vbf":
                r_meoh, r_rwgs, dH_meoh, dH_rwgs = calc_tube_kinetics_radial_quadrature(
                    T_t, P_t, y_t, cat_exo, geom, kinetics_mode="production_vbf",
                    use_dynamic_thiele=use_dynamic_thiele, trans=trans,
                    F_exo_tot=F_tot_t, Q_wall=Q_wall,
                    full_fugacity_vbf=full_fugacity_vbf, use_real_gas_eos=is_real_eos
                )
                eff_endo = "dynamic" if use_dynamic_thiele else cat_endo.eta
                r_ch = kinetics_ch_production(
                    T_s, P_s, y_s, eta_endo=eff_endo, rho_cat_endo=cat_endo.rho_b,
                    use_real_gas_eos=is_real_eos, full_fugacity_shell=full_fugacity_shell,
                )
            else:
                r1, r2, r3 = kinetics_graaf_benchmark(
                    T_t, P_t, y_t, cat_exo.eta, use_real_gas_eos=is_real_eos
                )
                r_meoh = r1 + r3
                r_rwgs = r2 - r1
                r_ch = kinetics_itoh_benchmark(
                    T_s, P_s, y_s, mode="khademi_thermo", eta_endo=cat_endo.eta,
                    rho_cat_endo=cat_endo.rho_b, use_real_gas_eos=is_real_eos,
                    full_fugacity_shell=full_fugacity_shell,
                )
                dH_meoh = calc_dH_rxn_meoh(T_t)
                dH_rwgs = calc_dH_rxn_rwgs(T_t)

            dH_ch = calc_dH_rxn_ch(T_s)

            # Tube flow (+z direction)
            dS[0, j] = geom.A_tube * cat_exo.rho_b * (-3.0 * r_meoh - r_rwgs)
            dS[1, j] = geom.A_tube * cat_exo.rho_b * (-r_meoh - r_rwgs)
            dS[2, j] = geom.A_tube * cat_exo.rho_b * (r_rwgs)
            dS[3, j] = geom.A_tube * cat_exo.rho_b * (r_meoh)
            dS[4, j] = geom.A_tube * cat_exo.rho_b * (r_meoh + r_rwgs)
            dS[5, j] = 0.0
            dS[6, j] = 0.0

            # Shell flow (-z direction: dF/dz = - dF/dxi)
            dS[7, j] = - geom.A_shell * cat_endo.rho_b * (-r_ch)
            dS[8, j] = - geom.A_shell * cat_endo.rho_b * (r_ch)
            dS[9, j] = - geom.A_shell * cat_endo.rho_b * (3.0 * r_ch)
            if len_endo > 3:
                dS[10:7+len_endo, j] = 0.0

            FCp_t, dH_meoh_eff, dH_rwgs_eff, Z_t, dHdP_t = _compute_tube_thermo_real_gas(
                T_t, P_t, F_t, y_t, dH_meoh, dH_rwgs, is_real_eos
            )
            FCp_s, dH_ch_eff, Z_s, mu_s, mw_s, dHdP_s = _compute_shell_thermo_real_gas(
                T_s, P_s, F_s, y_s, species_shell, dH_ch, is_real_eos
            )
            mw_t = sum(y_t[i] * MW[SPECIES_TUBE[i]] for i in range(7))
            rho_t = (P_t * mw_t) / (Z_t * R_GAS * T_t)
            u_t = (Z_t * F_tot_t * R_GAS * T_t) / (P_t * geom.A_tube)
            dP_t_dz = calc_ergun_dp(u_t, rho_t, trans.mu_exo, cat_exo.dp, cat_exo.eps, Dh=geom.Dh_tube)
            dS[9+len_endo, j] = dP_t_dz

            rho_s = (P_s * mw_s) / (Z_s * R_GAS * T_s)
            u_s = (Z_s * F_tot_s * R_GAS * T_s) / (P_s * geom.A_shell)
            dP_s_dz = - calc_ergun_dp(u_s, rho_s, mu_s, cat_endo.dp, cat_endo.eps, Dh=geom.Dh_shell)
            dS[10+len_endo, j] = dP_s_dz

            Q_rxn_t = geom.A_tube * cat_exo.rho_b * ((-dH_meoh_eff) * r_meoh + (-dH_rwgs_eff) * r_rwgs)
            dS[7+len_endo, j] = (Q_rxn_t - Q_wall - F_tot_t * dHdP_t * dP_t_dz) / max(FCp_t, 1e-3)
            Q_rxn_s = geom.A_shell * cat_endo.rho_b * (-dH_ch_eff) * r_ch
            dS[8+len_endo, j] = (-Q_rxn_s - Q_wall - F_tot_s * dHdP_s * dP_s_dz) / max(FCp_s, 1e-3)
        return dS

    def bvp_bc(ya, yb):
        res = np.zeros(total_states)
        # Tube inlet at z = 0
        res[0:7] = ya[0:7] - F_exo_init
        res[7] = ya[7+len_endo] - T_exo_0
        res[8] = ya[9+len_endo] - P_exo_0
        # Shell inlet at z = L
        res[9:9+len_endo] = yb[7:7+len_endo] - F_endo_init
        res[9+len_endo] = yb[8+len_endo] - T_endo_0
        res[10+len_endo] = yb[10+len_endo] - P_endo_0
        return res

    res_bvp = solve_bvp(bvp_ode, bvp_bc, z_grid, sol_picard.y, tol=bvp_tol, max_nodes=max_nodes)
    if not res_bvp.success:
        raise RuntimeError(f"solve_bvp failed to converge: {res_bvp.message}")

    y_bvp = res_bvp.sol(z_grid)
    state_names = (
        [f"F_exo_{s}" for s in SPECIES_TUBE]
        + [f"F_endo_{s}" for s in species_shell]
        + ["T_exo", "T_endo", "P_exo", "P_endo"]
    )
    state_max_rel = {}
    state_max_abs = {}

    for k in range(total_states):
        y_p = sol_picard.y[k, :]
        y_b = y_bvp[k, :]
        diff = np.abs(y_p - y_b)
        max_abs = float(np.max(diff))
        scale = float(np.max(np.abs(y_p)))
        if scale > 1e-12:
            rel = diff / np.maximum(np.abs(y_p), 1e-4 * scale)
            max_rel = float(np.max(rel))
        else:
            max_rel = 0.0
        state_max_abs[state_names[k]] = max_abs
        state_max_rel[state_names[k]] = max_rel

    global_max_rel = max(state_max_rel.values())
    passed = bool(res_bvp.success and global_max_rel < max_rel_dev_tol)

    if assert_pass and not passed:
        raise AssertionError(
            f"BVP Collocation cross-check failed: max relative deviation {global_max_rel*100:.4f}% "
            f"exceeds tolerance {max_rel_dev_tol*100:.2f}%"
        )

    return {
        'success': res_bvp.success,
        'passed': passed,
        'max_rel_deviation': global_max_rel,
        'max_rel_dev_pct': global_max_rel * 100.0,
        'state_max_rel_deviations': state_max_rel,
        'state_max_abs_deviations': state_max_abs,
        'bvp_message': res_bvp.message,
        'bvp_nodes': res_bvp.x.shape[0]
    }

# Terminal event guards (Rule R5)
def make_event_pressure_collapse(P_min: float = _PRESSURE_COLLAPSE_PA, state_idx: int = -1):
    """Terminal IVP event halting integration before pressure collapse at S[state_idx] <= P_min."""
    def event(z, S):
        return float(S[state_idx] - P_min)
    event.terminal = True
    event.direction = -1
    return event

def make_event_negative_flow():
    def event(z, S):
        # S[0:7] are tube flows
        return float(np.min(S[0:7]) + 1e-6)
    event.terminal = True
    event.direction = -1
    return event


def _did_event_trigger(sol: object) -> bool:
    """Return True if any terminal pressure-collapse event fired inside solve_ivp."""
    t_events = getattr(sol, 't_events', None)
    if getattr(sol, 'status', 0) != 1 or not t_events:
        return False
    return any(len(te) > 0 for te in t_events)


def solve_conventional(geom: ReactorGeometry, cat: CatalystBedConfig, trans: TransportConfig,
                       sol_cfg: SolverConfig, y0: np.ndarray, T0: float, P0: float,
                       F_total0: float, T_coolant: float = 503.15,
                       kinetics_mode: str = "production_vbf",
                       use_dynamic_thiele: bool = False,
                       full_fugacity_vbf: bool = False,
                       use_real_gas_eos: bool | None = None) -> object:
    """
    Solves conventional methanol reactor cooled by boiling water jacket.
    State vector: [F_exo (7), T_exo, P_exo]
    """
    is_real_eos = _resolve_eos_flag(use_real_gas_eos)
    F_init = y0 * F_total0
    S0 = np.concatenate([F_init, [T0, P0]])
    z_eval = np.linspace(0.0, geom.L, sol_cfg.z_points)

    def odes_conv(z, S):
        # Numerical guard ONLY inside domain bounds
        F_exo = np.maximum(S[0:7], 1e-15)
        T_exo = max(S[7], 200.0)
        P_exo = max(S[8], 1e4)

        F_tot = float(np.sum(F_exo))
        y_exo = F_exo / F_tot

        # Dynamic overall heat transfer coefficient with boiling water jacket
        U_local = calc_U_cmr(T_exo, P_exo, F_exo, SPECIES_TUBE, geom, cat, trans)
        Q_wall = U_local * geom.a_H * (T_exo - T_coolant)

        if kinetics_mode == "production_vbf":
            r_meoh, r_rwgs, dH_meoh, dH_rwgs = calc_tube_kinetics_radial_quadrature(
                T_exo, P_exo, y_exo, cat, geom, kinetics_mode="production_vbf",
                use_dynamic_thiele=use_dynamic_thiele, trans=trans,
                F_exo_tot=F_tot, Q_wall=Q_wall,
                full_fugacity_vbf=full_fugacity_vbf, use_real_gas_eos=is_real_eos,
            )
        else:
            r1, r2, r3 = kinetics_graaf_benchmark(
                T_exo, P_exo, y_exo, cat.eta, use_real_gas_eos=is_real_eos
            )
            r_meoh = r1 + r3
            r_rwgs = r2 - r1
            dH_meoh = calc_dH_rxn_meoh(T_exo)
            dH_rwgs = calc_dH_rxn_rwgs(T_exo)

        dF = np.zeros(7)
        dF[0] = geom.A_tube * cat.rho_b * (-3.0 * r_meoh - r_rwgs)
        dF[1] = geom.A_tube * cat.rho_b * (-r_meoh - r_rwgs)
        dF[2] = geom.A_tube * cat.rho_b * (r_rwgs)
        dF[3] = geom.A_tube * cat.rho_b * (r_meoh)
        dF[4] = geom.A_tube * cat.rho_b * (r_meoh + r_rwgs)
        dF[5] = 0.0
        dF[6] = 0.0

        # Exact energy balance with PR Cp_dep, H_bar_dep, and (dH_dep/dP)_T when use_real_gas_eos=True
        FCp, dH_meoh_eff, dH_rwgs_eff, Z, dHdP = _compute_tube_thermo_real_gas(
            T_exo, P_exo, F_exo, y_exo, dH_meoh, dH_rwgs, is_real_eos
        )
        # Ergun pressure drop with PR-EOS compressibility and Eisfeld-Schnitzlein wall effect
        mw_avg = sum(y_exo[i] * MW[SPECIES_TUBE[i]] for i in range(7))
        rho_g = (P_exo * mw_avg) / (Z * R_GAS * T_exo)
        u_s = (Z * F_tot * R_GAS * T_exo) / (P_exo * geom.A_tube)
        dP = calc_ergun_dp(u_s, rho_g, trans.mu_exo, cat.dp, cat.eps, Dh=geom.Dh_tube)

        Q_rxn = geom.A_tube * cat.rho_b * ((-dH_meoh_eff) * r_meoh + (-dH_rwgs_eff) * r_rwgs)
        dT = (Q_rxn - Q_wall - F_tot * dHdP * dP) / max(FCp, 1e-3)

        return np.concatenate([dF, [dT, dP]])

    ev_p_exo = make_event_pressure_collapse(_PRESSURE_COLLAPSE_PA, state_idx=8)
    sol = solve_ivp(
        odes_conv, (0.0, geom.L), S0, t_eval=z_eval, method='Radau',
        rtol=sol_cfg.rtol, atol=sol_cfg.atol, events=[ev_p_exo]
    )
    sol.pressure_collapsed = _did_event_trigger(sol)
    sol.success = bool(sol.success and not sol.pressure_collapsed)
    sol.use_real_gas_eos = is_real_eos
    sol.T_coolant = float(T_coolant)

    # Post-calculate exact wall heat flux along z
    n_pts = len(sol.t)
    Q_wall_arr = np.zeros(n_pts)
    U_arr = np.zeros(n_pts)
    for i in range(n_pts):
        T_e = sol.y[7, i]
        P_e = sol.y[8, i]
        F_e = sol.y[0:7, i]
        U_loc = calc_U_cmr(T_e, P_e, F_e, SPECIES_TUBE, geom, cat, trans)
        U_arr[i] = U_loc
        Q_wall_arr[i] = U_loc * geom.a_H * (T_e - T_coolant)
    sol.U_arr = FluxArray(U_arr, z_grid=sol.t)
    sol.Q_wall_arr = FluxArray(Q_wall_arr, z_grid=sol.t)
    sol.Q_wall_tube = FluxArray(-Q_wall_arr, z_grid=sol.t)
    sol.Q_wall_shell = FluxArray(Q_wall_arr, z_grid=sol.t)
    sol.Q_wall_tube_arr = sol.Q_wall_tube
    sol.Q_wall_shell_arr = sol.Q_wall_shell

    # Volumetric heat transfer rate and centerline temperature profile (dynamic Bauer-Schluender k_er)
    R_in = geom.D_in / 2.0
    k_er_arr = np.array([
        float(
            calc_hw_tube(
                float(sol.y[7, i]), float(sol.y[8, i]), sol.y[0:7, i],
                SPECIES_TUBE, geom, cat, trans, return_details=True
            )["k_er"]
        )
        for i in range(n_pts)
    ])
    q_vol_arr = Q_wall_arr / geom.A_tube
    T_centerline_arr = sol.y[7, :] + (q_vol_arr * (R_in ** 2)) / (8.0 * k_er_arr)
    sol.q_vol_arr = FluxArray(q_vol_arr, z_grid=sol.t)
    sol.T_centerline_arr = FluxArray(T_centerline_arr, z_grid=sol.t)
    sol.P_shell_out = None

    # Check clamp count on accepted trajectory
    sol.clamp_violations = int(np.sum(sol.y[0:7, :] < -1e-6) + np.sum(sol.y[8, :] < 0.2 * P0))
    return sol


def solve_cocurrent(geom: ReactorGeometry, cat_exo: CatalystBedConfig, cat_endo: CatalystBedConfig,
                    trans: TransportConfig, sol_cfg: SolverConfig,
                    y_exo_0: np.ndarray, T_exo_0: float, P_exo_0: float, F_exo_total_0: float,
                    y_endo_0: np.ndarray, T_endo_0: float, P_endo_0: float, F_endo_total_0: float,
                    kinetics_mode: str = "production_vbf",
                    use_dynamic_thiele: bool = False,
                    ho_factor: float = 1.0,
                    full_fugacity_vbf: bool = False,
                    isobaric_shell: bool = False,
                    use_real_gas_eos: bool | None = None,
                    full_fugacity_shell: bool = False) -> object:
    """
    Solves Co-Current TCR (IVP from z=0 to z=L) using Radau IIA.
    State vector: [F_exo (7), F_endo (len_endo), T_exo, T_endo, P_exo, P_endo]
    """
    is_real_eos = _resolve_eos_flag(use_real_gas_eos)
    len_endo = len(y_endo_0)
    species_shell = SPECIES_SHELL[:len_endo]

    F_exo_init = y_exo_0 * F_exo_total_0
    F_endo_init = y_endo_0 * F_endo_total_0
    S0 = np.concatenate([F_exo_init, F_endo_init, [T_exo_0, T_endo_0, P_exo_0, P_endo_0]])
    z_eval = np.linspace(0.0, geom.L, sol_cfg.z_points)

    def odes_co(z, S):
        raw_F_CH = float(S[7])
        F_exo = np.maximum(S[0:7], 1e-15)
        F_endo = np.maximum(S[7:7+len_endo], 0.0)
        T_exo = max(S[7+len_endo], 200.0)
        T_endo = max(S[8+len_endo], 200.0)
        P_exo = max(S[9+len_endo], 1e4)
        P_endo = max(S[10+len_endo], 1e4)

        F_exo_tot = float(np.sum(F_exo))
        F_endo_tot = max(float(np.sum(F_endo)), 1e-15)
        y_exo = F_exo / F_exo_tot
        y_endo = F_endo / F_endo_tot
        if raw_F_CH <= 0.0:
            y_endo[0] = 0.0

        # Dynamic overall U evaluated from local states of both streams
        U_local = calc_U_tcr(T_exo, P_exo, F_exo, SPECIES_TUBE,
                             T_endo, P_endo, F_endo, species_shell,
                             geom, cat_exo, cat_endo, trans, ho_factor=ho_factor)
        Q_wall = U_local * geom.a_H * (T_exo - T_endo)

        if kinetics_mode == "production_vbf":
            r_meoh, r_rwgs, dH_meoh, dH_rwgs = calc_tube_kinetics_radial_quadrature(
                T_exo, P_exo, y_exo, cat_exo, geom, kinetics_mode="production_vbf",
                use_dynamic_thiele=use_dynamic_thiele, trans=trans,
                F_exo_tot=F_exo_tot, Q_wall=Q_wall,
                full_fugacity_vbf=full_fugacity_vbf, use_real_gas_eos=is_real_eos,
            )
            eff_eta_endo = "dynamic" if use_dynamic_thiele else cat_endo.eta
            r_ch = kinetics_ch_production(
                T_endo, P_endo, y_endo, eta_endo=eff_eta_endo, rho_cat_endo=cat_endo.rho_b,
                use_real_gas_eos=is_real_eos, full_fugacity_shell=full_fugacity_shell,
            )
        else:
            r1, r2, r3 = kinetics_graaf_benchmark(
                T_exo, P_exo, y_exo, cat_exo.eta, use_real_gas_eos=is_real_eos
            )
            r_meoh = r1 + r3
            r_rwgs = r2 - r1
            r_ch = kinetics_itoh_benchmark(
                T_endo, P_endo, y_endo, mode="khademi_thermo", eta_endo=cat_endo.eta,
                rho_cat_endo=cat_endo.rho_b, use_real_gas_eos=is_real_eos,
                full_fugacity_shell=full_fugacity_shell,
            )
            dH_meoh = calc_dH_rxn_meoh(T_exo)
            dH_rwgs = calc_dH_rxn_rwgs(T_exo)

        dH_ch = calc_dH_rxn_ch(T_endo)

        dF_exo = np.zeros(7)
        dF_exo[0] = geom.A_tube * cat_exo.rho_b * (-3.0 * r_meoh - r_rwgs)
        dF_exo[1] = geom.A_tube * cat_exo.rho_b * (-r_meoh - r_rwgs)
        dF_exo[2] = geom.A_tube * cat_exo.rho_b * (r_rwgs)
        dF_exo[3] = geom.A_tube * cat_exo.rho_b * (r_meoh)
        dF_exo[4] = geom.A_tube * cat_exo.rho_b * (r_meoh + r_rwgs)

        dF_endo = np.zeros(len_endo)
        dF_endo[0] = geom.A_shell * cat_endo.rho_b * (-r_ch)
        dF_endo[1] = geom.A_shell * cat_endo.rho_b * (r_ch)
        dF_endo[2] = geom.A_shell * cat_endo.rho_b * (3.0 * r_ch)

        FCp_exo, dH_meoh_eff, dH_rwgs_eff, Z_exo, dHdP_exo = _compute_tube_thermo_real_gas(
            T_exo, P_exo, F_exo, y_exo, dH_meoh, dH_rwgs, is_real_eos
        )
        FCp_endo, dH_ch_eff, Z_endo, mu_endo, mw_endo, dHdP_endo = _compute_shell_thermo_real_gas(
            T_endo, P_endo, F_endo, y_endo, species_shell, dH_ch, is_real_eos
        )

        # Ergun pressure drops with PR-EOS compressibility and Eisfeld-Schnitzlein wall effect
        mw_exo = sum(y_exo[i] * MW[SPECIES_TUBE[i]] for i in range(7))
        rho_exo = (P_exo * mw_exo) / (Z_exo * R_GAS * T_exo)
        u_exo = (Z_exo * F_exo_tot * R_GAS * T_exo) / (P_exo * geom.A_tube)
        dP_exo = calc_ergun_dp(u_exo, rho_exo, trans.mu_exo, cat_exo.dp, cat_exo.eps, Dh=geom.Dh_tube)

        if isobaric_shell:
            dP_endo = 0.0
        else:
            rho_endo = (P_endo * mw_endo) / (Z_endo * R_GAS * T_endo)
            u_endo = (Z_endo * F_endo_tot * R_GAS * T_endo) / (P_endo * geom.A_shell)
            dP_endo = calc_ergun_dp(u_endo, rho_endo, mu_endo, cat_endo.dp, cat_endo.eps, Dh=geom.Dh_shell)

        Q_rxn_exo = geom.A_tube * cat_exo.rho_b * ((-dH_meoh_eff) * r_meoh + (-dH_rwgs_eff) * r_rwgs)
        dT_exo = (Q_rxn_exo - Q_wall - F_exo_tot * dHdP_exo * dP_exo) / max(FCp_exo, 1e-3)

        Q_rxn_endo = geom.A_shell * cat_endo.rho_b * (-dH_ch_eff) * r_ch
        dT_endo = (Q_rxn_endo + Q_wall - F_endo_tot * dHdP_endo * dP_endo) / max(FCp_endo, 1e-3)

        return np.concatenate([dF_exo, dF_endo, [dT_exo, dT_endo, dP_exo, dP_endo]])

    co_events = [make_event_pressure_collapse(_PRESSURE_COLLAPSE_PA, state_idx=9+len_endo)]
    if not isobaric_shell:
        co_events.append(make_event_pressure_collapse(_PRESSURE_COLLAPSE_PA, state_idx=10+len_endo))

    sol = solve_ivp(
        odes_co, (0.0, geom.L), S0, t_eval=z_eval, method='Radau',
        rtol=sol_cfg.rtol, atol=sol_cfg.atol, events=co_events
    )
    sol.pressure_collapsed = _did_event_trigger(sol)
    sol.success = bool(sol.success and not sol.pressure_collapsed)
    sol.use_real_gas_eos = is_real_eos

    # Post-calculate exact wall heat flux along z
    n_pts = len(sol.t)
    Q_wall_arr = np.zeros(n_pts)
    U_arr = np.zeros(n_pts)
    for i in range(n_pts):
        T_e = sol.y[7+len_endo, i]
        T_n = sol.y[8+len_endo, i]
        P_e = sol.y[9+len_endo, i]
        P_n = sol.y[10+len_endo, i]
        F_e = sol.y[0:7, i]
        F_n = sol.y[7:7+len_endo, i]
        U_loc = calc_U_tcr(T_e, P_e, F_e, SPECIES_TUBE,
                           T_n, P_n, F_n, species_shell,
                           geom, cat_exo, cat_endo, trans, ho_factor=ho_factor)
        U_arr[i] = U_loc
        Q_wall_arr[i] = U_loc * geom.a_H * (T_e - T_n)
    sol.U_arr = FluxArray(U_arr, z_grid=sol.t)
    sol.Q_wall_arr = FluxArray(Q_wall_arr, z_grid=sol.t)
    sol.Q_wall_tube = FluxArray(-Q_wall_arr, z_grid=sol.t)
    sol.Q_wall_shell = FluxArray(Q_wall_arr, z_grid=sol.t)
    sol.Q_wall_tube_arr = sol.Q_wall_tube
    sol.Q_wall_shell_arr = sol.Q_wall_shell

    # Volumetric heat transfer rate and centerline temperature profile (dynamic Bauer-Schluender k_er)
    R_in = geom.D_in / 2.0
    k_er_arr = np.array([
        float(
            calc_hw_tube(
                float(sol.y[7+len_endo, i]), float(sol.y[9+len_endo, i]), sol.y[0:7, i],
                SPECIES_TUBE, geom, cat_exo, trans, return_details=True
            )["k_er"]
        )
        for i in range(n_pts)
    ])
    q_vol_arr = Q_wall_arr / geom.A_tube
    T_centerline_arr = sol.y[7+len_endo, :] + (q_vol_arr * (R_in ** 2)) / (8.0 * k_er_arr)
    sol.q_vol_arr = FluxArray(q_vol_arr, z_grid=sol.t)
    sol.T_centerline_arr = FluxArray(T_centerline_arr, z_grid=sol.t)
    sol.P_shell_out = float(sol.y[10+len_endo, -1] / 1e5) if n_pts > 0 else float(P_endo_0 / 1e5)

    # Check clamp count on accepted trajectory
    sol.clamp_violations = int(
        np.sum(sol.y[0:7, :] < -1e-6)
        + np.sum(sol.y[7:7+len_endo, :] < -1e-6)
        + np.sum(sol.y[9+len_endo, :] < 0.2 * P_exo_0)
        + np.sum(sol.y[10+len_endo, :] < 0.2 * P_endo_0)
    )
    return sol


def _eval_profiles_on_grid(t_src: np.ndarray, y_src: np.ndarray, z_grid: np.ndarray) -> np.ndarray:
    """Resample IVP trajectory cleanly onto z_grid even if an event halted integration early."""
    if len(t_src) == len(z_grid) and np.allclose(t_src, z_grid, atol=1e-12):
        return y_src
    out = np.zeros((y_src.shape[0], len(z_grid)), dtype=float)
    for k in range(y_src.shape[0]):
        out[k, :] = np.interp(z_grid, t_src, y_src[k, :], left=y_src[k, 0], right=y_src[k, -1])
    return out


def solve_countercurrent(geom: ReactorGeometry, cat_exo: CatalystBedConfig, cat_endo: CatalystBedConfig,
                         trans: TransportConfig, sol_cfg: SolverConfig,
                         y_exo_0: np.ndarray, T_exo_0: float, P_exo_0: float, F_exo_total_0: float,
                         y_endo_0: np.ndarray, T_endo_0: float, P_endo_0: float, F_endo_total_0: float,
                         kinetics_mode: str = "production_vbf", cross_check_bvp: bool = False,
                         use_dynamic_thiele: bool = False,
                         ho_factor: float = 1.0,
                         full_fugacity_vbf: bool = False,
                         use_real_gas_eos: bool | None = None,
                         full_fugacity_shell: bool = False,
                         isobaric_shell: bool = False) -> tuple[object, dict]:
    """
    Solves Counter-Current TCR (Two-Point BVP) via Under-Relaxed Picard Fixed-Point Iteration.
    - Uses C^1 monotone PchipInterpolator for cross-stream axial coupling inside Radau IIA.
    - Tube integrates forward from z = 0 to L given interpolated shell fields.
    - Shell integrates along physical flow path from z = L to 0 given interpolated tube fields.
    - Checks triple convergence on R_T, R_F, and R_P (re-checked after unrelaxed synchronization pass).
    """
    is_real_eos = _resolve_eos_flag(use_real_gas_eos)
    z_points = sol_cfg.z_points
    z_grid = np.linspace(0.0, geom.L, z_points)
    xi_grid = np.linspace(0.0, geom.L, z_points)
    len_endo = len(y_endo_0)
    species_shell = SPECIES_SHELL[:len_endo]

    # Initial guesses: linear temperature profile from T_exo_0 to T_endo_0
    T_shell_prof = np.linspace(T_exo_0 + 5.0, T_endo_0, z_points)
    P_shell_prof = np.full(z_points, P_endo_0)
    F_shell_prof = np.tile(y_endo_0 * F_endo_total_0, (z_points, 1)).T

    F_exo_init = y_exo_0 * F_exo_total_0
    F_endo_init = y_endo_0 * F_endo_total_0
    S0_tube = np.concatenate([F_exo_init, [T_exo_0, P_exo_0]])
    S0_shell = np.concatenate([F_endo_init, [T_endo_0, P_endo_0]])

    tol_T = getattr(sol_cfg, 'picard_tol_T', 1e-3)
    tol_F = getattr(sol_cfg, 'picard_tol_F', 1e-5)
    tol_P = getattr(sol_cfg, 'picard_tol_P', 1.0)
    alpha = sol_cfg.picard_alpha

    ev_p_tube = make_event_pressure_collapse(_PRESSURE_COLLAPSE_PA, state_idx=8)
    ev_p_shell = make_event_pressure_collapse(_PRESSURE_COLLAPSE_PA, state_idx=len_endo+1)

    def _run_coupled_sweep(T_s_arr: np.ndarray, P_s_arr: np.ndarray, F_s_arr: np.ndarray):
        T_s_itp = PchipInterpolator(z_grid, T_s_arr)
        P_s_itp = PchipInterpolator(z_grid, P_s_arr)
        F_s_itps = [PchipInterpolator(z_grid, F_s_arr[k, :]) for k in range(len_endo)]

        def ode_tube(z, S_t):
            z_clamped = float(np.clip(z, 0.0, geom.L))
            F_exo = np.maximum(S_t[0:7], 1e-15)
            T_exo = max(S_t[7], 200.0)
            P_exo = max(S_t[8], 1e4)

            F_tot = float(np.sum(F_exo))
            y_exo = F_exo / F_tot

            T_s = float(T_s_itp(z_clamped))
            P_s = max(float(P_s_itp(z_clamped)), 1e4)
            F_s = np.maximum(np.array([float(itp(z_clamped)) for itp in F_s_itps]), 0.0)

            U_local = calc_U_tcr(T_exo, P_exo, F_exo, SPECIES_TUBE,
                                 T_s, P_s, F_s, species_shell,
                                 geom, cat_exo, cat_endo, trans, ho_factor=ho_factor)
            Q_wall = U_local * geom.a_H * (T_exo - T_s)

            if kinetics_mode == "production_vbf":
                r_meoh, r_rwgs, dH_meoh, dH_rwgs = calc_tube_kinetics_radial_quadrature(
                    T_exo, P_exo, y_exo, cat_exo, geom, kinetics_mode="production_vbf",
                    use_dynamic_thiele=use_dynamic_thiele, trans=trans,
                    F_exo_tot=F_tot, Q_wall=Q_wall,
                    full_fugacity_vbf=full_fugacity_vbf, use_real_gas_eos=is_real_eos,
                )
            else:
                r1, r2, r3 = kinetics_graaf_benchmark(
                    T_exo, P_exo, y_exo, cat_exo.eta, use_real_gas_eos=is_real_eos
                )
                r_meoh = r1 + r3
                r_rwgs = r2 - r1
                dH_meoh = calc_dH_rxn_meoh(T_exo)
                dH_rwgs = calc_dH_rxn_rwgs(T_exo)

            dF = np.zeros(7)
            dF[0] = geom.A_tube * cat_exo.rho_b * (-3.0 * r_meoh - r_rwgs)
            dF[1] = geom.A_tube * cat_exo.rho_b * (-r_meoh - r_rwgs)
            dF[2] = geom.A_tube * cat_exo.rho_b * (r_rwgs)
            dF[3] = geom.A_tube * cat_exo.rho_b * (r_meoh)
            dF[4] = geom.A_tube * cat_exo.rho_b * (r_meoh + r_rwgs)

            FCp, dH_meoh_eff, dH_rwgs_eff, Z_exo, dHdP = _compute_tube_thermo_real_gas(
                T_exo, P_exo, F_exo, y_exo, dH_meoh, dH_rwgs, is_real_eos
            )
            mw_exo = sum(y_exo[i] * MW[SPECIES_TUBE[i]] for i in range(7))
            rho_g = (P_exo * mw_exo) / (Z_exo * R_GAS * T_exo)
            u_s = (Z_exo * F_tot * R_GAS * T_exo) / (P_exo * geom.A_tube)
            dP = calc_ergun_dp(u_s, rho_g, trans.mu_exo, cat_exo.dp, cat_exo.eps, Dh=geom.Dh_tube)

            Q_rxn = geom.A_tube * cat_exo.rho_b * ((-dH_meoh_eff) * r_meoh + (-dH_rwgs_eff) * r_rwgs)
            dT = (Q_rxn - Q_wall - F_tot * dHdP * dP) / max(FCp, 1e-3)

            return np.concatenate([dF, [dT, dP]])

        sol_t = solve_ivp(
            ode_tube, (0.0, geom.L), S0_tube, t_eval=z_grid,
            method='Radau', rtol=sol_cfg.rtol, atol=sol_cfg.atol, events=[ev_p_tube]
        )
        t_collapsed = _did_event_trigger(sol_t)
        y_tube_grid = _eval_profiles_on_grid(sol_t.t, sol_t.y, z_grid)

        T_t_itp = PchipInterpolator(z_grid, y_tube_grid[7, :])
        P_t_itp = PchipInterpolator(z_grid, y_tube_grid[8, :])
        F_t_itps = [PchipInterpolator(z_grid, y_tube_grid[k, :]) for k in range(7)]

        def ode_shell(xi, S_s):
            z_act = float(np.clip(geom.L - xi, 0.0, geom.L))
            raw_F_CH = float(S_s[0])
            F_endo = np.maximum(S_s[0:len_endo], 0.0)
            T_endo = max(S_s[len_endo], 200.0)
            P_endo = max(S_s[len_endo+1], 1e4)

            F_tot = max(float(np.sum(F_endo)), 1e-15)
            y_endo = F_endo / F_tot
            if raw_F_CH <= 0.0:
                y_endo[0] = 0.0

            T_t = float(T_t_itp(z_act))
            P_t = max(float(P_t_itp(z_act)), 1e4)
            F_t = np.maximum(np.array([float(itp(z_act)) for itp in F_t_itps]), 1e-15)

            if kinetics_mode == "production_vbf":
                eff_eta_endo = "dynamic" if use_dynamic_thiele else cat_endo.eta
                r_ch = kinetics_ch_production(
                    T_endo, P_endo, y_endo, eta_endo=eff_eta_endo, rho_cat_endo=cat_endo.rho_b,
                    use_real_gas_eos=is_real_eos, full_fugacity_shell=full_fugacity_shell,
                )
            else:
                r_ch = kinetics_itoh_benchmark(
                    T_endo, P_endo, y_endo, mode="khademi_thermo", eta_endo=cat_endo.eta,
                    rho_cat_endo=cat_endo.rho_b, use_real_gas_eos=is_real_eos,
                    full_fugacity_shell=full_fugacity_shell,
                )

            dH_ch = calc_dH_rxn_ch(T_endo)

            dF = np.zeros(len_endo)
            dF[0] = geom.A_shell * cat_endo.rho_b * (-r_ch)
            dF[1] = geom.A_shell * cat_endo.rho_b * (r_ch)
            dF[2] = geom.A_shell * cat_endo.rho_b * (3.0 * r_ch)

            U_local = calc_U_tcr(T_t, P_t, F_t, SPECIES_TUBE,
                                 T_endo, P_endo, F_endo, species_shell,
                                 geom, cat_exo, cat_endo, trans, ho_factor=ho_factor)
            Q_wall = U_local * geom.a_H * (T_t - T_endo)

            FCp, dH_ch_eff, Z_endo, mu_endo, mw_endo, dHdP = _compute_shell_thermo_real_gas(
                T_endo, P_endo, F_endo, y_endo, species_shell, dH_ch, is_real_eos
            )
            if isobaric_shell:
                dP = 0.0
            else:
                rho_g = (P_endo * mw_endo) / (Z_endo * R_GAS * T_endo)
                u_s = (Z_endo * F_tot * R_GAS * T_endo) / (P_endo * geom.A_shell)
                dP = calc_ergun_dp(u_s, rho_g, mu_endo, cat_endo.dp, cat_endo.eps, Dh=geom.Dh_shell)

            Q_rxn = geom.A_shell * cat_endo.rho_b * (-dH_ch_eff) * r_ch
            dT = (Q_rxn + Q_wall - F_tot * dHdP * dP) / max(FCp, 1e-3)

            return np.concatenate([dF, [dT, dP]])

        shell_events = [] if isobaric_shell else [ev_p_shell]
        sol_s = solve_ivp(
            ode_shell, (0.0, geom.L), S0_shell, t_eval=xi_grid,
            method='Radau', rtol=sol_cfg.rtol, atol=sol_cfg.atol, events=shell_events
        )
        s_collapsed = _did_event_trigger(sol_s)
        y_shell_xi = _eval_profiles_on_grid(sol_s.t, sol_s.y, xi_grid)
        T_s_out = y_shell_xi[len_endo, :][::-1]
        P_s_out = y_shell_xi[len_endo+1, :][::-1]
        F_s_out = y_shell_xi[0:len_endo, :][:, ::-1]
        collapsed = bool(t_collapsed or s_collapsed or (not sol_t.success) or (not sol_s.success))
        return y_tube_grid, T_s_out, P_s_out, F_s_out, collapsed

    y_tube_final = None
    F_shell_new = None
    T_shell_new = None
    P_shell_new = None
    converged = False
    pressure_collapsed = False
    iterations_run = 0
    final_res_T = 0.0
    final_res_F = 0.0
    final_res_P = 0.0

    for it in range(sol_cfg.picard_max_iter):
        iterations_run = it + 1
        y_tube_final, T_shell_new, P_shell_new, F_shell_new, sweep_bad = _run_coupled_sweep(
            T_shell_prof, P_shell_prof, F_shell_prof
        )

        res_T = float(np.max(np.abs(T_shell_new - T_shell_prof)))
        res_F = float(np.max(np.abs(F_shell_new - F_shell_prof) / np.maximum(F_shell_prof, 1e-6)))
        res_P = float(np.max(np.abs(P_shell_new - P_shell_prof)))

        final_res_T, final_res_F, final_res_P = res_T, res_F, res_P

        if sweep_bad:
            pressure_collapsed = True
            converged = False
            break

        if res_T < tol_T and res_F < tol_F and res_P < tol_P:
            # Verify an unrelaxed (alpha = 1.0) synchronized sweep BEFORE declaring convergence
            T_sync_in = T_shell_new.copy()
            P_sync_in = P_shell_new.copy()
            F_sync_in = F_shell_new.copy()
            y_tube_sync, T_shell_sync, P_shell_sync, F_shell_sync, sync_bad = _run_coupled_sweep(
                T_sync_in, P_sync_in, F_sync_in
            )
            sync_res_T = float(np.max(np.abs(T_shell_sync - T_sync_in)))
            sync_res_F = float(np.max(np.abs(F_shell_sync - F_sync_in) / np.maximum(F_sync_in, 1e-6)))
            sync_res_P = float(np.max(np.abs(P_shell_sync - P_sync_in)))

            y_tube_final = y_tube_sync
            T_shell_new, P_shell_new, F_shell_new = T_shell_sync, P_shell_sync, F_shell_sync
            final_res_T, final_res_F, final_res_P = sync_res_T, sync_res_F, sync_res_P

            if sync_bad:
                pressure_collapsed = True
                converged = False
                break

            if final_res_T <= tol_T and final_res_F <= tol_F and final_res_P <= tol_P:
                converged = True
                break

            # Unrelaxed jump still exceeded tolerances: continue damped Picard from T_sync_in/T_shell_sync
            T_shell_prof = alpha * T_shell_sync + (1.0 - alpha) * T_sync_in
            P_shell_prof = alpha * P_shell_sync + (1.0 - alpha) * P_sync_in
            F_shell_prof = alpha * F_shell_sync + (1.0 - alpha) * F_sync_in
            continue

        T_shell_prof = alpha * T_shell_new + (1.0 - alpha) * T_shell_prof
        P_shell_prof = alpha * P_shell_new + (1.0 - alpha) * P_shell_prof
        F_shell_prof = alpha * F_shell_new + (1.0 - alpha) * F_shell_prof

    if not converged and not pressure_collapsed:
        print(
            f"  [!] Picard iteration reached max iterations ({sol_cfg.picard_max_iter}). "
            f"Residual T: {final_res_T:.2e}, F: {final_res_F:.2e}, P: {final_res_P:.2e}"
        )

    # Build paired final solution object
    sol_final = CounterSolution()
    sol_final.t = z_grid
    total_states = 7 + len_endo + 4
    sol_final.y = np.zeros((total_states, z_points))
    sol_final.y[0:7, :] = y_tube_final[0:7, :]
    sol_final.y[7:7+len_endo, :] = F_shell_new
    sol_final.y[7+len_endo, :] = y_tube_final[7, :]
    sol_final.y[8+len_endo, :] = T_shell_new
    sol_final.y[9+len_endo, :] = y_tube_final[8, :]
    sol_final.y[10+len_endo, :] = P_shell_new
    sol_final.success = bool(converged and not pressure_collapsed)
    sol_final.pressure_collapsed = bool(pressure_collapsed)
    sol_final.use_real_gas_eos = is_real_eos

    # Evaluate exact wall heat flux profile with machine precision equality
    Q_wall_arr = np.zeros(z_points)
    U_arr = np.zeros(z_points)
    for i in range(z_points):
        T_e = sol_final.y[7+len_endo, i]
        T_n = sol_final.y[8+len_endo, i]
        P_e = sol_final.y[9+len_endo, i]
        P_n = sol_final.y[10+len_endo, i]
        F_e = sol_final.y[0:7, i]
        F_n = sol_final.y[7:7+len_endo, i]
        U_loc = calc_U_tcr(T_e, P_e, F_e, SPECIES_TUBE,
                           T_n, P_n, F_n, species_shell,
                           geom, cat_exo, cat_endo, trans, ho_factor=ho_factor)
        U_arr[i] = U_loc
        Q_wall_arr[i] = U_loc * geom.a_H * (T_e - T_n)
    sol_final.U_arr = FluxArray(U_arr, z_grid=z_grid)
    sol_final.Q_wall_arr = FluxArray(Q_wall_arr, z_grid=z_grid)
    sol_final.Q_wall_tube = FluxArray(-Q_wall_arr, z_grid=z_grid)
    sol_final.Q_wall_shell = FluxArray(Q_wall_arr, z_grid=z_grid)
    sol_final.Q_wall_tube_arr = sol_final.Q_wall_tube
    sol_final.Q_wall_shell_arr = sol_final.Q_wall_shell

    # Volumetric heat transfer rate and centerline temperature profile (dynamic Bauer-Schluender k_er)
    R_in = geom.D_in / 2.0
    k_er_arr = np.array([
        float(
            calc_hw_tube(
                float(sol_final.y[7+len_endo, i]), float(sol_final.y[9+len_endo, i]), sol_final.y[0:7, i],
                SPECIES_TUBE, geom, cat_exo, trans, return_details=True
            )["k_er"]
        )
        for i in range(z_points)
    ])
    q_vol_arr = Q_wall_arr / geom.A_tube
    T_centerline_arr = sol_final.y[7+len_endo, :] + (q_vol_arr * (R_in ** 2)) / (8.0 * k_er_arr)
    sol_final.q_vol_arr = FluxArray(q_vol_arr, z_grid=z_grid)
    sol_final.T_centerline_arr = FluxArray(T_centerline_arr, z_grid=z_grid)
    sol_final.P_shell_out = float(P_shell_new[0] / 1e5)

    sol_final.clamp_violations = int(
        np.sum(sol_final.y[0:7, :] < -1e-6)
        + np.sum(sol_final.y[7:7+len_endo, :] < -1e-6)
        + np.sum(sol_final.y[9+len_endo, :] < 0.2 * P_exo_0)
        + np.sum(sol_final.y[10+len_endo, :] < 0.2 * P_endo_0)
    )

    info = {
        'converged': converged,
        'pressure_collapsed': pressure_collapsed,
        'iterations': iterations_run,
        'final_res_T': final_res_T,
        'final_res_F': final_res_F,
        'final_res_P': final_res_P,
        'R_T': final_res_T,
        'R_F': final_res_F,
        'R_P': final_res_P,
        'clamp_violations': sol_final.clamp_violations,
        'bvp_cross_check': None,
        'max_relative_deviation': None
    }

    if cross_check_bvp and converged and not pressure_collapsed:
        cross_res = cross_check_countercurrent_bvp(
            sol_final, geom, cat_exo, cat_endo, trans,
            y_exo_0, T_exo_0, P_exo_0, F_exo_total_0,
            y_endo_0, T_endo_0, P_endo_0, F_endo_total_0,
            kinetics_mode=kinetics_mode,
            use_dynamic_thiele=use_dynamic_thiele,
            ho_factor=ho_factor,
            full_fugacity_vbf=full_fugacity_vbf,
            use_real_gas_eos=is_real_eos,
            full_fugacity_shell=full_fugacity_shell,
        )
        info['bvp_cross_check'] = cross_res
        info['max_relative_deviation'] = cross_res['max_rel_deviation']
        sol_final.bvp_cross_check = cross_res

    return sol_final, info
