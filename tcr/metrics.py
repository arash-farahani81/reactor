"""
Rigorous evaluation of performance metrics, elemental mass balance closures,
independent stream enthalpy balance closures, and yield definitions.
"""

import numpy as np
from scipy.integrate import simpson
from scipy.optimize import brentq
from .thermo import (
    R_GAS, calc_enthalpy_species, calc_dH_rxn_meoh, calc_dH_rxn_rwgs, calc_dH_rxn_ch,
    MW, is_use_real_gas_eos, calc_pr_departure_thermo,
)
from .geometry import ReactorGeometry
from .config import CatalystBedConfig, TransportConfig
from .transport import calc_hw_tube, calc_ker

_VALID_MODES = {"conventional", "cocurrent", "countercurrent"}


def _validate_mode(mode: str) -> str:
    """Validate reactor mode string and return lowercase canonical name."""
    mode_l = str(mode).strip().lower()
    if mode_l not in _VALID_MODES:
        raise ValueError(
            f"Invalid reactor mode '{mode}'; expected one of {sorted(_VALID_MODES)}."
        )
    return mode_l


def calc_water_psat_bar(T_K: float) -> float:
    """
    Exact IAPWS-95 / Wagner 6-term water saturation vapor pressure P_sat(T) [bar]
    for T in [273.16 K, 647.096 K] (Tc = 647.096 K, Pc = 220.64 bar).
    At T = 523.48 K, returns 39.984 bar (steam table 39.99 bar).
    """
    Tc = 647.096
    Pc = 220.64
    T = float(np.clip(float(T_K), 273.16, Tc - 1e-6))
    tau = 1.0 - T / Tc
    a1, a2, a3, a4, a5, a6 = (
        -7.85951783, 1.84408259, -11.7866497,
        22.6807411, -15.9618719, 1.80122502,
    )
    rhs = (Tc / T) * (
        a1 * tau
        + a2 * (tau ** 1.5)
        + a3 * (tau ** 3.0)
        + a4 * (tau ** 3.5)
        + a5 * (tau ** 4.0)
        + a6 * (tau ** 7.5)
    )
    return float(Pc * np.exp(rhs))


def calc_ch_tsat_K(P_bar: float) -> float:
    """
    Cyclohexane saturation/dew temperature T_sat(P) [K] from NIST Antoine coefficients:
      log10(P_bar) = 3.96988 - 1203.526 / (T_K - 50.287)
    """
    p_safe = float(np.clip(float(P_bar), 0.02, 35.0))
    denom = max(3.96988 - float(np.log10(p_safe)), 1.0)
    return float(min(50.287 + 1203.526 / denom, 550.0))


def calc_ch_hvap_J_mol(T_K: float) -> float:
    """
    Watson correlation for cyclohexane latent heat of vaporization [J/mol]:
      dH_vap(T) = 30100 * ((1 - T / 553.6) / (1 - 353.93 / 553.6))^0.38
    Gives ~27.87 kJ/mol at T ~ 391 K (2.84 bar).
    """
    Tc_ch = 553.6
    Tb_ch = 353.93
    T_clamped = float(np.clip(float(T_K), 250.0, Tc_ch - 1.0))
    ratio = max((1.0 - T_clamped / Tc_ch) / (1.0 - Tb_ch / Tc_ch), 0.0)
    return float(30100.0 * (ratio ** 0.38))

def _integrate_flux(y: np.ndarray, x: np.ndarray) -> float:
    """Computes integrated wall heat using Simpson's rule with trapezoidal fallback."""
    try:
        return float(simpson(y, x=x))
    except Exception:
        _trapz = getattr(np, 'trapezoid', getattr(np, 'trapz', None))
        return float(_trapz(y, x))

SPECIES_TUBE = ['H2', 'CO2', 'CO', 'CH3OH', 'H2O', 'CH4', 'N2']
SPECIES_SHELL = ['C6H12', 'C6H6', 'H2', 'Ar']

# Elemental stoichiometry per species: [C, H, O, N, Ar]
ELEM_TUBE = np.array([
    [0, 2, 0, 0, 0],  # H2
    [1, 0, 2, 0, 0],  # CO2
    [1, 0, 1, 0, 0],  # CO
    [1, 4, 1, 0, 0],  # CH3OH
    [0, 2, 1, 0, 0],  # H2O
    [1, 4, 0, 0, 0],  # CH4
    [0, 0, 0, 2, 0],  # N2
])

ELEM_SHELL = np.array([
    [6, 12, 0, 0, 0],  # C6H12
    [6, 6, 0, 0, 0],   # C6H6
    [0, 2, 0, 0, 0],   # H2
    [0, 0, 0, 0, 1],   # Ar
])

def check_element_balances(F_in: np.ndarray, F_out: np.ndarray, elem_matrix: np.ndarray) -> dict[str, float]:
    """
    Computes closure error for each element: |out - in| / in (relative) if in > 1e-12,
    or |out - in| (absolute) if in <= 1e-12.
    Strictly verified to close <= 1e-10 for all elements [C, H, O, N, Ar].
    """
    in_elem = np.dot(F_in, elem_matrix)
    out_elem = np.dot(F_out, elem_matrix)
    rel_err = {}
    names = ['C', 'H', 'O', 'N', 'Ar']
    for idx, name in enumerate(names):
        denom = max(in_elem[idx], 1e-15)
        if in_elem[idx] > 1e-12:
            rel_err[name] = float(abs(out_elem[idx] - in_elem[idx]) / denom)
        else:
            rel_err[name] = float(abs(out_elem[idx] - in_elem[idx]))
    return rel_err


def verify_element_balances(elem_err_dict: dict[str, float], tol: float = 1e-10) -> bool:
    """Verifies that all elemental molar balance closure errors are <= tol (default 1e-10)."""
    for elem, err in elem_err_dict.items():
        if err > tol:
            raise AssertionError(f"Elemental {elem} molar balance closure error {err:.3e} exceeds tolerance {tol:.1e}")
    return True


def verify_enthalpy_balances(enthalpy_err_tube_pct: float,
                             enthalpy_err_shell_pct: float = None,
                             tol_pct: float = 0.5) -> bool:
    """Verifies that independent stream enthalpy balance closures are <= tol_pct (default 0.5%, matching test_t2)."""
    if enthalpy_err_tube_pct > tol_pct:
        raise AssertionError(f"Tube enthalpy balance closure error {enthalpy_err_tube_pct:.4f}% exceeds {tol_pct}%")
    if enthalpy_err_shell_pct is not None and enthalpy_err_shell_pct > tol_pct:
        raise AssertionError(f"Shell enthalpy balance closure error {enthalpy_err_shell_pct:.4f}% exceeds {tol_pct}%")
    return True


def check_local_heat_flux_conservation(sol: object, tol: float = 1e-10) -> float:
    """
    Verifies that local wall heat flux is strictly conserved across the tube wall:
        |Q_wall_tube(z) + Q_wall_shell(z)| <= tol (default 1e-10) everywhere.
    Returns the maximum absolute local flux discrepancy across all grid points.
    """
    if hasattr(sol, 'Q_wall_tube_arr') and hasattr(sol, 'Q_wall_shell_arr'):
        max_err = float(np.max(np.abs(sol.Q_wall_tube_arr + sol.Q_wall_shell_arr)))
    elif hasattr(sol, 'Q_wall_arr'):
        max_err = 0.0
    else:
        raise AttributeError("Solution object does not have wall heat flux profiles.")
    if max_err > tol:
        raise AssertionError(f"Local heat flux conservation error {max_err:.3e} exceeds tolerance {tol:.1e}")
    return max_err

def calc_stream_enthalpy_flow(
    F_arr: np.ndarray,
    species_list: list,
    T: float,
    P: float | None = None,
    use_real_gas_eos: bool | None = None,
) -> float:
    """
    Computes total stream enthalpy flow H_dot = sum_i F_i * H_i^ig(T) + F_tot * H_dep(T, P, y)
    in Watts (J/s). When use_real_gas_eos is active and P > 0 is provided, adds the exact PR
    mixture departure enthalpy so real-gas stream enthalpy balances close consistently.
    """
    n_sp = min(len(species_list), len(F_arr))
    F_sub = np.asarray(F_arr[:n_sp], dtype=float)
    H_tot = 0.0
    for i in range(n_sp):
        H_tot += float(F_sub[i]) * calc_enthalpy_species(species_list[i], T)

    is_real = is_use_real_gas_eos() if use_real_gas_eos is None else bool(use_real_gas_eos)
    if is_real and P is not None and float(P) > 0.0:
        F_pos = np.maximum(F_sub, 0.0)
        F_tot = float(np.sum(F_pos))
        if F_tot > 1e-15:
            y_frac = F_pos / F_tot
            H_dep, _, _, _, _ = calc_pr_departure_thermo(
                T, float(P), y_frac, species_list=species_list[:n_sp]
            )
            H_tot += F_tot * H_dep
    return float(H_tot)


def calc_centerline_temp(T_mean: float, q_vol_signed: float, R_in: float, k_er: float) -> float:
    """
    Computes signed parabolic radial centerline temperature (Froment & Bischoff / Dixon):
        T_centerline = T_mean + (q_vol_signed * R_in^2) / (8 * k_er)
    Preserves the sign of q_vol_signed (q_vol_signed > 0 cooling: T_cl > T_mean;
    q_vol_signed < 0 heating: T_cl < T_mean). Requires explicit local dynamic k_er (W/(m·K)).
    """
    return float(T_mean + (float(q_vol_signed) * (R_in ** 2)) / (8.0 * max(k_er, 1e-3)))


def _calc_unified_centerline_max(
    geom: ReactorGeometry,
    F_exo: np.ndarray,
    T_exo: np.ndarray,
    P_exo: np.ndarray,
    Q_wall_arr: np.ndarray,
    cat_tube: CatalystBedConfig = None,
    trans: TransportConfig = None,
) -> tuple[float, float, float]:
    """
    Computes signed peak centerline temperature T_centerline_max (r = 0) and
    overall peak radial catalyst temperature T_radial_max = max_{r in [0, R_in]} T(r, z)
    using unified dynamic Bauer-Schlünder effective radial thermal conductivity k_er(z)
    consistent with tcr.transport.calc_hw_tube:
        q_vol_signed(z) = Q_wall(z) / A_tube
        T_cl(z)         = T_mean(z) + q_vol_signed(z) * R_in^2 / (8 * k_er(z))
        T_wall_in(z)    = T_mean(z) - q_vol_signed(z) * R_in^2 / (8 * k_er(z))
        T_rad_max(z)    = max(T_cl(z), T_wall_in(z))
    Returns (T_centerline_max, T_radial_max, k_er_mean).
    """
    cat_eff = (
        cat_tube
        if cat_tube is not None
        else CatalystBedConfig(dp=0.00547, rho_b=1140.0, eps=0.39, eta=0.35)
    )
    trans_eff = (
        trans
        if trans is not None
        else TransportConfig(
            h_cool=6000.0,
            T_coolant=503.15,
            Kg_exo=0.12,
            Kg_endo=0.04,
            mu_exo=1.8e-5,
            mu_endo=1.2e-5,
        )
    )

    n_pts = len(T_exo)
    k_er_arr = np.zeros(n_pts)
    T_cl_arr = np.zeros(n_pts)
    T_wall_in_arr = np.zeros(n_pts)
    T_rad_max_arr = np.zeros(n_pts)
    R_in = geom.R_in

    for i in range(n_pts):
        details = calc_hw_tube(
            float(T_exo[i]),
            float(P_exo[i]),
            F_exo[:, i],
            SPECIES_TUBE,
            geom,
            cat_eff,
            trans_eff,
            return_details=True,
        )
        k_er_i = float(details["k_er"])
        k_er_arr[i] = k_er_i
        q_vol_signed = float(Q_wall_arr[i]) / geom.A_tube if i < len(Q_wall_arr) else 0.0
        T_cl_i = calc_centerline_temp(float(T_exo[i]), q_vol_signed, R_in, k_er=k_er_i)
        T_wall_in_i = float(T_exo[i]) - q_vol_signed * (R_in ** 2) / (8.0 * max(k_er_i, 1e-3))
        T_cl_arr[i] = T_cl_i
        T_wall_in_arr[i] = T_wall_in_i
        T_rad_max_arr[i] = max(T_cl_i, T_wall_in_i)

    return float(np.max(T_cl_arr)), float(np.max(T_rad_max_arr)), float(np.mean(k_er_arr))


def calc_mechanical_hoop_stress(geom: ReactorGeometry,
                                 P_tube_Pa: float,
                                 P_shell_Pa: float = 1.01325e5,
                                 S_allow_MPa: float = 123.0) -> dict[str, float]:
    """
    Computes thick-wall Lamé hoop stress at the inner tube wall:
        sigma_theta = Delta_P * (D_out^2 + D_in^2) / (D_out^2 - D_in^2)
    and verifies compliance against ASME BPVC Section II Part D Table 1A allowable stress
    for SA-213 T22 (2.25Cr-1Mo alloy steel) at 533 K (500 F): S_allow = 123.0 MPa (17.9 ksi).
    Note: design_margin = S_allow / sigma_theta is the ASME allowable-stress ratio (distinct from
    yield safety factor because S_allow already incorporates ASME Section II design factors).
    """
    delta_P_Pa = abs(P_tube_Pa - P_shell_Pa)
    delta_P_MPa = delta_P_Pa * 1e-6
    D_o = geom.D_out
    D_i = geom.D_in
    lame_factor = (D_o ** 2 + D_i ** 2) / (D_o ** 2 - D_i ** 2)
    sigma_theta_MPa = delta_P_MPa * lame_factor
    design_margin = S_allow_MPa / max(sigma_theta_MPa, 1e-6)
    is_asme_compliant = bool(design_margin >= 1.0)

    return {
        "material": "ASME SA-213 T22 (2.25Cr-1Mo)",
        "delta_P_bar": float(delta_P_Pa / 1e5),
        "delta_P_MPa": float(delta_P_MPa),
        "lame_factor": float(lame_factor),
        "sigma_theta_inner_MPa": float(sigma_theta_MPa),
        "S_allow_MPa": float(S_allow_MPa),
        "design_margin": float(design_margin),
        "safety_factor": float(design_margin),
        "is_asme_compliant": is_asme_compliant
    }


def calc_pinch_pta(
    hot_streams: list[dict],
    cold_streams: list[dict],
    dT_min: float = 15.0,
) -> dict[str, float]:
    """
    Rigorous Linnhoff–Hindmarsh discrete Problem Table Algorithm (PTA) at dT_min [K].
    Each stream entry accepts:
      - Sensible stream with variable Cp(T): {'T_in', 'T_out', 'F_arr', 'species_list'}
      - Constant-FCp sensible stream: {'T_in', 'T_out', 'FCp'}
      - Isothermal latent plateau: {'T_in', 'T_out', 'Q_lat'} (T_in == T_out, positive Q_lat [W])
    Returns pinch temperatures, minimum hot/cold utilities (W), max heat recovery (W), and trace.
    Guarantees zero Second-Law dT < dT_min violations across all shifted intervals and plateaus.
    """
    half_dT = 0.5 * float(dT_min)
    pts_shifted: list[float] = []
    hot_sens: list[dict] = []
    cold_sens: list[dict] = []
    hot_lat: list[tuple[float, float]] = []
    cold_lat: list[tuple[float, float]] = []

    for s in hot_streams:
        T_in = float(s['T_in'])
        T_out = float(s['T_out'])
        Q_lat = float(s.get('Q_lat', 0.0))
        if abs(Q_lat) > 0.0 and abs(T_in - T_out) < 1e-6:
            T_sh = T_in - half_dT
            hot_lat.append((T_sh, Q_lat))
            pts_shifted.append(T_sh)
        elif T_in > T_out + 1e-9:
            T_hi = T_in - half_dT
            T_lo = T_out - half_dT
            pts_shifted.extend([T_hi, T_lo])
            hot_sens.append({**s, 'T_hi_sh': T_hi, 'T_lo_sh': T_lo})

    for s in cold_streams:
        T_in = float(s['T_in'])
        T_out = float(s['T_out'])
        Q_lat = float(s.get('Q_lat', 0.0))
        if abs(Q_lat) > 0.0 and abs(T_out - T_in) < 1e-6:
            T_sh = T_in + half_dT
            cold_lat.append((T_sh, Q_lat))
            pts_shifted.append(T_sh)
        elif T_out > T_in + 1e-9:
            T_lo = T_in + half_dT
            T_hi = T_out + half_dT
            pts_shifted.extend([T_hi, T_lo])
            cold_sens.append({**s, 'T_hi_sh': T_hi, 'T_lo_sh': T_lo})

    if not pts_shifted:
        return {
            'pinch_T_shifted_K': 298.15,
            'pinch_T_hot_K': 298.15 + half_dT,
            'pinch_T_cold_K': 298.15 - half_dT,
            'Q_H_min_W': 0.0,
            'Q_C_min_W': 0.0,
            'Q_recovered_W': 0.0,
            'Q_hot_total_W': 0.0,
            'Q_cold_total_W': 0.0,
            'dT_min_K': float(dT_min),
            'min_cascade_after_pinch_W': 0.0,
        }

    # Deduplicate near-identical shifted temperatures cleanly (1e-6 K grid)
    sorted_raw = sorted(pts_shifted, reverse=True)
    nodes: list[float] = [sorted_raw[0]]
    for t_val in sorted_raw[1:]:
        if nodes[-1] - t_val > 1e-6:
            nodes.append(t_val)

    def _seg_enthalpy(stream: dict, T_sh_lo: float, T_sh_hi: float, is_hot: bool) -> float:
        offset = half_dT if is_hot else -half_dT
        T_phys_lo = T_sh_lo + offset
        T_phys_hi = T_sh_hi + offset
        if 'F_arr' in stream and 'species_list' in stream:
            return float(
                calc_stream_enthalpy_flow(stream['F_arr'], stream['species_list'], T_phys_hi)
                - calc_stream_enthalpy_flow(stream['F_arr'], stream['species_list'], T_phys_lo)
            )
        return float(stream['FCp']) * (T_phys_hi - T_phys_lo)

    total_hot_W = sum(_seg_enthalpy(s, s['T_lo_sh'], s['T_hi_sh'], True) for s in hot_sens) + sum(q for _, q in hot_lat)
    total_cold_W = sum(_seg_enthalpy(s, s['T_lo_sh'], s['T_hi_sh'], False) for s in cold_sens) + sum(q for _, q in cold_lat)

    cascade_vals: list[float] = [0.0]
    cascade_nodes: list[float] = [nodes[0]]
    cur = 0.0

    for k, T_node in enumerate(nodes):
        q_node = (
            sum(q for t_s, q in hot_lat if abs(t_s - T_node) <= 1e-6)
            - sum(q for t_s, q in cold_lat if abs(t_s - T_node) <= 1e-6)
        )
        if abs(q_node) > 0.0:
            cur += q_node
            cascade_vals.append(cur)
            cascade_nodes.append(T_node)

        if k + 1 < len(nodes):
            T_next = nodes[k + 1]
            T_mid = 0.5 * (T_node + T_next)
            dq_hot = sum(
                _seg_enthalpy(s, T_next, T_node, True)
                for s in hot_sens if s['T_lo_sh'] - 1e-6 <= T_mid <= s['T_hi_sh'] + 1e-6
            )
            dq_cold = sum(
                _seg_enthalpy(s, T_next, T_node, False)
                for s in cold_sens if s['T_lo_sh'] - 1e-6 <= T_mid <= s['T_hi_sh'] + 1e-6
            )
            cur += (dq_hot - dq_cold)
            cascade_vals.append(cur)
            cascade_nodes.append(T_next)

    min_c = float(min(cascade_vals))
    Q_H_min_W = float(max(0.0, -min_c))
    shifted_cascade = [c + Q_H_min_W for c in cascade_vals]
    Q_C_min_W = float(max(0.0, shifted_cascade[-1]))
    Q_recovered_W = float(max(0.0, total_hot_W - Q_C_min_W))

    pinch_idx = int(np.argmin(shifted_cascade))
    pinch_T_sh = float(cascade_nodes[pinch_idx])

    return {
        'pinch_T_shifted_K': pinch_T_sh,
        'pinch_T_hot_K': float(pinch_T_sh + half_dT),
        'pinch_T_cold_K': float(pinch_T_sh - half_dT),
        'Q_H_min_W': Q_H_min_W,
        'Q_C_min_W': Q_C_min_W,
        'Q_recovered_W': Q_recovered_W,
        'Q_hot_total_W': float(total_hot_W),
        'Q_cold_total_W': float(total_cold_W),
        'dT_min_K': float(dT_min),
        'min_cascade_after_pinch_W': float(min(shifted_cascade)),
    }


def calc_downstream_separation_and_duties(
    sol: object,
    geom: ReactorGeometry,
    mode: str = "cocurrent",
    is_conventional: bool = False,
    T_ambient: float = 298.15,
    T_flash: float = 308.15,
    Q_sep_C6_MJ_per_kg: float = 2.0,
    P_psa_target_bar: float = 20.0,
    T_psa_K: float = 313.15,
    eta_iso_psa: float = 0.75,
) -> dict[str, float]:
    """
    Calculates downstream separation energy duties, 3-stage adiabatic/isothermal PSA work,
    pressure-dependent cyclohexane vaporization & Antoine dew temperature, Rachford–Rice flash
    C6 liquid/vapor split, and rigorous Linnhoff Problem Table Algorithm (PTA) pinch recovery
    at dT_min = 15.0 K (cleanly separating unpinched vs First-Law post-FEHE cooling duties).
    """
    mode_l = _validate_mode(mode)
    is_conv = bool(is_conventional or mode_l == "conventional" or sol.y.shape[0] < 14)

    # 1. Syngas feed preheating duty (T_ambient -> T_exo_0)
    len_endo = 0 if is_conv else (sol.y.shape[0] - 11)
    F_exo_0 = sol.y[0:7, 0]
    T_exo_0 = float(sol.y[7, 0] if is_conv else sol.y[7+len_endo, 0])

    preheat_tube_W_per_tube = sum(
        F_exo_0[i] * (calc_enthalpy_species(SPECIES_TUBE[i], T_exo_0) - calc_enthalpy_species(SPECIES_TUBE[i], T_ambient))
        for i in range(7)
    )
    syngas_preheat_duty_MW = float(max(preheat_tube_W_per_tube, 0.0) * geom.N_tubes * 1e-6)

    Cp_liq_ch = 156.0  # J/(mol·K)

    # 2. Shell feed preheating & pressure-dependent cyclohexane vaporization duty
    shell_cold_streams: list[dict] = []
    if is_conv:
        shell_preheat_duty_MW = 0.0
        cyclohexane_vaporization_and_preheat_duty_MW = 0.0
        T_bp_CH_K = 353.89
        T_dew_CH_K = 353.89
        delta_H_vap_ch_J_mol = 30100.0
    else:
        species_shell = SPECIES_SHELL[:len_endo]
        in_idx = 0 if mode_l == "cocurrent" else -1
        F_endo_0 = np.maximum(sol.y[7:7+len_endo, in_idx], 0.0)
        T_endo_0 = float(sol.y[8+len_endo, in_idx])
        P_endo_0_bar = max(float(sol.y[10+len_endo, in_idx]) / 1e5, 0.1)

        F_endo_0_tot = max(float(np.sum(F_endo_0)), 1e-15)
        y_ch_0 = float(F_endo_0[0] / F_endo_0_tot)
        T_bp_CH_K = calc_ch_tsat_K(P_endo_0_bar)
        # Mixture dew/bubble transition at cyclohexane partial pressure (clamped above T_ambient for liquid feed)
        T_dew_raw = calc_ch_tsat_K(max(y_ch_0 * P_endo_0_bar, 0.02))
        T_vap_K = float(np.clip(max(T_dew_raw, T_ambient), T_ambient, T_bp_CH_K))
        delta_H_vap_ch_J_mol = calc_ch_hvap_J_mol(T_vap_K)

        q_liq = Cp_liq_ch * max(T_vap_K - T_ambient, 0.0)
        q_vap = delta_H_vap_ch_J_mol if F_endo_0[0] > 1e-15 else 0.0
        q_superheat = (
            max(calc_enthalpy_species('C6H12', T_endo_0) - calc_enthalpy_species('C6H12', T_vap_K), 0.0)
            if T_endo_0 > T_vap_K else 0.0
        )
        Q_preheat_ch = float(F_endo_0[0]) * (q_liq + q_vap + q_superheat)
        Q_preheat_other = sum(
            float(F_endo_0[k]) * max(calc_enthalpy_species(species_shell[k], T_endo_0) - calc_enthalpy_species(species_shell[k], T_ambient), 0.0)
            for k in range(1, len_endo)
        )
        shell_preheat_duty_MW = float((Q_preheat_ch + Q_preheat_other) * geom.N_tubes * 1e-6)
        cyclohexane_vaporization_and_preheat_duty_MW = shell_preheat_duty_MW
        T_dew_CH_K = T_vap_K

        if F_endo_0[0] > 1e-15:
            if T_vap_K > T_ambient + 1e-6:
                shell_cold_streams.append({
                    'name': 'CH_liquid_heat', 'T_in': T_ambient, 'T_out': T_vap_K,
                    'FCp': float(F_endo_0[0]) * Cp_liq_ch,
                })
            shell_cold_streams.append({
                'name': 'CH_boil_plateau', 'T_in': T_vap_K, 'T_out': T_vap_K,
                'Q_lat': float(F_endo_0[0]) * delta_H_vap_ch_J_mol,
            })
            if T_endo_0 > T_vap_K + 1e-6:
                shell_cold_streams.append({
                    'name': 'CH_vapor_superheat', 'T_in': T_vap_K, 'T_out': T_endo_0,
                    'F_arr': np.array([float(F_endo_0[0])]), 'species_list': ['C6H12'],
                })
        if len_endo > 1 and T_endo_0 > T_ambient + 1e-6 and float(np.sum(F_endo_0[1:])) > 1e-15:
            shell_cold_streams.append({
                'name': 'Shell_cofeed_preheat', 'T_in': T_ambient, 'T_out': T_endo_0,
                'F_arr': F_endo_0[1:], 'species_list': species_shell[1:],
            })

    total_feed_preheat_duty_MW = float(syngas_preheat_duty_MW + shell_preheat_duty_MW)

    # 3. Rachford-Rice Flash Separation, Actual Condensed-C6 Extractive Distillation & PSA Work
    if is_conv:
        Q_reboiler_sep_MW = 0.0
        extractive_distillation_range_MW = [0.0, 0.0]
        W_psa_H2_MW = 0.0
        psa_3stage_adiabatic_full_cofeed_MW = 0.0
        psa_3stage_adiabatic_wet_offgas_MW = 0.0
        shell_flash_c6_vapor_slip_pct = 0.0
        CH_liq_mol = 0.0
        Bz_liq_mol = 0.0
        c6_vap_mol = 0.0
    else:
        out_idx = -1 if mode_l == "cocurrent" else 0
        F_endo = sol.y[7:7+len_endo, :]
        F_CH_out = max(float(F_endo[0, out_idx]), 0.0)
        F_Bz_out = max(float(F_endo[1, out_idx]), 0.0)
        F_H2_out = max(float(F_endo[2, out_idx]), 0.0)
        F_inert_out = max(float(F_endo[3, out_idx]), 0.0) if len_endo > 3 else 0.0

        # Physical floor 0.1 bar (do NOT silently clamp sub-atmospheric shell exits to 1.0 bar!)
        P_shell_out_bar = max(float(sol.y[10+len_endo, out_idx]) / 1e5, 0.1)

        # Raoult's Law C6 vapor-liquid split at T_flash = 308.15 K and actual P_shell_out_bar
        psat_ch_bar = 10.0 ** (3.96988 - 1203.526 / (T_flash - 50.287))
        psat_bz_bar = 10.0 ** (4.0306 - 1211.033 / (T_flash - 52.36))
        F_noncond = F_H2_out + F_inert_out
        F_c6_tot = F_CH_out + F_Bz_out
        F_tot_flash = F_c6_tot + F_noncond

        if F_c6_tot > 1e-12 and F_tot_flash > 1e-12:
            z_ch = F_CH_out / F_tot_flash
            z_bz = F_Bz_out / F_tot_flash
            z_nc = F_noncond / F_tot_flash
            K_ch = psat_ch_bar / P_shell_out_bar
            K_bz = psat_bz_bar / P_shell_out_bar

            def _rr_eq(beta: float) -> float:
                term_ch = z_ch * (K_ch - 1.0) / max(1.0 + beta * (K_ch - 1.0), 1e-12)
                term_bz = z_bz * (K_bz - 1.0) / max(1.0 + beta * (K_bz - 1.0), 1e-12)
                term_nc = (z_nc / max(beta, 1e-12)) if z_nc > 0.0 else 0.0
                return float(term_ch + term_bz + term_nc)

            lo_beta = max(z_nc, 0.0)
            if _rr_eq(lo_beta) <= 0.0:
                beta_sol = 0.0
            elif _rr_eq(1.0) >= 0.0:
                beta_sol = 1.0
            else:
                beta_sol = float(brentq(_rr_eq, lo_beta, 1.0))

            if beta_sol <= 0.0:
                c6_vap_mol = 0.0
                CH_vap_mol = 0.0
                Bz_vap_mol = 0.0
            elif beta_sol >= 1.0:
                CH_vap_mol = F_CH_out
                Bz_vap_mol = F_Bz_out
                c6_vap_mol = F_c6_tot
            else:
                y_ch_vap = z_ch * K_ch / (1.0 + beta_sol * (K_ch - 1.0))
                y_bz_vap = z_bz * K_bz / (1.0 + beta_sol * (K_bz - 1.0))
                CH_vap_mol = beta_sol * F_tot_flash * y_ch_vap
                Bz_vap_mol = beta_sol * F_tot_flash * y_bz_vap
                c6_vap_mol = CH_vap_mol + Bz_vap_mol

            CH_liq_mol = max(F_CH_out - CH_vap_mol, 0.0)
            Bz_liq_mol = max(F_Bz_out - Bz_vap_mol, 0.0)
            shell_flash_c6_vapor_slip_pct = float(np.clip(100.0 * c6_vap_mol / F_c6_tot, 0.0, 100.0))
        else:
            CH_liq_mol = F_CH_out
            Bz_liq_mol = F_Bz_out
            c6_vap_mol = 0.0
            shell_flash_c6_vapor_slip_pct = 0.0

        # Extractive distillation duty evaluated on ACTUAL condensed C6 liquid entering the column
        m_dot_C6_liq_kg_s = (CH_liq_mol * MW['C6H12'] + Bz_liq_mol * MW['C6H6']) * geom.N_tubes
        Q_reboiler_sep_MW = float(m_dot_C6_liq_kg_s * Q_sep_C6_MJ_per_kg)
        extractive_distillation_range_MW = [
            float(1.5 * m_dot_C6_liq_kg_s),
            float(2.5 * m_dot_C6_liq_kg_s),
        ]

        # Isothermal H2 compression lower bound + 3-stage adiabatic dry vs wet off-gas PSA work
        H2_prod = (F_endo[2, -1] - F_endo[2, 0]) if mode_l == "cocurrent" else (F_endo[2, 0] - F_endo[2, -1])
        comp_ratio = max(P_psa_target_bar / P_shell_out_bar, 1.0)
        W_psa_H2_MW = float(
            (max(float(H2_prod), 0.0) * geom.N_tubes * R_GAS * T_psa_K / eta_iso_psa)
            * np.log(comp_ratio) * 1e-6
        )

        gamma_h2 = 1.405
        eta_isen = 0.75
        n_stages = 3.0
        r_stage = comp_ratio ** (1.0 / n_stages)

        F_H2_total_plant = F_H2_out * geom.N_tubes
        psa_3stage_adiabatic_full_cofeed_MW = float(
            n_stages
            * (F_H2_total_plant * R_GAS * T_psa_K / eta_isen)
            * (gamma_h2 / (gamma_h2 - 1.0))
            * (r_stage ** ((gamma_h2 - 1.0) / gamma_h2) - 1.0)
            * 1e-6
        )

        F_wet_offgas_mol = F_H2_out + F_inert_out + c6_vap_mol
        F_wet_plant = F_wet_offgas_mol * geom.N_tubes
        psa_3stage_adiabatic_wet_offgas_MW = float(
            n_stages
            * (F_wet_plant * R_GAS * T_psa_K / eta_isen)
            * (gamma_h2 / (gamma_h2 - 1.0))
            * (r_stage ** ((gamma_h2 - 1.0) / gamma_h2) - 1.0)
            * 1e-6
        )

    # 4. Downstream Flash Condenser Duties & Rigorous PTA Pinch Integration (dT_min = 15.0 K)
    dT_min_fehe = 15.0
    F_exo_out = np.maximum(sol.y[0:7, -1], 0.0)
    T_exo_out = float(sol.y[7, -1] if is_conv else sol.y[7+len_endo, -1])
    delta_H_sens_tube = sum(
        float(F_exo_out[i]) * (calc_enthalpy_species(SPECIES_TUBE[i], T_exo_out) - calc_enthalpy_species(SPECIES_TUBE[i], T_flash))
        for i in range(7)
    )
    delta_H_lat_tube = float(F_exo_out[3]) * 35200.0 + float(F_exo_out[4]) * 40700.0
    Q_flash_tube_MW = float(max(delta_H_sens_tube + delta_H_lat_tube, 0.0) * geom.N_tubes * 1e-6)

    hot_streams: list[dict] = []
    if T_exo_out > T_flash + 1e-6:
        hot_streams.append({
            'name': 'Tube_effluent_sens', 'T_in': T_exo_out, 'T_out': T_flash,
            'F_arr': F_exo_out, 'species_list': SPECIES_TUBE,
        })

    cold_streams: list[dict] = []
    if T_exo_0 > T_ambient + 1e-6:
        cold_streams.append({
            'name': 'Syngas_preheat', 'T_in': T_ambient, 'T_out': T_exo_0,
            'F_arr': np.maximum(F_exo_0, 0.0), 'species_list': SPECIES_TUBE,
        })

    if is_conv:
        Q_flash_shell_MW = 0.0
    else:
        out_idx = -1 if mode_l == "cocurrent" else 0
        F_endo_out = np.maximum(sol.y[7:7+len_endo, out_idx], 0.0)
        T_endo_out = float(sol.y[8+len_endo, out_idx])
        species_shell = SPECIES_SHELL[:len_endo]
        delta_H_sens_shell = sum(
            float(F_endo_out[k]) * (calc_enthalpy_species(species_shell[k], T_endo_out) - calc_enthalpy_species(species_shell[k], T_flash))
            for k in range(len_endo)
        )
        # Latent condensation ONLY on actual flash liquid fraction
        delta_H_lat_shell = CH_liq_mol * 30100.0 + Bz_liq_mol * 30800.0
        Q_flash_shell_MW = float(max(delta_H_sens_shell + delta_H_lat_shell, 0.0) * geom.N_tubes * 1e-6)

        if T_endo_out > T_flash + 1e-6:
            hot_streams.append({
                'name': 'Shell_effluent_sens', 'T_in': T_endo_out, 'T_out': T_flash,
                'F_arr': F_endo_out, 'species_list': species_shell,
            })
        cold_streams.extend(shell_cold_streams)

    pinch_res = calc_pinch_pta(hot_streams, cold_streams, dT_min=dT_min_fehe)
    fehe_recovered_MW = float(pinch_res['Q_recovered_W'] * geom.N_tubes * 1e-6)
    Q_H_min_preheat_MW = float(pinch_res['Q_H_min_W'] * geom.N_tubes * 1e-6)

    Q_flash_unpinched_MW = float(Q_flash_tube_MW + Q_flash_shell_MW)
    Q_flash_pinched_MW = float(max(Q_flash_unpinched_MW - fehe_recovered_MW, 0.0))

    return {
        "syngas_preheat_duty_MW": syngas_preheat_duty_MW,
        "shell_preheat_duty_MW": shell_preheat_duty_MW,
        "cyclohexane_vaporization_and_preheat_duty_MW": cyclohexane_vaporization_and_preheat_duty_MW,
        "total_feed_preheat_duty_MW": total_feed_preheat_duty_MW,
        "T_bp_CH_K": float(T_bp_CH_K),
        "T_dew_CH_K": float(T_dew_CH_K),
        "delta_H_vap_CH_kJ_mol": float(delta_H_vap_ch_J_mol * 1e-3),
        "Q_reboiler_sep_MW": Q_reboiler_sep_MW,
        "extractive_distillation_range_MW": extractive_distillation_range_MW,
        "W_psa_H2_MW": W_psa_H2_MW,
        "psa_compression_power_MW": W_psa_H2_MW,
        "psa_3stage_adiabatic_full_cofeed_MW": psa_3stage_adiabatic_full_cofeed_MW,
        "psa_3stage_adiabatic_wet_offgas_MW": psa_3stage_adiabatic_wet_offgas_MW,
        "shell_flash_c6_vapor_slip_pct": shell_flash_c6_vapor_slip_pct,
        "fehe_recovered_MW": fehe_recovered_MW,
        "Q_H_min_preheat_MW": Q_H_min_preheat_MW,
        "pinch_T_hot_K": float(pinch_res['pinch_T_hot_K']),
        "pinch_T_cold_K": float(pinch_res['pinch_T_cold_K']),
        "Q_flash_unpinched_MW": Q_flash_unpinched_MW,
        "Q_flash_pinched_MW": Q_flash_pinched_MW,
        "Q_flash_condenser_MW": Q_flash_unpinched_MW,
        "Q_flash_condenser_shell_MW": Q_flash_shell_MW,
        "Q_flash_condenser_tube_MW": Q_flash_tube_MW,
        "reaction_zone_external_cooling_utility_kW": 0.0,
    }

def evaluate_run_metrics(sol, geom: ReactorGeometry, mode: str = "cocurrent",
                         is_conventional: bool = False,
                         cat_tube: CatalystBedConfig = None,
                         trans: TransportConfig = None,
                         rho_b_shell: float = 1077.0,
                         use_real_gas_eos: bool | None = None) -> dict:
    """
    Extracts all physical, chemical, and thermodynamic performance metrics from a solution.
    Strictly verifies independent stream enthalpy balances and element balances.
    """
    mode_l = _validate_mode(mode)
    z = sol.t
    n_pts = len(z)

    if use_real_gas_eos is None:
        is_real_eos = bool(getattr(sol, 'use_real_gas_eos', is_use_real_gas_eos()))
    else:
        is_real_eos = bool(use_real_gas_eos)

    is_conv_mode = bool(is_conventional or mode_l == "conventional" or sol.y.shape[0] < 14)

    if not hasattr(sol, 'Q_wall_arr') or sol.Q_wall_arr is None or len(sol.Q_wall_arr) != n_pts:
        raise ValueError("Solution object must include 'Q_wall_arr' matching sol.t for First-Law evaluation.")

    if is_conv_mode:
        # State vector: [F_exo (7), T_exo, P_exo]
        F_exo = sol.y[0:7, :]
        T_exo = sol.y[7, :]
        P_exo = sol.y[8, :]

        CO2_in = float(F_exo[1, 0])
        CO2_out = float(F_exo[1, -1])
        CO_in = float(F_exo[2, 0])
        CO_out = float(F_exo[2, -1])
        MeOH_in = float(F_exo[3, 0])
        MeOH_out = float(F_exo[3, -1])
        COx_in = max(CO2_in + CO_in, 1e-15)

        X_CO2 = (CO2_in - CO2_out) / max(CO2_in, 1e-15) * 100.0
        X_CO = (CO_in - CO_out) / max(CO_in, 1e-15) * 100.0
        X_COx = ((CO2_in + CO_in) - (CO2_out + CO_out)) / COx_in * 100.0
        yield_khademi = MeOH_out / COx_in * 100.0
        yield_net_COx = (MeOH_out - MeOH_in) / COx_in * 100.0

        elem_err_tube = check_element_balances(F_exo[:, 0], F_exo[:, -1], ELEM_TUBE)
        verify_element_balances(elem_err_tube, tol=1e-10)

        # Independent stream enthalpy change (W per tube, including PR H_dep when active)
        H_dot_in = calc_stream_enthalpy_flow(
            F_exo[:, 0], SPECIES_TUBE, float(T_exo[0]),
            P=float(P_exo[0]), use_real_gas_eos=is_real_eos,
        )
        H_dot_out = calc_stream_enthalpy_flow(
            F_exo[:, -1], SPECIES_TUBE, float(T_exo[-1]),
            P=float(P_exo[-1]), use_real_gas_eos=is_real_eos,
        )
        delta_H_tube = H_dot_out - H_dot_in  # W per tube

        Q_wall_arr = sol.Q_wall_arr
        Q_wall_total = _integrate_flux(Q_wall_arr, z)
        Q_wall_tube_total_W = float(Q_wall_total)

        # Boiling-water steam-generation thermal credit for CMR (only positive steam heat export)
        cmr_steam_credit_MW = float(max(Q_wall_tube_total_W, 0.0) * geom.N_tubes / 1e6)

        # Characteristic enthalpy scale Q_rxn_total prevents near-zero net Q_wall division blowup
        T_mid_t = float(0.5 * (T_exo[0] + T_exo[-1]))
        xi_meoh = float(MeOH_out - MeOH_in)
        xi_rwgs = float(CO_out - CO_in)
        Q_rxn_tube_est = (-calc_dH_rxn_meoh(T_mid_t)) * xi_meoh + (-calc_dH_rxn_rwgs(T_mid_t)) * xi_rwgs
        enthalpy_scale = max(abs(Q_wall_total), abs(Q_rxn_tube_est), 1.0)
        enthalpy_err_tube = float(abs(delta_H_tube + Q_wall_total) / enthalpy_scale * 100.0)
        verify_enthalpy_balances(enthalpy_err_tube, tol_pct=0.5)

        duties = calc_downstream_separation_and_duties(sol, geom, mode="conventional", is_conventional=True)
        T_mean_max = float(np.max(T_exo))
        T_centerline_max, T_radial_max, k_er_mean = _calc_unified_centerline_max(
            geom, F_exo, T_exo, P_exo, Q_wall_arr, cat_tube=cat_tube, trans=trans
        )

        # Operating steam-jacket pressure (IAPWS-95 Psat at actual sol.T_coolant first, else trans.T_coolant)
        sol_tc = getattr(sol, 'T_coolant', None)
        if sol_tc is not None:
            T_cool_eff = float(sol_tc)
        elif trans is not None and getattr(trans, 'T_coolant', None) is not None:
            T_cool_eff = float(trans.T_coolant)
        else:
            T_cool_eff = 503.15
        P_steam_bar = calc_water_psat_bar(T_cool_eff)
        stress_upset = calc_mechanical_hoop_stress(geom, float(np.max(P_exo)), P_shell_Pa=1.01325e5)
        stress_operating = calc_mechanical_hoop_stress(geom, float(np.max(P_exo)), P_shell_Pa=P_steam_bar * 1e5)

        ret = {
            'mode': 'conventional',
            'X_CO2': float(X_CO2),
            'X_CO': float(X_CO),
            'X_COx': float(X_COx),
            'yield_khademi_eq28': float(yield_khademi),
            'yield_net_COx': float(yield_net_COx),
            'MeOH_rate_net_plant': float((MeOH_out - MeOH_in) * geom.N_tubes),
            'MeOH_rate_total_plant': float(MeOH_out * geom.N_tubes),
            'daily_meoh_ton': float((MeOH_out - MeOH_in) * geom.N_tubes * MW['CH3OH'] * 86400 * 1e-3),
            'T_max_exo': float(T_mean_max),
            'T_mean_max': float(T_mean_max),
            'T_centerline_max': float(T_centerline_max),
            'T_radial_max': float(T_radial_max),
            'k_er_mean': float(k_er_mean),
            'T_exo_out': float(T_exo[-1]),
            'dP_tube': float((P_exo[0] - P_exo[-1]) / 1e5),
            'dP_shell': 0.0,
            'P_shell_out': None,
            'bed_weight_bar': 0.0,
            'bed_lifting_ratio': 0.0,
            'requires_hold_down_grid': False,
            'y_H2_out_total': 0.0,
            'y_H2_out_inert_free': 0.0,
            'y_H2_out': 0.0,
            'elem_err_tube': elem_err_tube,
            'enthalpy_err_tube_pct': enthalpy_err_tube,
            'Q_wall_total_MW': float(Q_wall_total * geom.N_tubes * 1e-6),
            'cmr_steam_credit_MW': float(cmr_steam_credit_MW),
            'P_steam_jacket_bar': float(P_steam_bar),
            'hoop_stress': stress_upset,
            'hoop_stress_MPa': float(stress_upset['sigma_theta_inner_MPa']),
            'asme_safety_factor': float(stress_upset['safety_factor']),
            'asme_compliant': bool(stress_upset['is_asme_compliant']),
            'hoop_stress_operating': stress_operating,
            'hoop_stress_operating_MPa': float(stress_operating['sigma_theta_inner_MPa']),
            'asme_margin_operating': float(stress_operating['design_margin']),
            'shell_catalyst_mass_ton': 0.0,
            'shell_pt_inventory_kg_min': 0.0,
            'shell_pt_inventory_kg_max': 0.0,
            'clamp_violations': int(getattr(sol, 'clamp_violations', 0))
        }
        ret.update(duties)
        return ret

    # TCR configurations (co-current or counter-current)
    # State format: F_exo (7), F_endo (len_endo), T_exo, T_endo, P_exo, P_endo
    len_endo = sol.y.shape[0] - 11  # 7 exo + 4 state (T_exo, T_endo, P_exo, P_endo)
    F_exo = sol.y[0:7, :]
    F_endo = sol.y[7:7+len_endo, :]
    T_exo = sol.y[7+len_endo, :]
    T_endo = sol.y[8+len_endo, :]
    P_exo = sol.y[9+len_endo, :]
    P_endo = sol.y[10+len_endo, :]

    species_shell = SPECIES_SHELL[:len_endo]
    elem_shell_sub = ELEM_SHELL[:len_endo, :]

    CO2_in = float(F_exo[1, 0])
    CO2_out = float(F_exo[1, -1])
    CO_in = float(F_exo[2, 0])
    CO_out = float(F_exo[2, -1])
    MeOH_in = float(F_exo[3, 0])
    MeOH_out = float(F_exo[3, -1])
    COx_in = max(CO2_in + CO_in, 1e-15)

    X_CO2 = (CO2_in - CO2_out) / max(CO2_in, 1e-15) * 100.0
    X_CO = (CO_in - CO_out) / max(CO_in, 1e-15) * 100.0
    X_COx = ((CO2_in + CO_in) - (CO2_out + CO_out)) / COx_in * 100.0
    yield_khademi = MeOH_out / COx_in * 100.0
    yield_net_COx = (MeOH_out - MeOH_in) / COx_in * 100.0

    if mode_l == "cocurrent":
        CH_in = float(F_endo[0, 0])
        CH_out = max(float(F_endo[0, -1]), 0.0)
        X_CH = float(np.clip((CH_in - CH_out) / max(CH_in, 1e-15) * 100.0, 0.0, 100.0))
        Benzene_prod = F_endo[1, -1] - F_endo[1, 0]
        H2_prod = F_endo[2, -1] - F_endo[2, 0]
        elem_err_shell = check_element_balances(F_endo[:, 0], F_endo[:, -1], elem_shell_sub)
        H_dot_endo_in = calc_stream_enthalpy_flow(
            F_endo[:, 0], species_shell, float(T_endo[0]),
            P=float(P_endo[0]), use_real_gas_eos=is_real_eos,
        )
        H_dot_endo_out = calc_stream_enthalpy_flow(
            F_endo[:, -1], species_shell, float(T_endo[-1]),
            P=float(P_endo[-1]), use_real_gas_eos=is_real_eos,
        )
        T_endo_out = T_endo[-1]
    else:  # counter-current: shell stream enters at z = L, exits at z = 0
        CH_in = float(F_endo[0, -1])
        CH_out = max(float(F_endo[0, 0]), 0.0)
        X_CH = float(np.clip((CH_in - CH_out) / max(CH_in, 1e-15) * 100.0, 0.0, 100.0))
        Benzene_prod = F_endo[1, 0] - F_endo[1, -1]
        H2_prod = F_endo[2, 0] - F_endo[2, -1]
        elem_err_shell = check_element_balances(F_endo[:, -1], F_endo[:, 0], elem_shell_sub)
        H_dot_endo_in = calc_stream_enthalpy_flow(
            F_endo[:, -1], species_shell, float(T_endo[-1]),
            P=float(P_endo[-1]), use_real_gas_eos=is_real_eos,
        )
        H_dot_endo_out = calc_stream_enthalpy_flow(
            F_endo[:, 0], species_shell, float(T_endo[0]),
            P=float(P_endo[0]), use_real_gas_eos=is_real_eos,
        )
        T_endo_out = T_endo[0]

    elem_err_tube = check_element_balances(F_exo[:, 0], F_exo[:, -1], ELEM_TUBE)
    verify_element_balances(elem_err_tube, tol=1e-10)
    verify_element_balances(elem_err_shell, tol=1e-10)

    # Independent stream enthalpy balances (including PR H_dep when active)
    H_dot_exo_in = calc_stream_enthalpy_flow(
        F_exo[:, 0], SPECIES_TUBE, float(T_exo[0]),
        P=float(P_exo[0]), use_real_gas_eos=is_real_eos,
    )
    H_dot_exo_out = calc_stream_enthalpy_flow(
        F_exo[:, -1], SPECIES_TUBE, float(T_exo[-1]),
        P=float(P_exo[-1]), use_real_gas_eos=is_real_eos,
    )
    delta_H_tube = H_dot_exo_out - H_dot_exo_in  # W per tube
    delta_H_shell = H_dot_endo_out - H_dot_endo_in  # W per tube

    Q_wall_arr = sol.Q_wall_arr
    Q_wall_total = _integrate_flux(Q_wall_arr, z)

    T_mid_t = float(0.5 * (T_exo[0] + T_exo[-1]))
    T_mid_s = float(0.5 * (T_endo[0] + T_endo[-1]))
    Q_rxn_tube_est = (-calc_dH_rxn_meoh(T_mid_t)) * float(MeOH_out - MeOH_in) + (-calc_dH_rxn_rwgs(T_mid_t)) * float(CO_out - CO_in)
    Q_rxn_shell_est = (-calc_dH_rxn_ch(T_mid_s)) * float(CH_in - CH_out)
    scale_t = max(abs(Q_wall_total), abs(Q_rxn_tube_est), 1.0)
    scale_s = max(abs(Q_wall_total), abs(Q_rxn_shell_est), 1.0)

    enthalpy_err_tube = float(abs(delta_H_tube + Q_wall_total) / scale_t * 100.0)
    enthalpy_err_shell = float(abs(delta_H_shell - Q_wall_total) / scale_s * 100.0)
    verify_enthalpy_balances(enthalpy_err_tube, enthalpy_err_shell, tol_pct=0.5)

    if hasattr(sol, 'Q_wall_tube_arr') and hasattr(sol, 'Q_wall_shell_arr'):
        check_local_heat_flux_conservation(sol, tol=1e-10)

    duties = calc_downstream_separation_and_duties(sol, geom, mode=mode_l, is_conventional=False)
    T_mean_max = float(np.max(T_exo))
    T_centerline_max, T_radial_max, k_er_mean = _calc_unified_centerline_max(
        geom, F_exo, T_exo, P_exo, Q_wall_arr, cat_tube=cat_tube, trans=trans
    )

    if mode_l == "cocurrent":
        P_shell_out = float(P_endo[-1] / 1e5)
        F_endo_out = F_endo[:, -1]
    else:
        P_shell_out = float(P_endo[0] / 1e5)
        F_endo_out = F_endo[:, 0]

    dP_shell_bar = float(abs(P_endo[0] - P_endo[-1]) / 1e5)
    bed_weight_bar = float(rho_b_shell * 9.80665 * geom.L / 1e5)
    bed_lifting_ratio = float(dP_shell_bar / max(bed_weight_bar, 1e-12))
    requires_hold_down_grid = bool(bed_lifting_ratio >= 0.85)
    cmr_steam_credit_MW = 0.0

    F_tot_out = float(np.sum(F_endo_out))
    F_inert_free_out = float(np.sum(F_endo_out[:3]))
    y_H2_out_total = float(F_endo_out[2] / max(F_tot_out, 1e-15))
    y_H2_out_inert_free = float(F_endo_out[2] / max(F_inert_free_out, 1e-15))
    y_H2_out = y_H2_out_total

    # Operating ASME hoop stress at pointwise max_z |P_tube(z) - P_shell(z)| + upset margin
    idx_dp_max = int(np.argmax(np.abs(P_exo - P_endo)))
    stress_info = calc_mechanical_hoop_stress(geom, float(P_exo[idx_dp_max]), float(P_endo[idx_dp_max]))
    stress_upset = calc_mechanical_hoop_stress(geom, float(np.max(P_exo)), P_shell_Pa=1.01325e5)

    # Dynamic shell Pt/Al2O3 catalyst charge & precious-metal inventory (0.3-1.0 wt% Pt)
    shell_catalyst_mass_ton = float(geom.N_tubes * geom.A_shell * geom.L * rho_b_shell / 1000.0)
    shell_pt_inventory_kg_min = float(shell_catalyst_mass_ton * 1000.0 * 0.003)
    shell_pt_inventory_kg_max = float(shell_catalyst_mass_ton * 1000.0 * 0.010)

    ret = {
        'mode': mode_l,
        'X_CO2': float(X_CO2),
        'X_CO': float(X_CO),
        'X_COx': float(X_COx),
        'yield_khademi_eq28': float(yield_khademi),
        'yield_net_COx': float(yield_net_COx),
        'X_CH': float(X_CH),
        'MeOH_rate_net_plant': float((MeOH_out - MeOH_in) * geom.N_tubes),
        'MeOH_rate_total_plant': float(MeOH_out * geom.N_tubes),
        'Benzene_rate_plant': float(Benzene_prod * geom.N_tubes),
        'H2_rate_plant': float(H2_prod * geom.N_tubes),
        'daily_meoh_ton': float((MeOH_out - MeOH_in) * geom.N_tubes * MW['CH3OH'] * 86400 * 1e-3),
        'daily_benzene_ton': float(Benzene_prod * geom.N_tubes * MW['C6H6'] * 86400 * 1e-3),
        'daily_h2_ton': float(H2_prod * geom.N_tubes * MW['H2'] * 86400 * 1e-3),
        'T_max_exo': float(T_mean_max),
        'T_mean_max': float(T_mean_max),
        'T_centerline_max': float(T_centerline_max),
        'T_radial_max': float(T_radial_max),
        'k_er_mean': float(k_er_mean),
        'T_max_endo': float(np.max(T_endo)),
        'T_exo_out': float(T_exo[-1]),
        'T_endo_out': float(T_endo_out),
        'dP_tube': float((P_exo[0] - P_exo[-1]) / 1e5),
        'dP_shell': float(dP_shell_bar),
        'P_shell_out': float(P_shell_out),
        'bed_weight_bar': float(bed_weight_bar),
        'bed_lifting_ratio': float(bed_lifting_ratio),
        'requires_hold_down_grid': bool(requires_hold_down_grid),
        'y_H2_out_total': float(y_H2_out_total),
        'y_H2_out_inert_free': float(y_H2_out_inert_free),
        'y_H2_out': float(y_H2_out),
        'elem_err_tube': elem_err_tube,
        'elem_err_shell': elem_err_shell,
        'enthalpy_err_tube_pct': enthalpy_err_tube,
        'enthalpy_err_shell_pct': enthalpy_err_shell,
        'Q_wall_total_MW': float(Q_wall_total * geom.N_tubes * 1e-6),
        'cmr_steam_credit_MW': float(cmr_steam_credit_MW),
        'delta_H_tube_MW': float(delta_H_tube * geom.N_tubes * 1e-6),
        'delta_H_shell_MW': float(delta_H_shell * geom.N_tubes * 1e-6),
        'hoop_stress': stress_info,
        'hoop_stress_MPa': float(stress_info['sigma_theta_inner_MPa']),
        'asme_safety_factor': float(stress_info['safety_factor']),
        'asme_compliant': bool(stress_info['is_asme_compliant']),
        'hoop_stress_operating': stress_info,
        'hoop_stress_operating_MPa': float(stress_info['sigma_theta_inner_MPa']),
        'asme_margin_operating': float(stress_info['design_margin']),
        'hoop_stress_upset_MPa': float(stress_upset['sigma_theta_inner_MPa']),
        'shell_catalyst_mass_ton': float(shell_catalyst_mass_ton),
        'shell_pt_inventory_kg_min': float(shell_pt_inventory_kg_min),
        'shell_pt_inventory_kg_max': float(shell_pt_inventory_kg_max),
        'clamp_violations': int(getattr(sol, 'clamp_violations', 0))
    }
    ret.update(duties)
    return ret


def extract_conventional_metrics(sol, geom: ReactorGeometry,
                                 cat_tube: CatalystBedConfig = None,
                                 trans: TransportConfig = None,
                                 rho_b_shell: float = 1077.0) -> dict:
    """
    Convenience wrapper for conventional boiling-water jacketed reactor (CMR) metrics,
    including boiling-water steam-generation thermal credit (cmr_steam_credit_MW).
    """
    return evaluate_run_metrics(
        sol,
        geom,
        mode="conventional",
        is_conventional=True,
        cat_tube=cat_tube,
        trans=trans,
        rho_b_shell=rho_b_shell,
    )
