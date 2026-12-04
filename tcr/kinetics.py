"""
Rigorous chemical kinetics module for:
1. Production Mode:
   - Methanol Synthesis & RWGS: Vanden Bussche & Froment (1996) LHHW kinetics over CuO/ZnO/Al2O3.
   - Cyclohexane Dehydrogenation: Peer-reviewed Itoh (1987, AIChE J. 33, 1576-1578) /
     Khademi et al. (2009, Eq. 8 & Table 4) rate law in algebraically rationalized, singularity-free form
     with exact Kirchhoff K_p(T) equilibrium from tcr.thermo.
2. Benchmark Mode:
   - Methanol Synthesis: Graaf et al. (1988) dual-site model (Khademi et al., 2009, Tables 1-3).
   - Cyclohexane Dehydrogenation: Itoh (1987) / Khademi Table 4 model with support for both
     literal printed Table 4 mode (typo Kp = 4.89e35 * exp(-3190/T) Pa^3) and Kirchhoff-corrected mode.
3. Catalyst Pellet Diffusion & Effectiveness Factors:
   - Analytical spherical pellet effectiveness factor: eta(Phi) = (3 / Phi) * (coth(Phi) - 1 / Phi).
   - Dynamic axial Thiele modulus Phi(z) and eta(z) calculators for tube and shell pellets.
   - Full support for constant eta sensitivity runs and dynamic Thiele modulus evaluation.

Strict Microscopic Reversibility:
All reversible rate equations formulate the driving force as (1 - eta_eq), where eta_eq = Q / K is the
approach to equilibrium. At exact chemical equilibrium partial pressures (eta_eq == 1.0), rates evaluate
to strictly 0.0 (<= 1e-15 mol/(kg_cat·s)).
"""

import numpy as np
from .thermo import (
    R_GAS, calc_kp_dehydrogenation, calc_keq_meoh, calc_keq_rwgs,
    calc_keq1, calc_keq2, calc_kp_ch, Keq1, Keq2, Kp_CH,
    is_use_real_gas_eos, calc_fugacity_coefficients_pr, SPECIES_TUBE, SPECIES_SHELL
)

# Reversibility tolerance for approach to equilibrium
_REV_TOL = 1e-14
_RATE_ZERO_TOL = 1e-15

# Global override for benchmark sub-mode ("khademi_literal" vs "khademi_thermo")
_ITOH_BENCHMARK_MODE_OVERRIDE: str | None = None


def _resolve_pressure_pa_bar(P_val: float) -> tuple[float, float]:
    """Convert scalar pressure (Pa, or legacy bar < 1000.0) consistently to (P_Pa, P_bar)."""
    p_raw = float(P_val)
    P_Pa = max(p_raw * 1e5 if p_raw < 1000.0 else p_raw, 1e4)
    return P_Pa, P_Pa / 1e5


def _normalize_mole_fractions(y: np.ndarray) -> np.ndarray:
    """Clip negative mole fractions to 0.0 and renormalize without inflating exact zeros."""
    y_clip = np.maximum(np.asarray(y, dtype=float), 0.0)
    y_sum = float(np.sum(y_clip))
    if y_sum > 1e-15:
        return y_clip / y_sum
    return y_clip


def _resolve_use_real_gas(use_real_gas_eos: bool | None) -> bool:
    """Use explicit EOS flag when given, falling back to module global only when None."""
    if use_real_gas_eos is None:
        return bool(is_use_real_gas_eos())
    return bool(use_real_gas_eos)


def set_itoh_benchmark_mode(mode: str | None) -> None:
    """Sets a global override for Itoh benchmark mode ('khademi_literal' or 'khademi_thermo')."""
    global _ITOH_BENCHMARK_MODE_OVERRIDE
    _ITOH_BENCHMARK_MODE_OVERRIDE = mode


def get_itoh_benchmark_mode() -> str | None:
    """Returns the current global override for Itoh benchmark mode."""
    return _ITOH_BENCHMARK_MODE_OVERRIDE


# ---------------------------------------------------------------------------
# Thiele Modulus & Effectiveness Factor Calculator (Swarm Critic-06)
# ---------------------------------------------------------------------------

def calc_effectiveness_factor_spherical(Phi: float | np.ndarray) -> float | np.ndarray:
    """
    Evaluates the analytical internal effectiveness factor for a spherical catalyst pellet:
        eta = (3 / Phi) * (coth(Phi) - 1 / Phi)

    Implementation features:
    - Small Phi limit (Phi < 1e-3): series expansion eta = 1 - Phi^2 / 15 + 2 * Phi^4 / 315
      to prevent numerical division-by-zero and catastrophic cancellation.
    - Large Phi limit (Phi > 35): asymptotic approximation eta = (3 / Phi) * (1 - 1 / Phi)
      to avoid overflow in hyperbolic functions.
    - Intermediate range: exact hyperbolic formulation via 1.0 / tanh(Phi).
    - Strictly clipped to [0.0, 1.0].
    """
    phi_arr = np.asarray(Phi, dtype=float)
    scalar_input = phi_arr.ndim == 0
    phi_flat = np.atleast_1d(np.maximum(phi_arr, 0.0))
    eta = np.zeros_like(phi_flat)

    # 1. Small Phi limit
    mask_small = phi_flat < 1e-3
    if np.any(mask_small):
        p = phi_flat[mask_small]
        eta[mask_small] = 1.0 - (p ** 2) / 15.0 + 2.0 * (p ** 4) / 315.0

    # 2. Large Phi limit
    mask_large = phi_flat > 35.0
    if np.any(mask_large):
        p = phi_flat[mask_large]
        eta[mask_large] = (3.0 / p) * (1.0 - 1.0 / p)

    # 3. Intermediate range
    mask_mid = ~mask_small & ~mask_large
    if np.any(mask_mid):
        p = phi_flat[mask_mid]
        coth_p = 1.0 / np.tanh(p)
        eta[mask_mid] = (3.0 / p) * (coth_p - 1.0 / p)

    eta = np.clip(eta, 0.0, 1.0)
    return float(eta[0]) if scalar_input else eta


# Standard Aliases
calc_thiele_eta = calc_effectiveness_factor_spherical
calc_eta_spherical = calc_effectiveness_factor_spherical


def calc_thiele_modulus_general(r_vol: float, C_reactant: float, Rp: float,
                                Deff: float = 5.5e-7) -> float:
    """
    Evaluates the generalized Thiele modulus for an intrinsic volumetric reaction rate:
        Phi = Rp * sqrt( max(r_vol, 0) / (Deff * max(C_reactant, 1e-15)) )
    """
    r_safe = max(float(r_vol), 0.0)
    c_safe = max(float(C_reactant), 1e-15)
    k_pseudo1 = r_safe / c_safe
    return float(Rp * np.sqrt(k_pseudo1 / max(Deff, 1e-12)))


def calc_thiele_tube(T_exo: float, P_exo: float, y_exo: np.ndarray,
                     dp: float = 0.00547, rho_b: float = 1140.0, eps: float = 0.39,
                     Deff: float = 5.5e-7,
                     kinetics_mode: str = "vbf",
                     full_fugacity_vbf: bool = False,
                     use_real_gas_eos: bool | None = None) -> tuple[float, float]:
    """
    Calculates dynamic Thiele modulus Phi and effectiveness factor eta for tube catalyst (CuO/ZnO/Al2O3):
    - Rp = dp / 2
    - rho_p = rho_b / (1 - eps)
    - Deff = 5.5e-7 m^2/s represents pore diffusion in commercial 5.47 mm pellets (Froment et al., 2011)
    - Supports both production VBF ('vbf'/'production_vbf') and benchmark Graaf ('benchmark_graaf'/'graaf')
    - Uses abs(r_obs) so reverse-rate conditions yield physically valid non-zero Thiele moduli.
    - Returns (Phi, eta).
    """
    T = max(float(T_exo), 200.0)
    P_Pa, _ = _resolve_pressure_pa_bar(P_exo)
    y_norm = _normalize_mole_fractions(y_exo)

    Rp = max(dp, 1e-5) / 2.0
    rho_p = rho_b / max(1.0 - eps, 0.1)

    km = str(kinetics_mode).lower()
    if km in ("benchmark_graaf", "graaf"):
        r1, _, r3 = kinetics_graaf_benchmark(
            T, P_Pa, y_norm, eta_exo=1.0, use_real_gas_eos=use_real_gas_eos
        )
        r_meoh_int = r1 + r3
    else:
        r_meoh_int, _ = kinetics_vbf_production(
            T, P_Pa, y_norm, eta_exo=1.0,
            full_fugacity_vbf=full_fugacity_vbf,
            use_real_gas_eos=use_real_gas_eos,
        )
    r_vol = abs(r_meoh_int) * rho_p

    # Key limiting reactant: CO2 concentration (or CO2+CO if CO2 depleted in Graaf CO feed)
    C_CO2 = y_norm[1] * P_Pa / (R_GAS * T)
    if C_CO2 <= 1e-12 and len(y_norm) > 2:
        C_CO2 = y_norm[2] * P_Pa / (R_GAS * T)
    C_react = max(C_CO2, 1e-15)
    Phi = calc_thiele_modulus_general(r_vol, C_react, Rp, Deff=Deff)
    eta = calc_effectiveness_factor_spherical(Phi)
    return float(Phi), float(eta)


def calc_thiele_shell(T_endo: float, P_endo: float, y_endo: np.ndarray,
                      dp: float = 0.00355, rho_b: float = 1077.0, eps: float = 0.40,
                      Deff: float = 1.0e-7, rho_cat_endo: float | None = None,
                      bench_mode: str | None = None,
                      use_real_gas_eos: bool | None = None,
                      full_fugacity_shell: bool = False) -> tuple[float, float]:
    """
    Calculates dynamic Thiele modulus Phi and effectiveness factor eta for shell catalyst (Pt/Al2O3):
    - Rp = dp / 2
    - rho_p = rho_b / (1 - eps)
    - Deff = 1.0e-7 m^2/s represents mesoporous gamma-Al2O3 Bosanquet intraparticle diffusivity
      (r_p ~ 5-10 nm) for cyclohexane/benzene in 3.55 mm Pt/Al2O3 pellets at 2.5 bar.
    - Evaluates intrinsic cyclohexane dehydrogenation rate (eta=1.0), dispatching to literal
      equilibrium when bench_mode == 'khademi_literal'.
    - Uses abs(r_obs) so reverse-rate conditions produce valid Thiele moduli.
    - Returns (Phi, eta).
    """
    T = max(float(T_endo), 200.0)
    P_Pa, _ = _resolve_pressure_pa_bar(P_endo)
    y_norm = _normalize_mole_fractions(y_endo)

    Rp = max(dp, 1e-5) / 2.0
    rho_p = rho_b / max(1.0 - eps, 0.1)
    rho_cat = float(rho_b if rho_cat_endo is None else rho_cat_endo)

    eff_bench = _ITOH_BENCHMARK_MODE_OVERRIDE if bench_mode is None else bench_mode
    if eff_bench is not None:
        r_ch_int = kinetics_itoh_benchmark(
            T, P_Pa, y_norm, mode=eff_bench, eta_endo=1.0,
            rho_cat_endo=rho_cat, use_real_gas_eos=use_real_gas_eos,
            full_fugacity_shell=full_fugacity_shell,
        )
    else:
        r_ch_int = kinetics_ch_production(
            T, P_Pa, y_norm, eta_endo=1.0, rho_cat_endo=rho_cat,
            use_real_gas_eos=use_real_gas_eos,
            full_fugacity_shell=full_fugacity_shell,
        )
    r_vol = abs(r_ch_int) * rho_p

    # Key reactant concentration (fallback to benzene if CH depleted in reverse regime)
    C_CH = y_norm[0] * P_Pa / (R_GAS * T)
    if C_CH <= 1e-12 and len(y_norm) > 1:
        C_CH = y_norm[1] * P_Pa / (R_GAS * T)
    C_react = max(C_CH, 1e-15)
    Phi = calc_thiele_modulus_general(r_vol, C_react, Rp, Deff=Deff)
    eta = calc_effectiveness_factor_spherical(Phi)
    return float(Phi), float(eta)


# ---------------------------------------------------------------------------
# Production Kinetics
# ---------------------------------------------------------------------------

def kinetics_vbf_production(T_exo: float, P_exo: float, y_exo: np.ndarray,
                            eta_exo: float | str | None = 0.35,
                            full_fugacity_vbf: bool = False,
                            use_real_gas_eos: bool | None = None) -> tuple[float, float]:
    """
    Vanden Bussche & Froment (1996) LHHW rate equations for methanol synthesis from CO2
    and reverse water-gas shift (RWGS).
    Units: r_meoh, r_rwgs in mol/(kg_cat·s).
    y_exo: [H2, CO2, CO, CH3OH, H2O, CH4, N2]

    eta_exo:
    - float: constant effectiveness factor (default 0.35)
    - 'dynamic': evaluates dynamic Thiele effectiveness factor eta(z)
    - callable: evaluates custom eta function

    full_fugacity_vbf:
    - False (default): evaluates VBF kinetic numerator/adsorption terms on partial pressures p_i = y_i * P
      (matching VBF 1996 parameterization), while PR-EOS K_phi enters Keq1/Keq2 when use_real_gas_eos=True.
    - True (when use_real_gas_eos=True): substitutes component fugacities f_i = phi_i * p_i into ALL
      terms (df1, df2, numerator, adsorption denominator) and compares against ideal Keq(T) to avoid
      double-counting K_phi.
    """
    P_Pa, P_bar = _resolve_pressure_pa_bar(P_exo)
    y_norm = _normalize_mole_fractions(y_exo)
    if float(np.sum(y_norm)) <= 1e-15:
        return 0.0, 0.0

    p = y_norm * P_bar
    T = max(float(T_exo), 273.15)
    is_real = _resolve_use_real_gas(use_real_gas_eos)

    use_full_f = bool(full_fugacity_vbf and is_real)
    if use_full_f:
        phi_map = calc_fugacity_coefficients_pr(
            T, P_Pa, y_norm, species_list=SPECIES_TUBE, P_unit='Pa'
        )
        phi_arr = np.array([phi_map[sp] for sp in SPECIES_TUBE], dtype=float)
        f = p * phi_arr
        keq1 = calc_keq1(T, use_real_gas_eos=False)  # f_i already includes phi_i
        keq2 = calc_keq2(T, use_real_gas_eos=False)
    else:
        f = p
        # Passed P and y to enable real-gas Peng-Robinson fugacity corrections K_phi when active
        keq1 = calc_keq1(T, P=P_Pa, y=y_norm, use_real_gas_eos=is_real, species_list=SPECIES_TUBE)
        keq2 = calc_keq2(T, P=P_Pa, y=y_norm, use_real_gas_eos=is_real, species_list=SPECIES_TUBE)

    fH2_raw, fCO2_raw, fCO_raw, fMeOH_raw, fH2O_raw = (
        float(f[0]), float(f[1]), float(f[2]), float(f[3]), float(f[4])
    )
    if fH2_raw <= 1e-15:
        # Without H2, H2-mediated VBF synthesis & RWGS cannot proceed via 1/p_H2 denominator safely
        return 0.0, 0.0

    # Rate constants (mol/(kg_cat·s·bar^n))
    k1 = 1.07 * np.exp(36696.0 / (R_GAS * T))
    k2 = 1.22e10 * np.exp(-94765.0 / (R_GAS * T))

    # Adsorption coefficients (VBF 1996, positive exponent for exothermic H2 adsorption)
    sqrt_KH2 = 0.499 * np.exp(17197.0 / (R_GAS * T))
    KH2O = 6.62e-11 * np.exp(124119.0 / (R_GAS * T))
    K_ratio = 3453.38

    # Reversible driving forces preserving exact zeros and microscopic reversibility:
    denom1_eq = max(keq1, 1e-30) * fCO2_raw * (fH2_raw ** 3)
    if denom1_eq > 1e-30:
        eta1 = (fMeOH_raw * fH2O_raw) / denom1_eq
        df1 = 0.0 if abs(1.0 - eta1) <= _REV_TOL else fCO2_raw * fH2_raw * (1.0 - eta1)
    else:
        df1 = -(fMeOH_raw * fH2O_raw) / (max(keq1, 1e-30) * (fH2_raw ** 2))

    denom2_eq = max(keq2, 1e-30) * fCO2_raw * fH2_raw
    if denom2_eq > 1e-30:
        eta2 = (fCO_raw * fH2O_raw) / denom2_eq
        df2 = 0.0 if abs(1.0 - eta2) <= _REV_TOL else fCO2_raw * (1.0 - eta2)
    else:
        df2 = -(fCO_raw * fH2O_raw) / (max(keq2, 1e-30) * fH2_raw)

    # Langmuir-Hinshelwood denominator
    denom = 1.0 + K_ratio * (fH2O_raw / fH2_raw) + sqrt_KH2 * np.sqrt(fH2_raw) + KH2O * fH2O_raw

    # Effectiveness factor evaluation
    if eta_exo is None:
        eff_eta = 0.35
    elif isinstance(eta_exo, str) and eta_exo.lower() == "dynamic":
        _, eff_eta = calc_thiele_tube(
            T, P_Pa, y_norm, kinetics_mode="production_vbf",
            full_fugacity_vbf=full_fugacity_vbf, use_real_gas_eos=is_real
        )
    elif callable(eta_exo):
        eff_eta = float(eta_exo(T, P_Pa, y_norm))
    else:
        eff_eta = float(eta_exo)

    r_meoh = eff_eta * k1 * df1 / (denom ** 3)
    r_rwgs = eff_eta * k2 * df2 / denom

    if abs(r_meoh) <= _RATE_ZERO_TOL:
        r_meoh = 0.0
    if abs(r_rwgs) <= _RATE_ZERO_TOL:
        r_rwgs = 0.0

    return float(r_meoh), float(r_rwgs)


def _eval_itoh_ch_rate(
    T_endo: float,
    P_endo: float,
    y_endo: np.ndarray,
    Kp_Pa3_override: float | None,
    eta_endo: float | str | None,
    rho_cat_endo: float,
    use_real_gas_eos: bool | None,
    full_fugacity_shell: bool,
    bench_mode: str | None = None,
) -> float:
    """Shared microscopic-reversibility Itoh (1987) / Khademi Eq. (8) cyclohexane kinetics evaluator."""
    P_Pa, _ = _resolve_pressure_pa_bar(P_endo)
    y_norm = _normalize_mole_fractions(y_endo)
    if float(np.sum(y_norm)) <= 1e-15:
        return 0.0

    T = max(float(T_endo), 200.0)
    is_real = _resolve_use_real_gas(use_real_gas_eos)
    sp_shell = SPECIES_SHELL[:len(y_norm)]

    if Kp_Pa3_override is not None:
        # Literal Khademi Table 4 mode (optional fugacity multiplier on partial pressures if active)
        if full_fugacity_shell and is_real:
            phi_map = calc_fugacity_coefficients_pr(
                T, P_Pa, y_norm, species_list=sp_shell, P_unit='Pa'
            )
            P_CH = float(y_norm[0]) * P_Pa * phi_map['C6H12']
            P_B = float(y_norm[1]) * P_Pa * phi_map['C6H6']
            P_H2 = float(y_norm[2]) * P_Pa * phi_map['H2']
        else:
            P_CH = float(y_norm[0]) * P_Pa
            P_B = float(y_norm[1]) * P_Pa
            P_H2 = float(y_norm[2]) * P_Pa
        Kp_Pa3 = float(Kp_Pa3_override)
    elif full_fugacity_shell and is_real:
        phi_map = calc_fugacity_coefficients_pr(
            T, P_Pa, y_norm, species_list=sp_shell, P_unit='Pa'
        )
        P_CH = float(y_norm[0]) * P_Pa * phi_map['C6H12']
        P_B = float(y_norm[1]) * P_Pa * phi_map['C6H6']
        P_H2 = float(y_norm[2]) * P_Pa * phi_map['H2']
        Kp_bar3 = calc_kp_dehydrogenation(T, use_real_gas_eos=False)
        Kp_Pa3 = Kp_bar3 * 1e15
    else:
        P_CH = float(y_norm[0]) * P_Pa
        P_B = float(y_norm[1]) * P_Pa
        P_H2 = float(y_norm[2]) * P_Pa
        Kp_bar3 = calc_kp_dehydrogenation(
            T, P=P_Pa, y=y_norm, use_real_gas_eos=is_real, species_list=sp_shell
        )
        Kp_Pa3 = Kp_bar3 * 1e15

    # Itoh (1987) / Khademi Table 4 rate & adsorption constants
    k_vol = 0.221 * np.exp(-4270.0 / T)
    k_mass = k_vol / rho_cat_endo if rho_cat_endo > 0.0 else k_vol
    K_B = 2.03e-10 * np.exp(6270.0 / T)

    # Exact singularity-free evaluation preserving microscopic reversibility and zero-H2 boundaries
    if P_CH <= 1e-30 and P_H2 <= 1e-30:
        # Zero cyclohexane and zero H2 -> strictly zero reaction (no spurious benzene hydrogenation)
        return 0.0
    elif P_H2 <= 1e-30:
        # Pure dehydrogenation limit when P_H2 == 0 and P_CH > 0: K_p*P_CH / (K_B*K_p*P_CH) = 1 / K_B
        raw_ratio = 1.0 / max(K_B, 1e-30)
    elif P_CH <= 1e-30:
        # Pure hydrogenation when P_CH == 0 and P_H2 > 0
        raw_ratio = -P_B
    else:
        eta_eq = (P_B * (P_H2 ** 3)) / max(Kp_Pa3 * P_CH, 1e-30)
        if abs(1.0 - eta_eq) <= _REV_TOL:
            return 0.0
        num = Kp_Pa3 * P_CH - P_B * (P_H2 ** 3)
        denom = max((P_H2 ** 3) + K_B * Kp_Pa3 * P_CH, 1e-30)
        raw_ratio = num / denom

    if eta_endo is None:
        eff_eta = 1.0
    elif isinstance(eta_endo, str) and eta_endo.lower() == "dynamic":
        _, eff_eta = calc_thiele_shell(
            T, P_Pa, y_norm, rho_b=rho_cat_endo, rho_cat_endo=rho_cat_endo,
            bench_mode=bench_mode, use_real_gas_eos=is_real,
            full_fugacity_shell=full_fugacity_shell,
        )
    elif callable(eta_endo):
        eff_eta = float(eta_endo(T, P_Pa, y_norm))
    else:
        eff_eta = float(eta_endo)

    r_ch = eff_eta * k_mass * raw_ratio
    if abs(r_ch) <= _RATE_ZERO_TOL:
        return 0.0
    return float(r_ch)


def kinetics_ch_production(T_endo: float, P_endo: float, y_endo: np.ndarray,
                           eta_endo: float | str | None = 1.0,
                           rho_cat_endo: float = 1077.0,
                           use_real_gas_eos: bool | None = None,
                           full_fugacity_shell: bool = False) -> float:
    """
    Reversible catalytic cyclohexane dehydrogenation over Pt/Al2O3:
        C6H12 <-> C6H6 + 3 H2

    Unified on peer-reviewed Itoh (1987, AIChE J. 33, 1576–1578) /
    Khademi et al. (2009, Eq. 8 & Table 4) rate law in algebraically rationalized,
    singularity-free form with exact Kirchhoff K_p(T) equilibrium from tcr.thermo.
    """
    return _eval_itoh_ch_rate(
        T_endo, P_endo, y_endo, Kp_Pa3_override=None,
        eta_endo=eta_endo, rho_cat_endo=rho_cat_endo,
        use_real_gas_eos=use_real_gas_eos,
        full_fugacity_shell=full_fugacity_shell,
        bench_mode=None,
    )


# ---------------------------------------------------------------------------
# Benchmark Kinetics (Khademi et al., 2009)
# ---------------------------------------------------------------------------

def kinetics_graaf_benchmark(T_exo: float, P_exo: float, y_exo: np.ndarray,
                             eta_exo: float | str | None = 1.0,
                             use_real_gas_eos: bool | None = None) -> tuple[float, float, float]:
    """
    Graaf et al. (1988) kinetics from Khademi et al. (2009), Tables 1-3.
    Reactions:
      1. CO + 2 H2 <-> CH3OH
      2. CO2 + H2  <-> CO + H2O
      3. CO2 + 3 H2 <-> CH3OH + H2O
    Units: rates in mol/(kg_cat·s).
    """
    P_Pa, P_bar = _resolve_pressure_pa_bar(P_exo)
    y_norm = _normalize_mole_fractions(y_exo)
    if float(np.sum(y_norm)) <= 1e-15 or float(y_norm[0]) <= 1e-15:
        # Zero H2 boundary guard: prevents -1e20 denom2 = sqrt(fH2) + K*fH2O -> 0 blowup
        return 0.0, 0.0, 0.0

    T = max(float(T_exo), 273.15)
    is_real = _resolve_use_real_gas(use_real_gas_eos)
    if is_real:
        phi_map = calc_fugacity_coefficients_pr(
            T, P_Pa, y_norm, species_list=SPECIES_TUBE, P_unit='Pa'
        )
        phi_arr = np.array([phi_map[sp] for sp in SPECIES_TUBE], dtype=float)
        f = y_norm * P_bar * phi_arr
    else:
        f = y_norm * P_bar

    fH2, fCO2, fCO, fMeOH, fH2O = (
        float(f[0]), float(f[1]), float(f[2]), float(f[3]), float(f[4])
    )
    if fH2 <= 1e-15:
        return 0.0, 0.0, 0.0

    # Authentic Graaf et al. (1988), Chem. Eng. Sci. 43(12), 3185-3195 Table 5 rate constants
    k1 = 4.89e7 * np.exp(-113000.0 / (R_GAS * T))   # CO + 2 H2 <-> CH3OH [mol/(kg*s*bar)]
    k2 = 9.64e11 * np.exp(-152900.0 / (R_GAS * T))  # CO2 + H2 <-> CO + H2O [mol/(kg*s*bar^0.5)]
    k3 = 1.09e5 * np.exp(-87500.0 / (R_GAS * T))    # CO2 + 3 H2 <-> CH3OH + H2O [mol/(kg*s*bar)]

    # Adsorption constants
    K_CO  = 2.16e-5 * np.exp(46800.0 / (R_GAS * T))
    K_CO2 = 7.05e-7 * np.exp(61700.0 / (R_GAS * T))
    K_H2O_over_sqrt_KH2 = 6.37e-9 * np.exp(84000.0 / (R_GAS * T))

    # Equilibrium constants (Khademi Table 3, in bar^-2, dimensionless, bar^-2)
    Kp1 = 10.0 ** (5139.0 / T - 12.621)
    Kp2 = 10.0 ** (-2073.0 / T + 2.029)
    Kp3 = 10.0 ** (3066.0 / T - 10.592)

    denom1 = 1.0 + K_CO * fCO + K_CO2 * fCO2
    denom2 = np.sqrt(fH2) + K_H2O_over_sqrt_KH2 * fH2O
    denom = max(denom1 * denom2, 1e-30)

    # Reversible driving forces preserving microscopic reversibility and clean zero-species limits
    denom_eq1 = max(Kp1, 1e-30) * fCO * (fH2 ** 2)
    if denom_eq1 > 1e-30:
        eta1 = fMeOH / denom_eq1
        df1 = 0.0 if abs(1.0 - eta1) <= _REV_TOL else fCO * (fH2 ** 1.5) * (1.0 - eta1)
    else:
        df1 = -fMeOH / (max(Kp1, 1e-30) * np.sqrt(fH2))

    denom_eq2 = max(Kp2, 1e-30) * fCO2 * fH2
    if denom_eq2 > 1e-30:
        eta2 = (fCO * fH2O) / denom_eq2
        df2 = 0.0 if abs(1.0 - eta2) <= _REV_TOL else fCO2 * fH2 * (1.0 - eta2)
    else:
        df2 = -(fCO * fH2O) / max(Kp2, 1e-30)

    denom_eq3 = max(Kp3, 1e-30) * fCO2 * (fH2 ** 3)
    if denom_eq3 > 1e-30:
        eta3 = (fMeOH * fH2O) / denom_eq3
        df3 = 0.0 if abs(1.0 - eta3) <= _REV_TOL else fCO2 * (fH2 ** 1.5) * (1.0 - eta3)
    else:
        df3 = -(fMeOH * fH2O) / (max(Kp3, 1e-30) * (fH2 ** 1.5))

    if eta_exo is None:
        eff_eta = 1.0
    elif isinstance(eta_exo, str) and eta_exo.lower() == "dynamic":
        _, eff_eta = calc_thiele_tube(
            T, P_Pa, y_norm, kinetics_mode="benchmark_graaf", use_real_gas_eos=is_real
        )
    elif callable(eta_exo):
        eff_eta = float(eta_exo(T, P_Pa, y_norm))
    else:
        eff_eta = float(eta_exo)

    r1 = eff_eta * k1 * K_CO * df1 / denom
    r2 = eff_eta * k2 * K_CO2 * df2 / denom
    r3 = eff_eta * k3 * K_CO2 * df3 / denom

    if abs(r1) <= _RATE_ZERO_TOL:
        r1 = 0.0
    if abs(r2) <= _RATE_ZERO_TOL:
        r2 = 0.0
    if abs(r3) <= _RATE_ZERO_TOL:
        r3 = 0.0

    return float(r1), float(r2), float(r3)


def kinetics_itoh_benchmark(T_endo: float, P_endo: float, y_endo: np.ndarray,
                            mode: str = "khademi_literal",
                            eta_endo: float | str | None = 1.0,
                            rho_cat_endo: float = 1077.0,
                            use_real_gas_eos: bool | None = None,
                            full_fugacity_shell: bool = False) -> float:
    """
    Itoh (1987) / Khademi et al. (2009, Eq. 8 & Table 4) dehydrogenation kinetics in
    algebraically rationalized, singularity-free form.
    """
    effective_mode = _ITOH_BENCHMARK_MODE_OVERRIDE if _ITOH_BENCHMARK_MODE_OVERRIDE is not None else mode
    T = max(float(T_endo), 200.0)
    Kp_override = (4.89e35 * np.exp(-3190.0 / T)) if effective_mode in ("khademi_literal", "literal") else None
    return _eval_itoh_ch_rate(
        T, P_endo, y_endo, Kp_Pa3_override=Kp_override,
        eta_endo=eta_endo, rho_cat_endo=rho_cat_endo,
        use_real_gas_eos=use_real_gas_eos,
        full_fugacity_shell=full_fugacity_shell,
        bench_mode=effective_mode,
    )


# ---------------------------------------------------------------------------
# Axial Thiele Profile Evaluator
# ---------------------------------------------------------------------------

def calc_axial_thiele_profile(sol, geom, cat_tube=None, cat_shell=None,
                              Deff_tube: float = 5.5e-7, Deff_shell: float = 1.0e-7,
                              kinetics_mode: str = "production_vbf",
                              bench_mode: str | None = None,
                              use_real_gas_eos: bool | None = None,
                              full_fugacity_vbf: bool = False,
                              full_fugacity_shell: bool = False) -> dict:
    """
    Evaluates continuous axial profiles of Thiele modulus Phi(z) and effectiveness factor eta(z)
    for tube and shell along the reactor axis from a solved reactor solution object.
    """
    z_grid = getattr(sol, 't', None)
    if z_grid is None:
        raise ValueError("Solution object must contain axial grid attribute 't'")

    dp_tube = getattr(cat_tube, 'dp', 0.00547) if cat_tube else 0.00547
    rho_b_tube = getattr(cat_tube, 'rho_b', 1140.0) if cat_tube else 1140.0
    eps_tube = getattr(cat_tube, 'eps', 0.39) if cat_tube else 0.39

    dp_shell = getattr(cat_shell, 'dp', 0.00355) if cat_shell else 0.00355
    rho_b_shell = getattr(cat_shell, 'rho_b', 1077.0) if cat_shell else 1077.0
    eps_shell = getattr(cat_shell, 'eps', 0.40) if cat_shell else 0.40

    m = len(z_grid)
    phi_tube = np.zeros(m)
    eta_tube = np.zeros(m)
    phi_shell = np.zeros(m)
    eta_shell = np.zeros(m)

    num_states = sol.y.shape[0]
    is_tcr = num_states >= 14
    len_endo = (num_states - 11) if is_tcr else 0

    for j in range(m):
        # Tube state
        y_t = _normalize_mole_fractions(sol.y[0:7, j])
        T_t = sol.y[7 + len_endo, j] if is_tcr else sol.y[7, j]
        P_t = sol.y[9 + len_endo, j] if is_tcr else sol.y[8, j]

        phi_tube[j], eta_tube[j] = calc_thiele_tube(
            T_t, P_t, y_t, dp=dp_tube, rho_b=rho_b_tube, eps=eps_tube, Deff=Deff_tube,
            kinetics_mode=kinetics_mode, full_fugacity_vbf=full_fugacity_vbf,
            use_real_gas_eos=use_real_gas_eos,
        )

        if is_tcr:
            # Shell state
            y_s = _normalize_mole_fractions(sol.y[7:7+len_endo, j])
            T_s = sol.y[8 + len_endo, j]
            P_s = sol.y[10 + len_endo, j]

            phi_shell[j], eta_shell[j] = calc_thiele_shell(
                T_s, P_s, y_s, dp=dp_shell, rho_b=rho_b_shell, eps=eps_shell,
                Deff=Deff_shell, rho_cat_endo=rho_b_shell, bench_mode=bench_mode,
                use_real_gas_eos=use_real_gas_eos, full_fugacity_shell=full_fugacity_shell,
            )

    return {
        "z": z_grid,
        "Phi_tube": phi_tube,
        "eta_tube": eta_tube,
        "Phi_shell": phi_shell if is_tcr else None,
        "eta_shell": eta_shell if is_tcr else None,
        "eta_tube_mean": float(np.mean(eta_tube)),
        "eta_tube_min": float(np.min(eta_tube)),
        "tube_eta_mean": float(np.mean(eta_tube)),
        "tube_eta_min": float(np.min(eta_tube)),
        "eta_shell_mean": float(np.mean(eta_shell)) if is_tcr else None,
        "eta_shell_min": float(np.min(eta_shell)) if is_tcr else None,
        "shell_eta_mean": float(np.mean(eta_shell)) if is_tcr else None,
        "shell_eta_min": float(np.min(eta_shell)) if is_tcr else None,
    }
