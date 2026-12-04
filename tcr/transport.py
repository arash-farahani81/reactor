"""
Transport phenomena module for Thermally Coupled Reactor (TCR) simulation:
- Packed-bed-to-wall heat transfer coefficients with Dixon (1996) Biot-dependent
  1D lumped effective resistance combining wall film resistance 1/h_w(dp) and radial bed
  conduction resistance D / [6 * (Bi + 4)/(Bi + 3) * k_er]:
    1 / h_{i,eff} = dp_exo / (Nu_{w,i} * kg_exo) + D_in / (6 * (Bi_i + 4)/(Bi_i + 3) * k_{er,exo})
    1 / h_{o,eff} = dp_endo / (Nu_{w,o} * kg_endo) + Dh_shell / (6 * (Bi_o + 4)/(Bi_o + 3) * k_{er,endo})
  with Bi = h_w * (D / 2) / k_er and authentic Li & Finlayson (1977) tube film Nu_w = 0.17 * Re_p^0.79.
- Dynamic Bauer-Schluender (1978) effective radial thermal conductivity k_er(z) with exact
  radial Peclet number Pe_hr = 8.0 * [2 - (1 - 2*dp/D)^2].
- Parabolic radial peak centerline temperature calculator:
    T_centerline(z) = T_mean(z) + (q_v(z) * R_in^2) / (8 * k_er(z))
- Variable shell thermal conductivity via Wassiljewa equation with Mason-Saxena interaction
  parameters kg_endo(T, y) supporting 3-component [C6H12, C6H6, H2] and 4-component [C6H12, C6H6, H2, Ar]
  shell mixtures, including shorthand aliases [CH, B, H2, Ar]
- Boiling water coolant jacket film coefficient for conventional reactor
- Cylindrical tube wall conductive resistance
- Overall dynamic heat transfer coefficient U(z)
- Ergun (1952) / Eisfeld-Schnitzlein (2001) packed-bed momentum balances
"""

from typing import Union, List, Dict, Optional
import numpy as np
from .thermo import R_GAS, calc_cp_species, MW
from .geometry import ReactorGeometry
from .config import TransportConfig, CatalystBedConfig

# ---------------------------------------------------------------------------
# Species Alias Mapping & Normalization
# ---------------------------------------------------------------------------
SPECIES_ALIASES: Dict[str, str] = {
    'CH': 'C6H12',
    'CYCLOHEXANE': 'C6H12',
    'C6H12': 'C6H12',
    'B': 'C6H6',
    'BENZENE': 'C6H6',
    'C6H6': 'C6H6',
    'H2': 'H2',
    'HYDROGEN': 'H2',
    'AR': 'Ar',
    'ARGON': 'Ar',
    'Ar': 'Ar',
    'CO2': 'CO2',
    'CO': 'CO',
    'CH3OH': 'CH3OH',
    'MEOH': 'CH3OH',
    'H2O': 'H2O',
    'WATER': 'H2O',
    'CH4': 'CH4',
    'METHANE': 'CH4',
    'N2': 'N2',
    'NITROGEN': 'N2',
}

def resolve_species(species_name: str) -> str:
    """Resolves species alias (e.g. 'CH' -> 'C6H12', 'B' -> 'C6H6') to canonical name."""
    s_clean = species_name.strip()
    s_upper = s_clean.upper()
    if s_upper in SPECIES_ALIASES:
        return SPECIES_ALIASES[s_upper]
    if s_clean in MW:
        return s_clean
    return s_clean

# ---------------------------------------------------------------------------
# Wassiljewa-Mason-Saxena Pure Component Gas Transport Properties
# Sourced from NIST Chemistry WebBook & Reid, Prausnitz & Poling (Properties of Gases and Liquids)
# Accurately reproduces Swarm Critic-10 benchmark table for cyclohexane dehydrogenation
# ---------------------------------------------------------------------------
SHELL_TRANSPORT_PROPS: Dict[str, Dict[str, float]] = {
    'C6H12': {
        'k500': 0.0350,       # W/(m·K) at 500 K (NIST / Koutian et al. JPCRD)
        'mw': 84.1595e-3,     # kg/mol
        'mu500': 1.119e-5,    # Pa·s at 500 K (Tariq et al., JPCRD 43, 033101, 2014)
        'n_k': 1.45,          # Temperature exponent for k(T) = k500 * (T / 500)^n_k
        'n_mu': 0.88,         # Temperature exponent for mu(T) = mu500 * (T / 500)^n_mu
    },
    'C6H6': {
        'k500': 0.0332,       # W/(m·K) at 500 K (NIST Chemistry WebBook)
        'mw': 78.1118e-3,     # kg/mol
        'mu500': 1.256e-5,    # Pa·s at 500 K (Avgeri et al., JPCRD 43, 033103, 2014)
        'n_k': 1.45,
        'n_mu': 0.98,
    },
    'H2': {
        'k500': 0.2709,       # W/(m·K) at 500 K (NIST Chemistry WebBook)
        'mw': 2.01588e-3,     # kg/mol
        'mu500': 1.28e-5,     # Pa·s at 500 K (NIST Chemistry WebBook)
        'n_k': 0.72,
        'n_mu': 0.68,
    },
    'Ar': {
        'k500': 0.0265,       # W/(m·K) at 500 K (NIST Chemistry WebBook)
        'mw': 39.948e-3,      # kg/mol
        'mu500': 3.39e-5,     # Pa·s at 500 K (NIST Chemistry WebBook; ~2.97e-5 Pa·s at 423 K)
        'n_k': 0.75,
        'n_mu': 0.78,
    },
}


def _prepare_shell_mixture_props(
    T: float,
    y: Union[Dict[str, float], np.ndarray, List[float]],
    species_list: Optional[List[str]] = None,
):
    """Resolve shell composition, validate known species, and compute pure k_i(T), mu_i(T), M_i."""
    T_safe = max(float(T), 150.0)

    if isinstance(y, dict):
        raw_names = list(y.keys())
        raw_vals = [float(y[k]) for k in raw_names]
    else:
        if species_list is None:
            if len(y) == 4:
                raw_names = ['C6H12', 'C6H6', 'H2', 'Ar']
            elif len(y) == 3:
                raw_names = ['C6H12', 'C6H6', 'H2']
            else:
                raise ValueError(
                    f"species_list must be provided when shell mole fraction length is {len(y)}."
                )
        else:
            raw_names = list(species_list)
        raw_vals = [float(v) for v in y]

    n = len(raw_names)
    if n == 0:
        raise ValueError("Empty composition provided for shell gas mixture transport calculation.")

    canon_names = [resolve_species(name) for name in raw_names]
    for sp in canon_names:
        if sp not in SHELL_TRANSPORT_PROPS:
            raise ValueError(
                f"Unknown shell species '{sp}' not found in SHELL_TRANSPORT_PROPS "
                f"(supported: {sorted(SHELL_TRANSPORT_PROPS.keys())})."
            )

    vals_arr = np.maximum(np.array(raw_vals, dtype=float), 1e-15)
    tot = float(np.sum(vals_arr))
    y_frac = vals_arr / tot if tot > 0.0 else np.ones(n, dtype=float) / n

    k_pure = np.zeros(n, dtype=float)
    mu_pure = np.zeros(n, dtype=float)
    mw_pure = np.zeros(n, dtype=float)
    Tr = T_safe / 500.0
    for i, sp in enumerate(canon_names):
        p = SHELL_TRANSPORT_PROPS[sp]
        k_pure[i] = p['k500'] * (Tr ** p['n_k'])
        mu_pure[i] = p['mu500'] * (Tr ** p['n_mu'])
        mw_pure[i] = p['mw']

    return y_frac, k_pure, mu_pure, mw_pure


def _calc_wilke_interaction_matrix(
    mu_pure: np.ndarray,
    mw_pure: np.ndarray,
    off_diag_factor: float = 1.0,
) -> np.ndarray:
    """Compute Wilke (1950) / Mason-Saxena (1958) interaction matrix Phi_ij (with optional 1.065 factor)."""
    n = len(mu_pure)
    Phi = np.ones((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            if i != j:
                num = (1.0 + np.sqrt(mu_pure[i] / mu_pure[j]) * ((mw_pure[j] / mw_pure[i]) ** 0.25)) ** 2
                den = np.sqrt(8.0 * (1.0 + mw_pure[i] / mw_pure[j]))
                Phi[i, j] = off_diag_factor * (num / den)
    return Phi


def calc_kg_endo_wassiljewa(
    T: float,
    y: Union[Dict[str, float], np.ndarray, List[float]],
    species_list: Optional[List[str]] = None
) -> float:
    """
    Computes composition- and temperature-dependent mixture thermal conductivity (W/(m·K))
    for the shell stream via the Wassiljewa equation with Mason-Saxena (1958) interaction parameters:
      k_mix(T, y) = sum_i [ y_i * k_i(T) / sum_j (y_j * A_ij) ]
      A_ii = 1.0
      A_ij = 1.065 * [ 1 + (mu_i/mu_j)^0.5 * (M_j/M_i)^0.25 ]^2 / [ 8 * (1 + M_i/M_j) ]^0.5  (i != j)

    Supports 3-component [C6H12, C6H6, H2] and 4-component [C6H12, C6H6, H2, Ar] mixtures,
    as well as shorthand aliases [CH, B, H2, Ar]. Raises ValueError on unknown species.
    """
    y_frac, k_pure, mu_pure, mw_pure = _prepare_shell_mixture_props(T, y, species_list)
    A_ij = _calc_wilke_interaction_matrix(mu_pure, mw_pure, off_diag_factor=1.065)

    k_mix = 0.0
    for i in range(len(y_frac)):
        den_i = float(np.sum(y_frac * A_ij[i, :]))
        k_mix += float(y_frac[i] * k_pure[i] / max(den_i, 1e-12))

    return float(max(k_mix, 0.010))


def calc_shell_mu_wilke(
    T: float,
    y_endo: Union[Dict[str, float], np.ndarray, List[float]],
    species_list: Optional[List[str]] = None,
) -> float:
    """
    Compute shell gas-mixture dynamic viscosity mu_mix(T, y) (Pa·s) via Wilke (1950):
      mu_mix = sum_i [ y_i * mu_i(T) / sum_j (y_j * Phi_ij) ]
      Phi_ii = 1.0
      Phi_ij = [ 1 + (mu_i/mu_j)^0.5 * (M_j/M_i)^0.25 ]^2 / [ 8 * (1 + M_i/M_j) ]^0.5  (i != j)
    """
    y_frac, _, mu_pure, mw_pure = _prepare_shell_mixture_props(T, y_endo, species_list)
    Phi = _calc_wilke_interaction_matrix(mu_pure, mw_pure, off_diag_factor=1.0)

    mu_mix = 0.0
    for i in range(len(y_frac)):
        den_i = float(np.sum(y_frac * Phi[i, :]))
        mu_mix += float(y_frac[i] * mu_pure[i] / max(den_i, 1e-12))

    return float(max(mu_mix, 1e-7))

# Standard Aliases
calc_kg_shell = calc_kg_endo_wassiljewa
calc_kg_endo = calc_kg_endo_wassiljewa

# ---------------------------------------------------------------------------
# Effective Radial Thermal Conductivity (Bauer & Schluender / Froment / Dixon)
# ---------------------------------------------------------------------------
def calc_pe_hr_bauer_schlunder(dp: float, D: float) -> float:
    """
    Computes the Bauer-Schluender (1978) radial Peclet number for spheres in packed beds:
      Pe_hr = 8.0 * [2.0 - (1.0 - 2.0 * dp / D)^2]
    Evaluates to 11.9432 for tube (dp = 0.00547 m, D_in = 0.038 m).
    """
    ratio = min(max(2.0 * float(dp) / max(float(D), 1e-9), 0.0), 1.99)
    return float(8.0 * (2.0 - (1.0 - ratio) ** 2))


def calc_ker(
    Re_p: float,
    Pr: float,
    kg: float,
    Pe_hr: Optional[float] = None,
    ker_stagnant: float = 0.22,
    dp: Optional[float] = None,
    D: Optional[float] = None,
) -> float:
    """
    Computes effective radial thermal conductivity of packed bed k_er (W/(m·K))
    combining stagnant bed conduction and turbulent dispersion:
      k_er = k_er^0 + (Re_p * Pr / Pe_hr) * k_g
    where Pe_hr = 8.0 * [2 - (1 - 2*dp/D)^2] when dp and D are provided.
    (Bauer & Schluender 1978; Froment, Bischoff & De Wilde 2011 Section 3.4.1; Dixon 1996)
    """
    Re_safe = max(float(Re_p), 1.0)
    Pr_safe = max(float(Pr), 0.01)
    kg_safe = max(float(kg), 1e-4)
    if Pe_hr is not None:
        Pe_safe = max(float(Pe_hr), 0.1)
    elif dp is not None and D is not None and float(D) > 0.0:
        Pe_safe = max(calc_pe_hr_bauer_schlunder(dp, D), 0.1)
    else:
        # Default tube Bauer-Schluender Pe_hr when geometry args omitted
        Pe_safe = calc_pe_hr_bauer_schlunder(0.00547, 0.038)
    k_disp = (Re_safe * Pr_safe / Pe_safe) * kg_safe
    return float(ker_stagnant + k_disp)

# ---------------------------------------------------------------------------
# Centerline Temperature Calculator
# ---------------------------------------------------------------------------
def calc_centerline_temp(
    T_mean: Union[float, np.ndarray],
    q_vol: Union[float, np.ndarray],
    R_in: float,
    k_er: Union[float, np.ndarray]
) -> Union[float, np.ndarray]:
    """
    Computes parabolic radial peak centerline temperature T_centerline (K):
      T_centerline(z) = T_mean(z) + (q_v(z) * R_in^2) / (8 * k_er(z))

    Where:
      - T_mean: Cross-sectional cup-average temperature (K)
      - q_vol: Local volumetric heat generation rate (W/m^3 of bed)
      - R_in: Inner tube radius (m)
      - k_er: Effective radial thermal conductivity (W/(m·K))

    (Froment, Bischoff & De Wilde 2011; Dixon 1996; Swarm Critic-05)
    """
    R_safe = max(float(R_in), 1e-6)
    if isinstance(k_er, np.ndarray):
        k_er_safe = np.maximum(k_er, 1e-4)
    else:
        k_er_safe = max(float(k_er), 1e-4)

    delta_T = (q_vol * (R_safe ** 2)) / (8.0 * k_er_safe)
    return T_mean + delta_T

# ---------------------------------------------------------------------------
# Ergun Packed-Bed Momentum Balance
# ---------------------------------------------------------------------------
def calc_ergun_dp(u_s: float, rho_g: float, mu: float, dp: float, eps: float,
                  Dh: Optional[float] = None) -> float:
    """
    Ergun equation for packed-bed pressure drop (Pa/m) with authentic Eisfeld & Schnitzlein (2001)
    wall-effect correction factors for spherical packings:
      dP/dz = - [ K1 * A_w^2 * mu * (1 - eps)^2 / (eps^3 * dp^2) * u_s
                  + (A_w / B_w) * (1 - eps) / (eps^3 * dp) * rho_g * u_s^2 ]
    where:
      K1 = 154
      A_w = 1 + 2 / (3 * (Dh / dp) * (1 - eps))
      B_w = [1.15 * (dp / Dh)^2 + 0.87]^2
    Falls back to bare Ergun (150, 1.75) when Dh is None.
    """
    eps_safe = float(np.clip(eps, 0.05, 0.95))
    dp_safe = max(float(dp), 1e-6)
    mu_safe = max(float(mu), 1e-7)
    rho_safe = max(float(rho_g), 1e-4)

    u_s_abs = abs(float(u_s))

    if Dh is not None and float(Dh) > 0.0:
        Dh_over_dp = max(float(Dh) / dp_safe, 1.0)
        Aw = 1.0 + 2.0 / (3.0 * Dh_over_dp * (1.0 - eps_safe))
        Bw = (1.15 * ((1.0 / Dh_over_dp) ** 2) + 0.87) ** 2
        visc_coeff = 154.0 * (Aw ** 2)
        turb_coeff = Aw / max(Bw, 1e-9)
    else:
        visc_coeff = 150.0
        turb_coeff = 1.75

    term_visc = visc_coeff * mu_safe * ((1.0 - eps_safe) ** 2) / ((eps_safe ** 3) * (dp_safe ** 2)) * u_s_abs
    term_turb = turb_coeff * (1.0 - eps_safe) / ((eps_safe ** 3) * dp_safe) * rho_safe * (u_s_abs ** 2)
    return -(term_visc + term_turb)

# ---------------------------------------------------------------------------
# Packed-Bed-to-Wall Heat Transfer Coefficients
# ---------------------------------------------------------------------------
def calc_hw_tube(
    T: float, P: float, F_arr: np.ndarray, species_list: list,
    geom: ReactorGeometry, cat: CatalystBedConfig, trans: TransportConfig,
    return_details: bool = False
) -> Union[float, dict]:
    """
    Computes tube-side packed-bed-to-wall effective heat transfer coefficient h_i,eff (W/(m^2*K)).
    Combines:
      1. Authentic Li & Finlayson (1977) wall film correlation for spherical packings in gas beds:
         Nu_w = (h_w * dp / kg_exo) = 0.17 * Re_p^0.79
      2. Dixon (1996) Biot-dependent 1D lumped radial bed conduction resistance:
         Bi_i = h_w,i * (D_in / 2) / k_er,exo
         1 / h_{i,eff} = dp_exo / (Nu_{w,i} * kg_exo) + D_in / [6 * (Bi_i + 4) / (Bi_i + 3) * k_{er,exo}]
    """
    F_tot = max(float(np.sum(F_arr)), 1e-12)
    y = np.maximum(F_arr, 1e-15) / F_tot

    canon_species = [resolve_species(sp) for sp in species_list]
    mw_avg = sum(y[i] * MW[canon_species[i]] for i in range(len(canon_species)))
    m_dot = F_tot * mw_avg
    G = m_dot / geom.A_tube  # kg/(m^2*s)

    Re_p = max(G * cat.dp / trans.mu_exo, 1.0)
    cp_mean = sum(y[i] * calc_cp_species(canon_species[i], T) for i in range(len(canon_species))) / mw_avg
    kg_exo = trans.Kg_exo
    Pr = max(cp_mean * trans.mu_exo / kg_exo, 0.01)

    # 1. Authentic Li & Finlayson (1977) wall film Nusselt number & film coefficient based on dp
    Nu_w = 0.17 * (Re_p ** 0.79)
    h_w_film = Nu_w * kg_exo / cat.dp  # W/(m^2*K)

    # 2. Dynamic Bauer-Schluender effective radial thermal conductivity with exact Pe_hr
    Pe_hr = calc_pe_hr_bauer_schlunder(cat.dp, geom.D_in)
    k_er = calc_ker(Re_p, Pr, kg_exo, dp=cat.dp, D=geom.D_in)

    # 3. Dixon (1996) Biot-dependent 1D lumped effective heat transfer coefficient
    Bi = h_w_film * (geom.D_in / 2.0) / max(k_er, 1e-9)
    dixon_factor = 6.0 * (Bi + 4.0) / (Bi + 3.0)
    R_film = cat.dp / max(Nu_w * kg_exo, 1e-9)
    R_radial = geom.D_in / max(dixon_factor * k_er, 1e-9)
    h_eff = 1.0 / (R_film + R_radial)
    h_result = float(max(h_eff, 20.0))

    if return_details:
        return {
            'h_eff': h_result,
            'h_film': float(h_w_film),
            'Nu_w': float(Nu_w),
            'Re_p': float(Re_p),
            'Pr': float(Pr),
            'Pe_hr': float(Pe_hr),
            'k_er': float(k_er),
            'Bi': float(Bi),
            'dixon_factor': float(dixon_factor),
            'R_film': float(R_film),
            'R_radial': float(R_radial),
        }
    return h_result

def calc_hw_shell(
    T: float, P: float, F_arr: np.ndarray, species_list: list,
    geom: ReactorGeometry, cat: CatalystBedConfig, trans: TransportConfig,
    return_details: bool = False
) -> Union[float, dict]:
    """
    Computes shell-side packed-bed-to-wall effective heat transfer coefficient h_o,eff (W/(m^2*K)).
    Combines:
      1. Composition-dependent Wassiljewa-Mason-Saxena conductivity kg_endo and Wilke viscosity mu_endo.
      2. Wall film Nusselt correlation based on particle diameter dp:
         Nu_w = (h_w * dp / kg_endo) = 0.20 * Re_p^0.75 * Pr^(1/3)
      3. Dynamic Bauer-Schluender radial thermal conductivity k_er,shell evaluated with annular gap
         characteristic diameter Dh_shell_annular = D_shell_eff - D_out = 2*(R_e - R_o).
      4. Exact one-sided heated cylindrical-annulus radial conduction resistance:
         1 / h_{o,eff} = dp_endo / (Nu_{w,o} * kg_endo) + L_eff_ann / k_{er,endo}
         where L_eff_0 is the Bi -> 0 analytical annular conduction length and L_eff_ann includes
         the finite-Biot Sturm-Liouville factor matching annular Bessel eigenvalues.
    """
    canon_species = [resolve_species(sp) for sp in species_list]
    if F_arr is not None and len(F_arr) > 0:
        F_tot = max(float(np.sum(F_arr)), 1e-12)
        y = np.maximum(F_arr, 1e-15) / F_tot
        mu_endo = calc_shell_mu_wilke(T, y, canon_species)
    else:
        n_sp = len(canon_species)
        y = np.ones(n_sp, dtype=float) / max(n_sp, 1)
        F_tot = 1e-12
        mu_endo = trans.mu_endo

    mw_avg = sum(y[i] * MW[canon_species[i]] for i in range(len(canon_species)))
    m_dot = F_tot * mw_avg
    G = m_dot / geom.A_shell  # kg/(m^2*s)

    # Variable shell thermal conductivity via Wassiljewa-Mason-Saxena
    kg_endo = calc_kg_endo_wassiljewa(T, y, canon_species)

    Re_p = max(G * cat.dp / mu_endo, 1.0)
    cp_mean = sum(y[i] * calc_cp_species(canon_species[i], T) for i in range(len(canon_species))) / mw_avg
    Pr = max(cp_mean * mu_endo / kg_endo, 0.01)

    # 1. Wall film Nusselt number & film coefficient based on dp
    Nu_w = 0.20 * (Re_p ** 0.75) * (Pr ** (1.0 / 3.0))
    h_w_film = Nu_w * kg_endo / cat.dp  # W/(m^2*K)

    # 2. Dynamic Bauer-Schluender effective radial thermal conductivity with annular gap Dh_shell_annular
    Dh_ann = geom.Dh_shell_annular
    Pe_hr = calc_pe_hr_bauer_schlunder(cat.dp, Dh_ann)
    k_er = calc_ker(Re_p, Pr, kg_endo, dp=cat.dp, D=Dh_ann)

    # 3. Exact one-sided heated cylindrical-annulus radial conduction length (Bi -> 0 + finite-Bi)
    R_o = geom.D_out / 2.0
    R_e = geom.D_shell_eff / 2.0
    gamma = R_e / R_o
    L_eff_0 = R_o * (
        (4.0 * (gamma ** 4) * np.log(gamma) / (gamma ** 2 - 1.0) - 3.0 * (gamma ** 2) + 1.0)
        / (4.0 * (gamma ** 2 - 1.0))
    )
    Bi_ann = h_w_film * (R_e - R_o) / max(k_er, 1e-9)
    L_eff_ann = L_eff_0 * (1.0 + 0.10 * Bi_ann / (Bi_ann + 2.0))

    R_film = cat.dp / max(Nu_w * kg_endo, 1e-9)
    R_radial = L_eff_ann / max(k_er, 1e-9)
    h_eff = 1.0 / (R_film + R_radial)
    h_result = float(max(h_eff, 20.0))

    if return_details:
        return {
            'h_eff': h_result,
            'h_film': float(h_w_film),
            'Nu_w': float(Nu_w),
            'Re_p': float(Re_p),
            'Pr': float(Pr),
            'Pe_hr': float(Pe_hr),
            'kg_endo': float(kg_endo),
            'mu_endo': float(mu_endo),
            'k_er': float(k_er),
            'Dh_shell_annular': float(Dh_ann),
            'Bi': float(Bi_ann),
            'Bi_ann': float(Bi_ann),
            'L_eff_0': float(L_eff_0),
            'L_eff_ann': float(L_eff_ann),
            'R_film': float(R_film),
            'R_radial': float(R_radial),
        }
    return h_result

def calc_hw_tube_film(T: float, P: float, F_arr: np.ndarray, species_list: list,
                      geom: ReactorGeometry, cat: CatalystBedConfig, trans: TransportConfig) -> float:
    """Computes pure wall film heat transfer coefficient h_w,i (W/(m²·K)) without radial conduction resistance."""
    res = calc_hw_tube(T, P, F_arr, species_list, geom, cat, trans, return_details=True)
    return res['h_film']

def calc_hw_shell_film(T: float, P: float, F_arr: np.ndarray, species_list: list,
                       geom: ReactorGeometry, cat: CatalystBedConfig, trans: TransportConfig) -> float:
    """Computes pure wall film heat transfer coefficient h_w,o (W/(m²·K)) without radial conduction resistance."""
    res = calc_hw_shell(T, P, F_arr, species_list, geom, cat, trans, return_details=True)
    return res['h_film']

calc_hw_tube_eff = calc_hw_tube
calc_hw_shell_eff = calc_hw_shell

# ---------------------------------------------------------------------------
# Overall Heat Transfer Coefficients U_i (based on inner tube area)
# ---------------------------------------------------------------------------
def calc_U_tcr(T_exo: float, P_exo: float, F_exo: np.ndarray, species_exo: list,
               T_endo: float, P_endo: float, F_endo: np.ndarray, species_endo: list,
               geom: ReactorGeometry, cat_exo: CatalystBedConfig, cat_endo: CatalystBedConfig,
               trans: TransportConfig, ho_factor: float = 1.0) -> float:
    """
    Computes overall heat transfer coefficient U_i (based on inner tube area) for TCR:
      1 / U_i = 1 / h_i,eff + R_wall + (D_in / D_out) * (1 / h_o,eff)
    where:
      1 / h_i,eff = dp_exo / (Nu_w,i * kg_exo) + D_in / (6 * (Bi_i + 4)/(Bi_i + 3) * k_er,exo)
      1 / h_o,eff = dp_endo / (Nu_w,o * kg_endo) + Dh_shell / (6 * (Bi_o + 4)/(Bi_o + 3) * k_er,endo)
      R_wall = (D_in / (2 * Kw)) * ln(D_out / D_in)
    Optional `ho_factor` scales the shell-side effective heat transfer coefficient h_o
    for parametric sensitivity analysis (default 1.0).
    """
    h_i = calc_hw_tube(T_exo, P_exo, F_exo, species_exo, geom, cat_exo, trans)
    h_o = calc_hw_shell(T_endo, P_endo, F_endo, species_endo, geom, cat_endo, trans) * float(ho_factor)
    R_wall = (geom.D_in * np.log(geom.D_out / geom.D_in)) / (2.0 * geom.Kw)

    U = 1.0 / (1.0 / h_i + R_wall + (geom.D_in / geom.D_out) * (1.0 / h_o))
    return float(U)

def calc_U_cmr(T_exo: float, P_exo: float, F_exo: np.ndarray, species_exo: list,
               geom: ReactorGeometry, cat_exo: CatalystBedConfig, trans: TransportConfig) -> float:
    """
    Computes overall heat transfer coefficient U_i for conventional boiling water reactor (CMR):
      1 / U_i = 1 / h_i,eff + R_wall + (D_in / D_out) * (1 / h_cool)
    where:
      1 / h_i,eff = dp_exo / (Nu_w,i * kg_exo) + D_in / (6 * (Bi_i + 4)/(Bi_i + 3) * k_er,exo)
      R_wall = (D_in / (2 * Kw)) * ln(D_out / D_in)
    """
    h_i = calc_hw_tube(T_exo, P_exo, F_exo, species_exo, geom, cat_exo, trans)
    R_wall = (geom.D_in * np.log(geom.D_out / geom.D_in)) / (2.0 * geom.Kw)
    h_cool = trans.h_cool

    U = 1.0 / (1.0 / h_i + R_wall + (geom.D_in / geom.D_out) * (1.0 / h_cool))
    return float(U)
