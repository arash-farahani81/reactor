"""
Input/Output and serialization module:
- Exports master simulation_results.json
- Exports simulation_summary.md
- Computes process thermal duties (preheating, vaporization) from thermodynamics
"""

import json
import numpy as np
from .thermo import calc_enthalpy_species, SPECIES_TUBE, SPECIES_SHELL
from .geometry import ReactorGeometry
from .config import AppConfig
from .metrics import calc_ch_tsat_K, calc_ch_hvap_J_mol


def calc_process_thermal_duties(cfg: AppConfig, geom: ReactorGeometry, res_knee: dict) -> dict:
    """
    Computes rigorous thermal duties for feed preheating and vaporization (MW) by delegating
    directly to polynomial species enthalpies (tcr.thermo) and pressure-dependent cyclohexane
    saturation/latent heat correlations (tcr.metrics), supporting all 4 shell species [C6H12, C6H6, H2, Ar].
    """
    T_ambient = 298.15  # K (25 °C)
    dv = res_knee.get('decision_variables', {}) if isinstance(res_knee, dict) else {}

    # 1. Syngas feed preheating: T_ambient -> T_exo_0
    T_tube_in = float(dv.get('T_exo_0_K', cfg.feed_tube.T0))
    F_tube_tot = float(dv.get('F_exo_mol_s', cfg.feed_tube.F_total0))
    y_tube = np.asarray(cfg.feed_tube.y0, dtype=float)
    preheat_tube_W = sum(
        float(F_tube_tot * y_tube[idx])
        * max(calc_enthalpy_species(sp, T_tube_in) - calc_enthalpy_species(sp, T_ambient), 0.0)
        for idx, sp in enumerate(SPECIES_TUBE)
    )
    preheat_tube_MW = float(preheat_tube_W * geom.N_tubes * 1e-6)

    # 2. Shell feed preheating & pressure-dependent cyclohexane vaporization: T_ambient -> T_endo_0
    T_shell_in = float(dv.get('T_endo_0_K', cfg.feed_shell.T0))
    F_shell_tot = float(dv.get('F_endo_mol_s', cfg.feed_shell.F_total0))
    P_shell_bar = float(dv.get('P_endo_0_bar', cfg.feed_shell.P0 / 1e5))

    y_base = np.asarray(cfg.feed_shell.y0, dtype=float)
    if 'y_inert_shell' in dv:
        y_inert = float(np.clip(dv['y_inert_shell'], 0.0, 0.90))
        y_h2 = float(y_base[2]) if len(y_base) > 2 else 0.05
        y_ch = max(1.0 - y_inert - y_h2, 1e-4)
        y_shell = np.array([y_ch, 0.0, y_h2, y_inert], dtype=float)
        y_shell /= float(np.sum(y_shell))
    else:
        y_shell = y_base / max(float(np.sum(y_base)), 1e-15)

    n_sh = len(y_shell)
    sp_shell = SPECIES_SHELL[:n_sh]
    y_ch_in = float(y_shell[0])

    T_bp_CH = calc_ch_tsat_K(max(P_shell_bar, 0.1))
    T_dew_raw = calc_ch_tsat_K(max(y_ch_in * P_shell_bar, 0.02))
    T_vap = float(np.clip(max(T_dew_raw, T_ambient), T_ambient, T_bp_CH))
    dH_vap_CH = calc_ch_hvap_J_mol(T_vap)
    Cp_liq_ch = 156.0  # J/(mol·K)

    q_liq = Cp_liq_ch * max(T_vap - T_ambient, 0.0)
    q_vap = dH_vap_CH if y_ch_in > 1e-15 else 0.0
    q_superheat = (
        max(calc_enthalpy_species('C6H12', T_shell_in) - calc_enthalpy_species('C6H12', T_vap), 0.0)
        if T_shell_in > T_vap else 0.0
    )
    preheat_ch_W = float(F_shell_tot * y_ch_in) * (q_liq + q_vap + q_superheat)
    preheat_other_W = sum(
        float(F_shell_tot * y_shell[k])
        * max(calc_enthalpy_species(sp_shell[k], T_shell_in) - calc_enthalpy_species(sp_shell[k], T_ambient), 0.0)
        for k in range(1, n_sh)
    )
    preheat_shell_MW = float((preheat_ch_W + preheat_other_W) * geom.N_tubes * 1e-6)

    return {
        "syngas_preheat_duty_MW": preheat_tube_MW,
        "cyclohexane_vaporization_and_preheat_duty_MW": preheat_shell_MW,
        "total_feed_preheat_duty_MW": float(preheat_tube_MW + preheat_shell_MW),
        "T_bp_CH_K": float(T_bp_CH),
        "T_dew_CH_K": float(T_vap),
        "delta_H_vap_CH_kJ_mol": float(dH_vap_CH * 1e-3),
        "reaction_zone_external_cooling_utility_kW": 0.0
    }

def export_simulation_results(data: dict, json_path: str = "simulation_results.json"):
    """Saves master dictionary to JSON."""
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)

def export_simulation_summary(data: dict, md_path: str = "simulation_summary.md"):
    """Generates markdown summary table directly from simulation dictionary."""
    conv = data.get("conventional_baseline", {})
    conv_opt = data.get("conventional_optimized", {})
    co = data.get("cocurrent_baseline", {})
    ct = data.get("countercurrent_baseline", {})
    knee = data.get("tcr_nsga2_optimum", {})

    with open(md_path, "w", encoding="utf-8") as f:
        f.write("# Thermally Coupled Reactor (TCR) Simulation Performance Summary\n\n")
        f.write("Generated directly from `simulation_results.json` via the `tcr/` package.\n\n")
        f.write("| Performance Indicator | CMR Baseline | CMR Optimized | TCR Co-Current | TCR Counter-Current | TCR NSGA-II Optimum |\n")
        f.write("| :--- | :--- | :--- | :--- | :--- | :--- |\n")
        f.write(f"| **Gross MeOH Yield Eq. (28) (%)** | {conv.get('yield_khademi_eq28', 0.0):.2f}% | {conv_opt.get('yield_khademi_eq28', 0.0):.2f}% | {co.get('yield_khademi_eq28', 0.0):.2f}% | {ct.get('yield_khademi_eq28', 0.0):.2f}% | **{knee.get('yield_khademi_eq28', 0.0):.2f}%** |\n")
        f.write(f"| **Net COx MeOH Yield (%)** | {conv.get('yield_net_COx', 0.0):.2f}% | {conv_opt.get('yield_net_COx', 0.0):.2f}% | {co.get('yield_net_COx', 0.0):.2f}% | {ct.get('yield_net_COx', 0.0):.2f}% | **{knee.get('yield_net_COx', 0.0):.2f}%** |\n")
        f.write(f"| **Methanol Production (mol/s)** | {conv.get('MeOH_rate_net_plant', 0.0):.2f} | {conv_opt.get('MeOH_rate_net_plant', 0.0):.2f} | {co.get('MeOH_rate_net_plant', 0.0):.2f} | {ct.get('MeOH_rate_net_plant', 0.0):.2f} | **{knee.get('MeOH_rate_net_plant', 0.0):.2f}** |\n")
        f.write(f"| **Methanol Production (ton/day)** | {conv.get('daily_meoh_ton', 0.0):.2f} | {conv_opt.get('daily_meoh_ton', 0.0):.2f} | {co.get('daily_meoh_ton', 0.0):.2f} | {ct.get('daily_meoh_ton', 0.0):.2f} | **{knee.get('daily_meoh_ton', 0.0):.2f}** |\n")
        f.write(f"| **CO₂ Conversion (%)** | {conv.get('X_CO2', 0.0):.2f}% | {conv_opt.get('X_CO2', 0.0):.2f}% | {co.get('X_CO2', 0.0):.2f}% | {ct.get('X_CO2', 0.0):.2f}% | **{knee.get('X_CO2', 0.0):.2f}%** |\n")
        f.write(f"| **Total COx Conversion (%)** | {conv.get('X_COx', 0.0):.2f}% | {conv_opt.get('X_COx', 0.0):.2f}% | {co.get('X_COx', 0.0):.2f}% | {ct.get('X_COx', 0.0):.2f}% | **{knee.get('X_COx', 0.0):.2f}%** |\n")
        f.write(f"| **Cyclohexane Conversion (%)** | N/A | N/A | {co.get('X_CH', 0.0):.2f}% | {ct.get('X_CH', 0.0):.2f}% | **{knee.get('X_CH', 0.0):.2f}%** |\n")
        f.write(f"| **Benzene Production (mol/s)** | 0.00 | 0.00 | {co.get('Benzene_rate_plant', 0.0):.2f} | {ct.get('Benzene_rate_plant', 0.0):.2f} | **{knee.get('Benzene_rate_plant', 0.0):.2f}** |\n")
        f.write(f"| **Benzene Production (ton/day)** | 0.00 | 0.00 | {co.get('daily_benzene_ton', 0.0):.2f} | {ct.get('daily_benzene_ton', 0.0):.2f} | **{knee.get('daily_benzene_ton', 0.0):.2f}** |\n")
        f.write(f"| **Coproduced H₂ Rate (mol/s)** | 0.00 | 0.00 | {co.get('H2_rate_plant', 0.0):.2f} | {ct.get('H2_rate_plant', 0.0):.2f} | **{knee.get('H2_rate_plant', 0.0):.2f}** |\n")
        f.write(f"| **Coproduced H₂ Rate (ton/day)** | 0.00 | 0.00 | {co.get('daily_h2_ton', 0.0):.2f} | {ct.get('daily_h2_ton', 0.0):.2f} | **{knee.get('daily_h2_ton', 0.0):.2f}** |\n")
        f.write(f"| **Peak Bulk Temperature (K)** | {conv.get('T_max_exo', 0.0):.2f} | {conv_opt.get('T_max_exo', 0.0):.2f} | {co.get('T_max_exo', 0.0):.2f} | {ct.get('T_max_exo', 0.0):.2f} | **{knee.get('T_max_exo', 0.0):.2f}** |\n")
        f.write(f"| **Peak Centerline Temperature (K)** | {conv.get('T_centerline_max', 0.0):.2f} | {conv_opt.get('T_centerline_max', 0.0):.2f} | {co.get('T_centerline_max', 0.0):.2f} | {ct.get('T_centerline_max', 0.0):.2f} | **{knee.get('T_centerline_max', 0.0):.2f}** |\n")
        f.write(f"| **Tube Pressure Drop (bar)** | {conv.get('dP_tube', 0.0):.2f} | {conv_opt.get('dP_tube', 0.0):.2f} | {co.get('dP_tube', 0.0):.2f} | {ct.get('dP_tube', 0.0):.2f} | **{knee.get('dP_tube', 0.0):.2f}** |\n")
        f.write(f"| **Shell Pressure Drop (bar)** | N/A | N/A | {co.get('dP_shell', 0.0):.2f} | {ct.get('dP_shell', 0.0):.2f} | **{knee.get('dP_shell', 0.0):.2f}** |\n")
        f.write(f"| **Shell Exit Pressure (bar)** | N/A | N/A | {co.get('P_shell_out', 0.0):.2f} | {ct.get('P_shell_out', 0.0):.2f} | **{knee.get('P_shell_out', 0.0):.2f}** |\n")
        f.write(f"| **Bed-Lifting Ratio (dP_shell/P_bed)** | N/A | N/A | {co.get('bed_lifting_ratio', 0.0):.2f} | {ct.get('bed_lifting_ratio', 0.0):.2f} | **{knee.get('bed_lifting_ratio', 0.0):.2f}** |\n")
        f.write(f"| **Syngas Feed Rate (mol/s)** | {conv.get('F_exo_total_0', 0.640):.3f} | {conv_opt.get('F_exo_total_0', 0.640):.3f} | {co.get('F_exo_total_0', 0.640):.3f} | {ct.get('F_exo_total_0', 0.640):.3f} | **{knee.get('decision_variables', {}).get('F_exo_mol_s', 0.640):.3f}** |\n")
        f.write(f"| **Reaction Cooling Utility Required** | Boiling Water ({conv.get('Q_wall_total_MW', 0.0):.2f} MW) | Boiling Water ({conv_opt.get('Q_wall_total_MW', 0.0):.2f} MW) | **0.0 kW (Autothermal)** | **0.0 kW (Autothermal)** | **0.0 kW (Autothermal)** |\n")
