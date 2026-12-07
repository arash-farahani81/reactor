"""
Automated Physics and Numerical Verification Suite (T1-T7, T11, T13, T14).
Strict gates for:
- T1: Elemental mass balances (C, H, O, N, Ar <= 1e-9) on ALL modes (CMR, Co, Counter).
- T2: Independent stream enthalpy balances (closure <= 0.3%) on ALL modes (CMR, Co, Counter).
- T3: True equilibrium reactor limit test (ODEs with 50x catalyst activity at isothermal T, Q/K in [0.99, 1.01]).
- T4: Physical pressure (P_shell_out >= 1.10 bar on Co and Counter, T_centerline_max <= 535.0 K, 0 clamp activations).
- T5: Grid convergence (z_points=150 vs 600) on BOTH Co-Current and Counter-Current solvers.
- T6: Counter-Current Picard convergence on R_T, R_F, R_P, invariance across alpha in {0.45, 0.65}, and solve_bvp agreement.
- T7: Physical limiting cases (U -> 0, F_endo -> 0).
- T11: Local wall heat flux equality Q_wall,tube(z) == Q_wall,shell(z).
- T13: Exact van 't Hoff numerical derivative R T^2 d(ln K_p)/dT == ΔH_r(T) to <= 1e-8.
- T14: Equal-throughput optimization, thermal limits, and positive shell exit pressure.
- T15: Exact 3-to-2 Graaf stoichiometric projection, elemental & Hess's Law equivalence, and Graaf-mode solver C/H/O closure.
"""

import pytest
import numpy as np
import copy
import json
import os
from scipy.integrate import solve_ivp

from tcr.config import load_config, SolverConfig, CatalystBedConfig
from tcr.geometry import ReactorGeometry
from tcr.thermo import (
    R_GAS, calc_dH_rxn_meoh, calc_dH_rxn_rwgs, calc_dH_rxn_ch,
    calc_kp_dehydrogenation, calc_keq_meoh, calc_keq_rwgs,
    calc_cp_species, calc_enthalpy_species, MW
)
from tcr.kinetics import (
    kinetics_vbf_production, kinetics_ch_production, kinetics_graaf_benchmark
)
from tcr.transport import calc_U_tcr, calc_U_cmr, calc_ergun_dp
from tcr.solvers import (
    solve_conventional, solve_cocurrent, solve_countercurrent,
    cross_check_countercurrent_bvp
)
from tcr.metrics import (
    evaluate_run_metrics, check_element_balances, calc_stream_enthalpy_flow,
    ELEM_TUBE, ELEM_SHELL, SPECIES_TUBE, SPECIES_SHELL
)


@pytest.fixture(scope="module")
def cfg():
    return load_config("config.yaml")


@pytest.fixture(scope="module")
def geom(cfg):
    return ReactorGeometry(cfg.geometry)


def test_t1_element_balances(cfg, geom):
    """T1: Elemental mass balance closures C, H, O, N, Ar <= 1e-9 across all reactor modes."""
    # 1. Conventional Methanol Reactor (CMR)
    res_cmr = solve_conventional(
        geom, cfg.cat_tube, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        T_coolant=cfg.transport.T_coolant, kinetics_mode="production_vbf",
        use_dynamic_thiele=False
    )
    m_cmr = evaluate_run_metrics(res_cmr, geom, mode="conventional", is_conventional=True)
    for elem, err in m_cmr["elem_err_tube"].items():
        assert err <= 1e-9, f"CMR Tube {elem} balance error {err:.2e} exceeds 1e-9"

    # 2. TCR Co-Current
    res_co = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    m_co = evaluate_run_metrics(res_co, geom, mode="cocurrent", is_conventional=False)
    for elem, err in m_co["elem_err_tube"].items():
        assert err <= 1e-9, f"TCR-Co Tube {elem} balance error {err:.2e} exceeds 1e-9"
    for elem, err in m_co["elem_err_shell"].items():
        assert err <= 1e-9, f"TCR-Co Shell {elem} balance error {err:.2e} exceeds 1e-9"

    # 3. TCR Counter-Current
    res_ct, _ = solve_countercurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    m_ct = evaluate_run_metrics(res_ct, geom, mode="countercurrent", is_conventional=False)
    for elem, err in m_ct["elem_err_tube"].items():
        assert err <= 1e-9, f"TCR-Counter Tube {elem} balance error {err:.2e} exceeds 1e-9"
    for elem, err in m_ct["elem_err_shell"].items():
        assert err <= 1e-9, f"TCR-Counter Shell {elem} balance error {err:.2e} exceeds 1e-9"


def test_t2_stream_enthalpy_balance(cfg, geom):
    """T2: Independent stream enthalpy balance closure <= 0.3% across all reactor modes."""
    # 1. Conventional CMR
    res_cmr = solve_conventional(
        geom, cfg.cat_tube, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        T_coolant=cfg.transport.T_coolant, kinetics_mode="production_vbf",
        use_dynamic_thiele=False
    )
    m_cmr = evaluate_run_metrics(res_cmr, geom, mode="conventional", is_conventional=True)
    assert m_cmr["enthalpy_err_tube_pct"] <= 0.3, f"CMR Tube enthalpy closure {m_cmr['enthalpy_err_tube_pct']:.4f}% > 0.3%"

    # 2. TCR Co-Current
    res_co = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    m_co = evaluate_run_metrics(res_co, geom, mode="cocurrent", is_conventional=False)
    assert m_co["enthalpy_err_tube_pct"] <= 0.3, f"TCR-Co Tube enthalpy closure {m_co['enthalpy_err_tube_pct']:.4f}% > 0.3%"
    assert m_co["enthalpy_err_shell_pct"] <= 0.3, f"TCR-Co Shell enthalpy closure {m_co['enthalpy_err_shell_pct']:.4f}% > 0.3%"

    # 3. TCR Counter-Current
    res_ct, _ = solve_countercurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    m_ct = evaluate_run_metrics(res_ct, geom, mode="countercurrent", is_conventional=False)
    assert m_ct["enthalpy_err_tube_pct"] <= 0.3, f"TCR-Counter Tube enthalpy closure {m_ct['enthalpy_err_tube_pct']:.4f}% > 0.3%"
    assert m_ct["enthalpy_err_shell_pct"] <= 0.3, f"TCR-Counter Shell enthalpy closure {m_ct['enthalpy_err_shell_pct']:.4f}% > 0.3%"


def test_t3_equilibrium_limit(cfg, geom):
    """
    T3: True equilibrium reactor limit test.
    Integrates ODEs with 50x catalyst activity at isothermal T and asserts
    outlet reaction quotient Q_j / K_eq,j(T) in [0.99, 1.01].
    """
    T_iso = 500.0  # K

    # --- Part A: Cyclohexane Dehydrogenation on Shell Side ---
    P_shell = cfg.feed_shell.P0  # Pa
    P_shell_bar = P_shell / 1e5

    len_shell = len(cfg.feed_shell.y0)
    F0_shell = np.array(cfg.feed_shell.y0, dtype=float) * float(cfg.feed_shell.F_total0)

    def ode_shell_eq(z, F):
        F_safe = np.maximum(F, 1e-15)
        F_tot = np.sum(F_safe)
        y = F_safe / F_tot
        r_ch = kinetics_ch_production(T_iso, P_shell, y, 1.0) * 50.0
        dF = np.zeros(len_shell)
        dF[0] = - geom.A_shell * cfg.cat_shell.rho_b * r_ch
        dF[1] = geom.A_shell * cfg.cat_shell.rho_b * r_ch
        dF[2] = 3.0 * geom.A_shell * cfg.cat_shell.rho_b * r_ch
        if len_shell >= 4:
            dF[3] = 0.0
        return dF

    sol_shell = solve_ivp(ode_shell_eq, (0.0, geom.L), F0_shell, method='Radau', rtol=1e-8, atol=1e-10)
    F_out_shell = sol_shell.y[:, -1]
    y_out_shell = F_out_shell / np.sum(F_out_shell)
    p_ch = y_out_shell[0] * P_shell_bar
    p_b = y_out_shell[1] * P_shell_bar
    p_h2 = y_out_shell[2] * P_shell_bar
    Q_ch = (p_b * (p_h2 ** 3)) / max(p_ch, 1e-15)
    Kp_ch = calc_kp_dehydrogenation(T_iso, P=P_shell_bar, y=y_out_shell)  # bar^3 (real-gas or ideal per active EOS)
    ratio_ch = Q_ch / Kp_ch
    assert 0.99 <= ratio_ch <= 1.01, f"Shell dehydrogenation Q/Kp={ratio_ch:.4f} not in [0.99, 1.01]"

    # --- Part B: Methanol Synthesis and RWGS on Tube Side ---
    P_tube = cfg.feed_tube.P0  # Pa
    P_tube_bar = P_tube / 1e5

    F0_tube = np.array(cfg.feed_tube.y0, dtype=float) * float(cfg.feed_tube.F_total0)

    def ode_tube_eq(z, F):
        F_safe = np.maximum(F, 1e-15)
        F_tot = np.sum(F_safe)
        y = F_safe / F_tot
        r_meoh, r_rwgs = kinetics_vbf_production(T_iso, P_tube, y, 1.0)
        r_meoh *= 50.0
        r_rwgs *= 50.0
        dF = np.zeros(7)
        dF[0] = geom.A_tube * cfg.cat_tube.rho_b * (-3.0 * r_meoh - r_rwgs)
        dF[1] = geom.A_tube * cfg.cat_tube.rho_b * (-r_meoh - r_rwgs)
        dF[2] = geom.A_tube * cfg.cat_tube.rho_b * (r_rwgs)
        dF[3] = geom.A_tube * cfg.cat_tube.rho_b * (r_meoh)
        dF[4] = geom.A_tube * cfg.cat_tube.rho_b * (r_meoh + r_rwgs)
        return dF

    sol_tube = solve_ivp(ode_tube_eq, (0.0, geom.L), F0_tube, method='Radau', rtol=1e-8, atol=1e-10)
    F_out_tube = sol_tube.y[:, -1]
    y_out_tube = F_out_tube / np.sum(F_out_tube)
    p_tube = y_out_tube * P_tube_bar
    Q1 = (p_tube[3] * p_tube[4]) / (p_tube[1] * (p_tube[0] ** 3))
    Q2 = (p_tube[2] * p_tube[4]) / (p_tube[1] * p_tube[0])
    Keq1 = calc_keq_meoh(T_iso, P=P_tube_bar, y=y_out_tube)  # bar^-2 (real-gas or ideal per active EOS)
    Keq2 = calc_keq_rwgs(T_iso, P=P_tube_bar, y=y_out_tube)  # dimensionless
    ratio_1 = Q1 / Keq1
    ratio_2 = Q2 / Keq2
    assert 0.99 <= ratio_1 <= 1.01, f"Methanol Q1/Keq1={ratio_1:.4f} not in [0.99, 1.01]"
    assert 0.99 <= ratio_2 <= 1.01, f"RWGS Q2/Keq2={ratio_2:.4f} not in [0.99, 1.01]"

    # Temperature sensitivity of endothermic Kp
    assert calc_kp_dehydrogenation(550.0) > calc_kp_dehydrogenation(450.0), "Endothermic Kp must increase with T"


def test_t4_physical_pressure_and_clamps(cfg, geom):
    """
    T4: Physical validity:
    - Tube P > 10 bar everywhere
    - Shell P exits >= 1.10 bar across BOTH Co-Current and Counter-Current modes
    - Zero accepted clamp activations
    - For optimized cases: P_shell_out >= 1.10 bar and T_centerline_max <= 535.0 K
    """
    # 1. Co-Current
    res_co = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    P_exo_co = res_co.y[-2]
    P_endo_co = res_co.y[-1]
    assert np.all(P_exo_co > 1.0e6), "Co-current tube pressure must remain high (> 10 bar)"
    assert P_endo_co[-1] >= 1.10e5, f"Co-current shell exit pressure {P_endo_co[-1]/1e5:.2f} bar must be >= 1.10 bar"
    assert res_co.clamp_violations == 0, f"Co-current clamp violations must be 0, got {res_co.clamp_violations}"

    # 2. Counter-Current
    res_ct, _ = solve_countercurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    P_exo_ct = res_ct.y[-2]
    P_endo_ct = res_ct.y[-1]
    assert np.all(P_exo_ct > 1.0e6), "Counter-current tube pressure must remain high (> 10 bar)"
    assert P_endo_ct[0] >= 1.10e5, f"Counter-current shell exit pressure {P_endo_ct[0]/1e5:.2f} bar must be >= 1.10 bar"
    # Axial flow/pressure direction check: shell enters at z=L (-1) and exits at z=0 (0)
    assert P_endo_ct[-1] > P_endo_ct[0], "Counter-current shell pressure must decrease from z=L inlet to z=0 outlet"
    assert np.all(np.diff(P_endo_ct) >= -1e-6), "Counter-current shell dP/dz must be positive (flowing L -> 0)"
    assert res_ct.y[7, -1] >= res_ct.y[7, 0], "Counter-current CH flow must enter at z=L and decrease toward z=0"
    assert res_ct.y[8, 0] > res_ct.y[8, -1], "Counter-current benzene must accumulate toward z=0 exit"
    assert res_ct.clamp_violations == 0, f"Counter-current clamp violations must be 0, got {res_ct.clamp_violations}"

    # 3. Optimized cases from simulation_results.json
    if os.path.exists("simulation_results.json"):
        with open("simulation_results.json", "r", encoding="utf-8") as f:
            res_json = json.load(f)
        for opt_key in ["tcr_nsga2_optimum", "conventional_optimized"]:
            opt = res_json.get(opt_key)
            if opt:
                if "T_centerline_max" in opt:
                    assert opt["T_centerline_max"] <= 535.0 + 0.1, f"{opt_key} T_centerline_max ({opt['T_centerline_max']}) > 535.0 K"
                elif "T_max_exo" in opt:
                    assert opt["T_max_exo"] <= 535.0 + 0.1, f"{opt_key} T_max_exo ({opt['T_max_exo']}) > 535.0 K"
                if opt_key == "tcr_nsga2_optimum":
                    p_in = opt.get("decision_variables", {}).get("P_endo_0_bar", cfg.feed_shell.P0 / 1e5)
                    p_out = p_in - opt.get("dP_shell", 0.0)
                    assert p_out >= 1.10 - 1e-3, f"Optimized shell exit P {p_out:.2f} bar < 1.10 bar"


def test_t5_grid_convergence(cfg, geom):
    """T5: Grid convergence z_points=150 vs 600 on BOTH Co-Current and Counter-Current solvers."""
    sol_150 = copy.deepcopy(cfg.solver)
    sol_150.z_points = 150
    sol_600 = copy.deepcopy(cfg.solver)
    sol_600.z_points = 600

    # 1. Co-Current
    res_co_150 = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, sol_150,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    res_co_600 = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, sol_600,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    m_co_150 = evaluate_run_metrics(res_co_150, geom, mode="cocurrent")
    m_co_600 = evaluate_run_metrics(res_co_600, geom, mode="cocurrent")

    rel_diff_co = abs(m_co_600["yield_khademi_eq28"] - m_co_150["yield_khademi_eq28"]) / m_co_600["yield_khademi_eq28"]
    dT_co = abs(m_co_600["T_max_exo"] - m_co_150["T_max_exo"])
    assert rel_diff_co <= 0.001, f"Co-current grid convergence yield diff {rel_diff_co*100:.3f}% > 0.1%"
    assert dT_co <= 0.2, f"Co-current grid convergence peak T diff {dT_co:.3f} K > 0.2 K"

    # 2. Counter-Current
    res_ct_150, _ = solve_countercurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, sol_150,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    res_ct_600, _ = solve_countercurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, sol_600,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    m_ct_150 = evaluate_run_metrics(res_ct_150, geom, mode="countercurrent")
    m_ct_600 = evaluate_run_metrics(res_ct_600, geom, mode="countercurrent")

    rel_diff_ct = abs(m_ct_600["yield_khademi_eq28"] - m_ct_150["yield_khademi_eq28"]) / m_ct_600["yield_khademi_eq28"]
    dT_ct = abs(m_ct_600["T_max_exo"] - m_ct_150["T_max_exo"])
    assert rel_diff_ct <= 0.001, f"Counter-current grid convergence yield diff {rel_diff_ct*100:.3f}% > 0.1%"
    assert dT_ct <= 0.2, f"Counter-current grid convergence peak T diff {dT_ct:.3f} K > 0.2 K"


def test_t6_countercurrent_picard_convergence(cfg, geom):
    """
    T6: Counter-current Picard solver convergence on R_T, R_F, R_P,
    invariance across relaxation alpha in {0.45, 0.65}, and agreement with solve_bvp.
    """
    # 1. Convergence with alpha = 0.45
    sol_cfg1 = copy.deepcopy(cfg.solver)
    sol_cfg1.picard_alpha = 0.45
    res_p1, info1 = solve_countercurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, sol_cfg1,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    assert info1["converged"], "Picard solver must converge with alpha=0.45"
    if "final_res_T" in info1:
        assert info1["final_res_T"] < 1e-3, f"Picard R_T {info1['final_res_T']} must be < 1e-3 K"
    if "final_res_F" in info1:
        assert info1["final_res_F"] < 1e-5, f"Picard R_F {info1['final_res_F']} must be < 1e-5"
    if "final_res_P" in info1:
        assert info1["final_res_P"] < 1.0, f"Picard R_P {info1['final_res_P']} must be < 1.0 Pa"

    # 2. Convergence with alpha = 0.65
    sol_cfg2 = copy.deepcopy(cfg.solver)
    sol_cfg2.picard_alpha = 0.65
    res_p2, info2 = solve_countercurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, sol_cfg2,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    assert info2["converged"], "Picard solver must converge with alpha=0.65"
    if "final_res_T" in info2:
        assert info2["final_res_T"] < 1e-3, f"Picard R_T {info2['final_res_T']} must be < 1e-3 K"
    if "final_res_F" in info2:
        assert info2["final_res_F"] < 1e-5, f"Picard R_F {info2['final_res_F']} must be < 1e-5"
    if "final_res_P" in info2:
        assert info2["final_res_P"] < 1.0, f"Picard R_P {info2['final_res_P']} must be < 1.0 Pa"

    # 3. Relaxation invariance
    len_endo = res_p1.y.shape[0] - 11
    idx_T_exo = 7 + len_endo
    T_exit_diff = abs(res_p1.y[idx_T_exo, -1] - res_p2.y[idx_T_exo, -1])
    assert T_exit_diff < 0.1, f"Relaxation invariance check failed: T_exit diff = {T_exit_diff:.4f} K >= 0.1 K"

    # 4. Collocation cross-check with scipy.integrate.solve_bvp
    cross = cross_check_countercurrent_bvp(
        res_p2, geom, cfg.cat_tube, cfg.cat_shell, cfg.transport,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", max_rel_dev_tol=0.01, assert_pass=True,
        use_dynamic_thiele=False
    )
    assert cross["passed"], f"BVP collocation cross-check failed: max relative deviation {cross['max_rel_dev_pct']:.4f}%"


def test_t7_physical_limiting_cases(cfg, geom):
    """T7: Physical limiting cases: U -> 0 and F_endo -> 0 both yield uncoupled adiabatic tube streams."""
    geom_adiabatic = copy.deepcopy(geom)
    geom_adiabatic.Kw = 1e-12

    res_zero = solve_cocurrent(
        geom_adiabatic, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    m_zero = evaluate_run_metrics(res_zero, geom_adiabatic, mode="cocurrent")
    assert abs(m_zero["Q_wall_total_MW"]) < 1e-4, f"Q_wall_total_MW should be ~0 with Kw->0, got {m_zero['Q_wall_total_MW']} MW"

    # F_endo -> 0 limiting case: negligible shell thermal capacity flow -> converges to adiabatic tube
    res_tiny_shell = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, 1e-5,
        kinetics_mode="production_vbf", use_dynamic_thiele=False, isobaric_shell=True
    )
    assert res_tiny_shell.success
    n_sh = len(cfg.feed_shell.y0)
    F_e_tiny = res_tiny_shell.y[0:7, :]
    T_e_tiny = res_tiny_shell.y[7 + n_sh, :]
    y_net_tiny = (float(F_e_tiny[3, -1]) - float(F_e_tiny[3, 0])) / max(float(F_e_tiny[1, 0] + F_e_tiny[2, 0]), 1e-15) * 100.0
    dH_tube_tiny_MW = (
        calc_stream_enthalpy_flow(F_e_tiny[:, -1], SPECIES_TUBE, float(T_e_tiny[-1]), use_real_gas_eos=False)
        - calc_stream_enthalpy_flow(F_e_tiny[:, 0], SPECIES_TUBE, float(T_e_tiny[0]), use_real_gas_eos=False)
    ) * geom.N_tubes / 1e6
    assert abs(dH_tube_tiny_MW) < 5e-3, (
        f"Expected near-zero plant wall enthalpy exchange as F_endo -> 0, got {dH_tube_tiny_MW:.5f} MW"
    )
    assert abs(y_net_tiny - m_zero["yield_net_COx"]) < 0.05, (
        f"F_endo -> 0 yield ({y_net_tiny:.3f}%) should match Kw -> 0 adiabatic tube ({m_zero['yield_net_COx']:.3f}%)"
    )
    assert abs(float(T_e_tiny[-1]) - float(res_zero.y[7 + n_sh, -1])) < 0.1, (
        "F_endo -> 0 exit tube temperature should converge to Kw -> 0 adiabatic limit"
    )


def test_t11_local_wall_heat_flux_equality(cfg, geom):
    """T11: Local wall heat flux equality Q_wall,tube(z) == -Q_wall,shell(z) and U*a_H*dT across the axial grid."""
    res_co = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    m_co = evaluate_run_metrics(res_co, geom, mode="cocurrent")
    assert np.isfinite(m_co["Q_wall_total_MW"]), "Q_wall_total_MW must be finite"
    assert m_co["Q_wall_total_MW"] > 0.0, "Q_wall_total_MW must be positive (tube hotter than shell)"
    assert np.max(np.abs(res_co.Q_wall_tube_arr + res_co.Q_wall_shell_arr)) <= 1e-10, "Local wall heat flux conservation violated"
    # Verify local Q_wall_tube(z) matches U(z) * a_H * (T_exo(z) - T_endo(z)) across the axial grid
    len_endo = res_co.y.shape[0] - 11
    for k in range(0, res_co.y.shape[1], 25):
        F_e = res_co.y[0:7, k]
        F_s = res_co.y[7:7+len_endo, k]
        T_e = float(res_co.y[7+len_endo, k])
        T_s = float(res_co.y[8+len_endo, k])
        P_e = float(res_co.y[9+len_endo, k])
        P_s = float(res_co.y[10+len_endo, k])
        U_loc = calc_U_tcr(T_e, P_e, F_e, SPECIES_TUBE, T_s, P_s, F_s, SPECIES_SHELL[:len_endo], geom, cfg.cat_tube, cfg.cat_shell, cfg.transport)
        q_expected_wall = U_loc * geom.a_H * (T_e - T_s)
        assert abs(float(res_co.Q_wall_tube_arr[k]) + q_expected_wall) <= 1e-4, f"Local Q_wall_tube mismatch at node {k}"
        assert abs(float(res_co.Q_wall_shell_arr[k]) - q_expected_wall) <= 1e-4, f"Local Q_wall_shell mismatch at node {k}"


def test_t13_van_t_hoff_exact_derivative():
    """T13: Verify exact van 't Hoff numerical derivative R T^2 d(ln K_p)/dT == ΔH_r(T) to <= 1e-8."""
    reactions = [
        ("CH Dehydrogenation", calc_kp_dehydrogenation, calc_dH_rxn_ch),
        ("MeOH Synthesis", calc_keq_meoh, calc_dH_rxn_meoh),
        ("RWGS", calc_keq_rwgs, calc_dH_rxn_rwgs),
    ]
    test_temperatures = [350.0, 400.0, 450.0, 500.0, 520.0, 550.0, 600.0, 650.0]
    h = 1e-4  # K

    for name, kp_fn, dh_fn in reactions:
        for T in test_temperatures:
            ln_K_plus = np.log(kp_fn(T + h))
            ln_K_minus = np.log(kp_fn(T - h))
            dlnK_dT_num = (ln_K_plus - ln_K_minus) / (2.0 * h)
            dH_num = R_GAS * (T ** 2) * dlnK_dT_num
            dH_exact = dh_fn(T)
            rel_err = abs(dH_num - dH_exact) / abs(dH_exact)
            assert rel_err <= 1e-8, (
                f"{name} at {T} K: numerical van 't Hoff derivative error {rel_err:.3e} exceeds 1e-8 "
                f"(dH_num={dH_num:.6f}, dH_exact={dH_exact:.6f})"
            )


def test_t14_equal_throughput_optimization_and_pressure(cfg):
    """T14: Verifies equal-throughput optimization rule, thermal limits, and positive pressure."""
    if not os.path.exists("simulation_results.json"):
        pytest.skip("simulation_results.json not generated yet")

    with open("simulation_results.json", "r", encoding="utf-8") as f:
        res = json.load(f)

    knee = res.get("tcr_nsga2_optimum")
    assert knee is not None, "tcr_nsga2_optimum must exist in simulation_results.json"
    vars_opt = knee.get("decision_variables", {})

    # 1. Equal syngas feed rate
    F_exo_opt = vars_opt.get("F_exo_mol_s")
    assert F_exo_opt is not None, "F_exo_mol_s must be documented in decision_variables"
    assert abs(F_exo_opt - cfg.feed_tube.F_total0) < 1e-6, f"F_exo_opt ({F_exo_opt}) must match baseline ({cfg.feed_tube.F_total0})"

    # 2. Temperature safety
    assert knee["T_max_exo"] <= cfg.optimization.T_max_limit + 0.1, f"T_max ({knee['T_max_exo']}) must satisfy sintering limit ({cfg.optimization.T_max_limit})"
    if "T_centerline_max" in knee:
        assert knee["T_centerline_max"] <= 535.0 + 0.1, f"T_centerline_max ({knee['T_centerline_max']}) exceeds 535.0 K"

    # 3. Positive shell outlet pressure
    P_in = vars_opt.get("P_endo_0_bar", cfg.feed_shell.P0 / 1e5)
    P_out = P_in - knee["dP_shell"]
    assert P_out >= 1.10 - 1e-3, f"Shell exit pressure {P_out:.2f} bar must be >= 1.10 bar"

    # 4. Rigorous performance: must achieve high production without feed throttling
    assert knee["daily_meoh_ton"] >= 200.0, f"Daily methanol output {knee['daily_meoh_ton']:.2f} t/d must be >= 200.0 t/d under full feed"


def test_t15_graaf_stoichiometry(cfg, geom):
    """
    T15: Verify exact 3-to-2 Graaf et al. (1988) stoichiometric projection:
      r1: CO  + 2 H2 <-> CH3OH
      r2: CO2 +   H2 <-> CO + H2O   (RWGS)
      r3: CO2 + 3 H2 <-> CH3OH + H2O
    Mapped onto the 2-reaction independent VBF stoichiometric basis via:
      r_meoh = r1 + r3,  r_rwgs = r2 - r1
    Verifies:
      1. Finite non-trivial (r1, r2, r3) from kinetics_graaf_benchmark at T = 503.15 K.
      2. Exact 3-to-2 species production rate equivalence (< 1e-14) for all 5 reacting species.
      3. Exact C, H, O elemental conservation (< 1e-14).
      4. Exact Hess's Law enthalpy release equivalence (< 1e-10 * (1 + |r_meoh * dH_meoh|)).
      5. Fast Graaf-mode solve_conventional run achieving C, H, O mass balance closures < 1e-12.
    """
    T_test = 503.15  # K
    P_test = float(cfg.feed_tube.P0)  # Pa
    y_test = np.array(cfg.feed_tube.y0, dtype=float)

    # 1. Evaluate 3-reaction Graaf benchmark kinetics
    r1, r2, r3 = kinetics_graaf_benchmark(T_test, P_test, y_test, eta_exo=1.0)
    assert np.isfinite(r1) and np.isfinite(r2) and np.isfinite(r3), (
        f"kinetics_graaf_benchmark returned non-finite rates: {(r1, r2, r3)}"
    )
    assert (abs(r1) + abs(r2) + abs(r3)) > 0.0, "Graaf benchmark rates must be non-zero at 503.15 K"

    # 2. Exact 3-to-2 stoichiometric projection equivalence across all 5 reacting species
    # Direct 3-reaction formation rates [H2, CO2, CO, CH3OH, H2O]
    R_3rxn = {
        "H2":    -2.0 * r1 - 1.0 * r2 - 3.0 * r3,
        "CO2":    0.0 * r1 - 1.0 * r2 - 1.0 * r3,
        "CO":    -1.0 * r1 + 1.0 * r2 + 0.0 * r3,
        "CH3OH":  1.0 * r1 + 0.0 * r2 + 1.0 * r3,
        "H2O":    0.0 * r1 + 1.0 * r2 + 1.0 * r3,
    }

    r_meoh = r1 + r3
    r_rwgs = r2 - r1
    R_2rxn = {
        "H2":    -3.0 * r_meoh - 1.0 * r_rwgs,
        "CO2":   -1.0 * r_meoh - 1.0 * r_rwgs,
        "CO":     1.0 * r_rwgs,
        "CH3OH":  1.0 * r_meoh,
        "H2O":    1.0 * r_meoh + 1.0 * r_rwgs,
    }

    for sp in ("H2", "CO2", "CO", "CH3OH", "H2O"):
        diff = abs(R_3rxn[sp] - R_2rxn[sp])
        assert diff < 1e-14, f"3-to-2 stoichiometry mismatch for {sp}: |{R_3rxn[sp]} - {R_2rxn[sp]}| = {diff:.3e}"

    # 3. Exact C, H, O elemental conservation (< 1e-14)
    c_bal = R_2rxn["CO2"] + R_2rxn["CO"] + R_2rxn["CH3OH"]
    h_bal = 2.0 * R_2rxn["H2"] + 4.0 * R_2rxn["CH3OH"] + 2.0 * R_2rxn["H2O"]
    o_bal = 2.0 * R_2rxn["CO2"] + R_2rxn["CO"] + R_2rxn["CH3OH"] + R_2rxn["H2O"]
    assert abs(c_bal) < 1e-14, f"Carbon conservation violation: {c_bal:.3e}"
    assert abs(h_bal) < 1e-14, f"Hydrogen conservation violation: {h_bal:.3e}"
    assert abs(o_bal) < 1e-14, f"Oxygen conservation violation: {o_bal:.3e}"

    # 4. Exact Hess's Law enthalpy equivalence using independent species enthalpies
    H_H2 = calc_enthalpy_species("H2", T_test)
    H_CO2 = calc_enthalpy_species("CO2", T_test)
    H_CO = calc_enthalpy_species("CO", T_test)
    H_CH3OH = calc_enthalpy_species("CH3OH", T_test)
    H_H2O = calc_enthalpy_species("H2O", T_test)

    dH_1_direct = H_CH3OH - H_CO - 2.0 * H_H2
    dH_2_direct = H_CO + H_H2O - H_CO2 - H_H2
    dH_3_direct = H_CH3OH + H_H2O - H_CO2 - 3.0 * H_H2

    dH_meoh = calc_dH_rxn_meoh(T_test)
    dH_rwgs = calc_dH_rxn_rwgs(T_test)

    q_rxn_3 = -(dH_1_direct * r1 + dH_2_direct * r2 + dH_3_direct * r3)
    q_rxn_2 = -(dH_meoh * r_meoh + dH_rwgs * r_rwgs)
    hess_tol = 1e-10 * (1.0 + abs(r_meoh * dH_meoh))
    assert abs(q_rxn_3 - q_rxn_2) < hess_tol, (
        f"Hess's Law enthalpy mismatch: |{q_rxn_3:.6e} - {q_rxn_2:.6e}| = {abs(q_rxn_3 - q_rxn_2):.3e} >= {hess_tol:.3e}"
    )

    # 5. Fast Graaf-mode solve_conventional run verifying C, H, O mass balance closures < 1e-12
    sol_fast = copy.deepcopy(cfg.solver)
    sol_fast.z_points = 80
    sol_fast.rtol = 1e-10
    sol_fast.atol = 1e-13
    cat_graaf = copy.deepcopy(cfg.cat_tube)
    cat_graaf.eta = 1.0

    sol_cmr_graaf = solve_conventional(
        geom, cat_graaf, cfg.transport, sol_fast,
        cfg.feed_tube.y0, T_test, P_test, cfg.feed_tube.F_total0,
        T_coolant=515.0, kinetics_mode="benchmark_graaf",
        use_dynamic_thiele=False
    )
    F_in = sol_cmr_graaf.y[0:7, 0]
    F_out = sol_cmr_graaf.y[0:7, -1]
    elem_err = check_element_balances(F_in, F_out, ELEM_TUBE)
    for elem in ("C", "H", "O"):
        assert elem_err[elem] < 1e-12, f"Graaf-mode CMR {elem} balance error {elem_err[elem]:.3e} >= 1e-12"


def test_t16_pr_eos_fugacity(cfg):
    """
    T16: Verify PR-EOS K_phi1 in (0.70, 0.88) at 530 K, 76.98 bar and that
    full_fugacity_vbf=True produces a distinct non-zero rate vs. ideal & K_phi-only modes.
    """
    from tcr.thermo import (
        calc_fugacity_coefficients_pr, set_use_real_gas_eos, get_use_real_gas_eos,
        SPECIES_TUBE as THERMO_TUBE_SP,
    )

    phi_map = calc_fugacity_coefficients_pr(530.0, 76.98, cfg.feed_tube.y0, species_list=THERMO_TUBE_SP)
    k_phi1 = phi_map["CH3OH"] * phi_map["H2O"] / (phi_map["CO2"] * (phi_map["H2"] ** 3))
    assert 0.70 < k_phi1 < 0.88, f"Expected K_phi1 in (0.70, 0.88) at 530 K, 76.98 bar, got {k_phi1:.4f}"

    orig_eos = get_use_real_gas_eos()
    try:
        set_use_real_gas_eos(False)
        r_ideal = kinetics_vbf_production(530.0, 76.98e5, cfg.feed_tube.y0, 0.35, full_fugacity_vbf=False)
        set_use_real_gas_eos(True)
        r_kphi = kinetics_vbf_production(530.0, 76.98e5, cfg.feed_tube.y0, 0.35, full_fugacity_vbf=False)
        r_full = kinetics_vbf_production(530.0, 76.98e5, cfg.feed_tube.y0, 0.35, full_fugacity_vbf=True)
        assert r_full[0] > 0.0 and np.isfinite(r_full[0]) and np.isfinite(r_full[1])
        assert r_full[0] != r_ideal[0] and r_full[0] != r_kphi[0]
    finally:
        set_use_real_gas_eos(orig_eos)


def test_t17_transport_and_asme(cfg, geom):
    """
    T17: Verify Bauer-Schluender Pe_hr == 11.9432 (tube), Dixon Biot radial factor,
    Wassiljewa shell conductivity, and SA-213 T22 thick-wall Lame hoop stress (76.16 MPa, S_allow=123 MPa).
    """
    from tcr.transport import calc_pe_hr_bauer_schlunder, calc_ker, calc_hw_tube, calc_kg_endo_wassiljewa
    from tcr.metrics import calc_mechanical_hoop_stress

    pe_tube = calc_pe_hr_bauer_schlunder(cfg.cat_tube.dp, geom.D_in)
    assert abs(pe_tube - 11.9432) < 1e-3, f"Expected Pe_hr=11.9432, got {pe_tube:.6f}"
    k_er_val = calc_ker(1200.0, 0.45, 0.12, dp=cfg.cat_tube.dp, D=geom.D_in)
    assert abs(k_er_val - (0.22 + 1200.0 * 0.45 / pe_tube * 0.12)) < 1e-9

    hw_det = calc_hw_tube(
        503.15, 76.98e5, cfg.feed_tube.y0 * 0.64, SPECIES_TUBE,
        geom, cfg.cat_tube, cfg.transport, return_details=True
    )
    assert abs(hw_det["Pe_hr"] - pe_tube) < 1e-6
    expected_dixon = 6.0 * (hw_det["Bi"] + 4.0) / (hw_det["Bi"] + 3.0)
    assert abs(hw_det["dixon_factor"] - expected_dixon) < 1e-9

    kg_shell = calc_kg_endo_wassiljewa(500.0, np.array([0.85, 0.05, 0.10, 0.0]), SPECIES_SHELL)
    assert np.isfinite(kg_shell) and kg_shell > 0.01

    # 75.98 bar delta_P -> 7.598 MPa * 10.025 = 76.17 MPa (SA-213 T22 S_allow = 123.0 MPa)
    hoop = calc_mechanical_hoop_stress(geom, 76.99325e5, 1.01325e5)
    assert abs(hoop["S_allow_MPa"] - 123.0) < 1e-6
    assert "SA-213 T22" in hoop["material"]
    assert abs(hoop["sigma_theta_inner_MPa"] - 76.16995) < 0.05


def test_t18_nist_ch_entropy():
    """
    T18: Verify NIST S_298 DELTA_S_R_298['ch'] == 362.96 J/(mol*K) and Kp_ch(500 K) == 5.749e-3 bar^3
    using NIST-aligned C6H12 and C6H6 Cp(T) polynomials.
    """
    from tcr.thermo import DELTA_S_R_298, calc_kp

    assert abs(DELTA_S_R_298["ch"] - 362.96) < 0.05
    kp_500 = calc_kp("ch", 500.0)
    assert abs(kp_500 - 5.749e-3) / 5.749e-3 < 0.01


def test_t19_second_law_radial_sign(cfg, geom):
    """
    T19: Enforce Second-Law Fourier sign in radial parabolic temperature profiles.
    - q_vol > 0 (cooling): T_cl > T_mean
    - q_vol < 0 (heating): T_cl < T_mean
    - solve_conventional with T_exo_0 = 503.15 K < T_coolant = 515.0 K:
      inlet heating has Q_wall_arr[0] < 0 and T_centerline_arr[0] < T_exo[0],
      while downstream cooling has Q_wall_arr[i] > 0 and T_centerline_arr[i] > T_exo[i].
    """
    from tcr.metrics import calc_centerline_temp

    T_mean = 505.0
    R_in = geom.R_in
    k_er = 8.5

    T_cl_cool = calc_centerline_temp(T_mean, +2.0e5, R_in, k_er)
    T_cl_heat = calc_centerline_temp(T_mean, -2.0e5, R_in, k_er)
    assert T_cl_cool > T_mean, f"Expected T_cl > T_mean under cooling, got {T_cl_cool} <= {T_mean}"
    assert T_cl_heat < T_mean, f"Expected T_cl < T_mean under heating, got {T_cl_heat} >= {T_mean}"
    assert abs((T_cl_cool - T_mean) + (T_cl_heat - T_mean)) < 1e-12

    sol = solve_conventional(
        geom, cfg.cat_tube, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, 503.15, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        T_coolant=515.0, kinetics_mode="production_vbf", use_dynamic_thiele=False
    )
    assert sol.success
    assert sol.Q_wall_arr[0] < 0.0, f"Expected inlet heating Q_wall_arr[0] < 0, got {sol.Q_wall_arr[0]}"
    assert sol.T_centerline_arr[0] < sol.y[7, 0], (
        f"Second-Law violation at inlet heating: T_cl={sol.T_centerline_arr[0]:.4f} K >= T_mean={sol.y[7, 0]:.4f} K"
    )

    cool_idx = np.where(sol.Q_wall_arr > 0.0)[0]
    assert len(cool_idx) > 0, "Expected exothermic cooling zone where Q_wall_arr > 0"
    for i in cool_idx:
        assert sol.T_centerline_arr[i] > sol.y[7, i], (
            f"Second-Law violation in cooling zone idx={i}: T_cl={sol.T_centerline_arr[i]:.4f} K <= T_mean={sol.y[7, i]:.4f} K"
        )

    m = evaluate_run_metrics(
        sol, geom, mode="conventional", is_conventional=True,
        cat_tube=cfg.cat_tube, trans=cfg.transport, rho_b_shell=cfg.cat_shell.rho_b
    )
    assert "T_radial_max" in m and m["T_radial_max"] >= m["T_centerline_max"]


def test_t20_geometry_ssot_and_annular_conduction(cfg, geom):
    """
    T20: Verify single-source geometry parity (GeometryConfig.A_shell == ReactorGeometry.A_shell),
    consistent updates when D_shell_eff changes, exact annular conduction length L_eff_0,
    and calc_hw_shell using Dh_shell_annular + Wilke viscosity.
    """
    from tcr.config import GeometryConfig
    from tcr.transport import calc_hw_shell, calc_shell_mu_wilke, calc_pe_hr_bauer_schlunder

    rel_diff = abs(cfg.geometry.A_shell - geom.A_shell) / geom.A_shell
    assert rel_diff < 1e-12, f"A_shell mismatch: rel_diff={rel_diff}"
    assert abs(geom.Dh_shell_annular - (geom.D_shell_eff - geom.D_out)) < 1e-12
    assert abs(geom.Dh_shell_annular - 0.016) < 1e-12

    # Updating D_shell_eff must update p_t, A_shell, Dh_shell_unit_cell, Dh_shell_annular, D_shell_vessel consistently
    g_mod_cfg = GeometryConfig(
        N_tubes=cfg.geometry.N_tubes,
        D_in=cfg.geometry.D_in,
        D_out=cfg.geometry.D_out,
        L=cfg.geometry.L,
        Kw=cfg.geometry.Kw,
        D_shell_eff=0.064,
    )
    g_mod = ReactorGeometry(g_mod_cfg)
    tri_factor = np.sqrt(2.0 * np.sqrt(3.0) / np.pi)
    expected_pt = 0.064 / tri_factor
    expected_Ashell = (np.pi / 4.0) * (0.064**2 - cfg.geometry.D_out**2)
    assert abs(g_mod_cfg.p_t - expected_pt) < 1e-12
    assert abs(g_mod.p_pitch - expected_pt) < 1e-12
    assert abs(g_mod_cfg.A_shell - expected_Ashell) < 1e-12
    assert abs(g_mod.A_shell - expected_Ashell) < 1e-12
    assert abs(g_mod.Dh_shell_annular - (0.064 - cfg.geometry.D_out)) < 1e-12
    assert g_mod.D_shell_vessel > geom.D_shell_vessel

    # Verify Wilke mixture viscosity for 90% Ar at 423 K (~2.4-2.9e-5 Pa*s, NOT constant 1.2e-5)
    y_ar90 = np.array([0.095, 0.005, 0.0, 0.90])
    mu_ar90 = calc_shell_mu_wilke(423.0, y_ar90, SPECIES_SHELL)
    assert 2.4e-5 <= mu_ar90 <= 2.95e-5, f"Unexpected Wilke viscosity for 90% Ar at 423 K: {mu_ar90}"

    # Verify calc_hw_shell uses Dh_shell_annular, Wilke viscosity, and exact L_eff_0 = 2.6368e-3 m (< 1e-5)
    det = calc_hw_shell(
        423.0, 1.01325e5, y_ar90 * 0.50, SPECIES_SHELL,
        geom, cfg.cat_shell, cfg.transport, return_details=True
    )
    expected_pe_ann = calc_pe_hr_bauer_schlunder(cfg.cat_shell.dp, geom.Dh_shell_annular)
    assert abs(det["Pe_hr"] - expected_pe_ann) < 1e-9
    assert abs(det["mu_endo"] - mu_ar90) < 1e-12
    assert abs(det["L_eff_0"] - 2.6368e-3) < 1e-5, f"Expected L_eff_0 ~ 2.6368e-3, got {det['L_eff_0']}"
    assert det["L_eff_ann"] > det["L_eff_0"]


def test_t21_pr_eos_stability_and_departures():
    """
    T21: Verify PR EOS zero/empty guards, Gibbs-minimizing cubic root selection,
    exact PR departure enthalpy/Cp & Euler identity, Mason-Saxena 1.065 factor,
    and strict unknown-species error in Wassiljewa shell conductivity.
    """
    from tcr.thermo import (
        calc_pr_eos, _solve_cubic_pr, _pr_residual_gibbs_dimless,
        calc_pr_departure_thermo
    )
    from tcr.transport import calc_kg_endo_wassiljewa, SHELL_TRANSPORT_PROPS

    y_tube = np.array([0.50, 0.22, 0.20, 0.02, 0.02, 0.02, 0.02])
    # P <= 0 and zero-sum y guards
    Z0, phi0 = calc_pr_eos(520.0, 0.0, y_tube, SPECIES_TUBE)
    assert Z0 == 1.0
    assert all(abs(v - 1.0) < 1e-12 for v in phi0.values())

    Z_empty, phi_empty = calc_pr_eos(520.0, 76.98e5, np.zeros(len(SPECIES_TUBE)), SPECIES_TUBE, P_unit="Pa")
    assert Z_empty == 1.0
    assert all(abs(v - 1.0) < 1e-12 for v in phi_empty.values())

    # Gibbs-minimizing root selection when 3 real roots > B exist:
    # (a) vapor-stable point (A=0.15, B=0.02) picks upper vapor root 0.8565
    # (b) liquid-stable point (A=0.22, B=0.02) picks lower Gibbs-stable root 0.0259
    for A_sub, B_sub, exp_low in [(0.15, 0.02, False), (0.22, 0.02, True)]:
        Z_stable = _solve_cubic_pr(A_sub, B_sub, phase='gas')
        c2 = -(1.0 - B_sub)
        c1 = A_sub - 2.0 * B_sub - 3.0 * B_sub**2
        c0 = -(A_sub * B_sub - B_sub**2 - B_sub**3)
        roots = np.roots([1.0, c2, c1, c0])
        real_pos = sorted([float(r.real) for r in roots if abs(r.imag) < 1e-9 and r.real > B_sub])
        assert len(real_pos) == 3
        g_vals = [_pr_residual_gibbs_dimless(z, A_sub, B_sub) for z in real_pos]
        assert abs(_pr_residual_gibbs_dimless(Z_stable, A_sub, B_sub) - min(g_vals)) < 1e-12
        if exp_low:
            assert abs(Z_stable - real_pos[0]) < 1e-9
        else:
            assert abs(Z_stable - real_pos[-1]) < 1e-9

    # Exact PR departure enthalpy, Cp_dep, and Euler identity at 520 K, 76.98 bar
    H_dep, Cp_dep, H_bar_dep, Z_hi, phi_hi = calc_pr_departure_thermo(520.0, 76.98e5, y_tube, SPECIES_TUBE)
    assert abs(Cp_dep) > 0.1
    assert np.isfinite(H_dep) and H_dep < 0.0
    euler_rhs = float(np.sum(y_tube * H_bar_dep))
    assert abs(H_dep - euler_rhs) < 1e-6 * (1.0 + abs(H_dep))
    assert set(phi_hi.keys()).issuperset(set(SPECIES_TUBE)) and abs(Z_hi - 1.0) > 1e-3

    # Verify Mason-Saxena 1.065 factor active in calc_kg_endo_wassiljewa & unknown species error
    y_bin = [0.5, 0.5]
    sp_bin = ["C6H12", "H2"]
    k_ms = calc_kg_endo_wassiljewa(500.0, y_bin, sp_bin)
    # Manually compute without 1.065 factor to confirm difference
    p1, p2 = SHELL_TRANSPORT_PROPS["C6H12"], SHELL_TRANSPORT_PROPS["H2"]
    phi_12_no1065 = ((1.0 + np.sqrt(p1["mu500"] / p2["mu500"]) * (p2["mw"] / p1["mw"])**0.25)**2) / np.sqrt(8.0 * (1.0 + p1["mw"] / p2["mw"]))
    phi_21_no1065 = ((1.0 + np.sqrt(p2["mu500"] / p1["mu500"]) * (p1["mw"] / p2["mw"])**0.25)**2) / np.sqrt(8.0 * (1.0 + p2["mw"] / p1["mw"]))
    k_no1065 = 0.5 * p1["k500"] / (0.5 + 0.5 * phi_12_no1065) + 0.5 * p2["k500"] / (0.5 * phi_21_no1065 + 0.5)
    assert k_ms < k_no1065 and abs(k_ms - k_no1065) / k_no1065 > 0.02

    with pytest.raises((ValueError, KeyError)):
        calc_kg_endo_wassiljewa(500.0, [0.5, 0.5], ["C6H12", "UNKNOWN_SPECIES"])


def test_t22_nist_cp_c6_kirchhoff():
    """
    T22: Verify refitted C6H12 and C6H6 ideal-gas Cp polynomials match NIST WebBook anchors
    within < 0.5% across 298.15-600 K, and exact Kirchhoff consistency across 300-650 K.
    """
    from tcr.thermo import calc_kp

    nist_c6h12 = {298.15: 106.3, 400.0: 149.9, 500.0: 189.9, 600.0: 225.2}
    nist_c6h6 = {298.15: 82.4, 400.0: 112.0, 500.0: 137.2, 600.0: 158.4}
    for T_ref, cp_nist in nist_c6h12.items():
        rel_err = abs(calc_cp_species("C6H12", T_ref) - cp_nist) / cp_nist
        assert rel_err < 0.005, f"C6H12 Cp({T_ref}) rel_err={rel_err:.4%}"
    for T_ref, cp_nist in nist_c6h6.items():
        rel_err = abs(calc_cp_species("C6H6", T_ref) - cp_nist) / cp_nist
        assert rel_err < 0.005, f"C6H6 Cp({T_ref}) rel_err={rel_err:.4%}"

    # Exact Kirchhoff differential identity and 4th-order numerical van 't Hoff check across 300-650 K
    from tcr.thermo import calc_ln_kp, DELTA_CP_COEFFS

    dT = 0.1
    for rxn, dh_fn in [
        ("meoh", calc_dH_rxn_meoh),
        ("rwgs", calc_dH_rxn_rwgs),
        ("ch", calc_dH_rxn_ch),
    ]:
        dc = DELTA_CP_COEFFS[rxn]
        for T_val in np.linspace(300.0, 650.0, 15):
            # 1. Exact Kirchhoff check on ln Kp(T) (4th-order Richardson stencil)
            f_p1 = calc_ln_kp(rxn, T_val + dT)
            f_m1 = calc_ln_kp(rxn, T_val - dT)
            f_p2 = calc_ln_kp(rxn, T_val + 2.0 * dT)
            f_m2 = calc_ln_kp(rxn, T_val - 2.0 * dT)
            dlnK_dT = (-f_p2 + 8.0 * f_p1 - 8.0 * f_m1 + f_m2) / (12.0 * dT)
            lhs = R_GAS * (T_val ** 2) * dlnK_dT
            rhs = dh_fn(T_val)
            rel_err = abs(lhs - rhs) / max(1.0, abs(rhs))
            assert rel_err < 1e-11, (
                f"Kirchhoff FD mismatch for {rxn} at {T_val} K: rel_err={rel_err:.3e}"
            )
            # 2. Exact analytical Kirchhoff consistency: dHr(T) integrated from DELTA_CP_COEFFS
            # matches Delta Cp_r(T) and R*T^2 * (-d(dG/(RT))/dT) analytically
            dcpr = dc[0] + dc[1] * T_val + dc[2] * (T_val ** 2) + dc[3] * (T_val ** 3)
            dh_prime = (dh_fn(T_val + 1e-4) - dh_fn(T_val - 1e-4)) / 2e-4
            assert abs(dh_prime - dcpr) < 1e-7 * max(1.0, abs(dcpr))


def test_t23_kinetics_edge_cases_and_reversibility(cfg):
    """
    T23: Verify zero-H2 cyclohexane boundary (no spurious benzene hydrogenation),
    microscopic reversibility across y_CH in [1e-7, 0.5], finite Graaf rates at y_H2=y_H2O=0,
    and Graaf benchmark dispatch in calc_thiele_tube (Phi < 2.5).
    """
    from tcr.kinetics import (
        kinetics_ch_production, kinetics_itoh_benchmark,
        kinetics_graaf_benchmark, calc_thiele_tube, calc_thiele_shell
    )
    from tcr.thermo import calc_kp_dehydrogenation

    # 1. Zero-H2 boundary: y_H2=0, y_B>0, y_CH=0 -> strictly r_ch == 0.0
    y_no_h2 = np.array([0.0, 0.5, 0.0, 0.5])
    assert kinetics_ch_production(500.0, 2.5e5, y_no_h2, eta_endo=1.0, use_real_gas_eos=False) == 0.0
    assert kinetics_itoh_benchmark(500.0, 2.5e5, y_no_h2, mode="khademi_thermo", eta_endo=1.0, use_real_gas_eos=False) == 0.0

    # 2. Exact microscopic reversibility across y_CH in [1e-7, 0.5] (including < 1e-6!)
    T_eq = 500.0
    P_bar = 2.5
    P_Pa = P_bar * 1e5
    Kp_bar3 = calc_kp_dehydrogenation(T_eq, use_real_gas_eos=False)
    for y_ch_eq in [1e-7, 5e-7, 1e-4, 0.05, 0.5]:
        y_h2_eq = 0.25
        y_b_eq = Kp_bar3 * y_ch_eq / ((P_bar ** 3) * (y_h2_eq ** 3))
        y_ar_eq = max(1.0 - y_ch_eq - y_b_eq - y_h2_eq, 0.0)
        y_eq = np.array([y_ch_eq, y_b_eq, y_h2_eq, y_ar_eq], dtype=float)
        y_eq /= np.sum(y_eq)
        # Recompute exact y_ch satisfying equilibrium after normalization
        y_eq[0] = (y_eq[1] * (y_eq[2] ** 3) * (P_bar ** 3)) / Kp_bar3
        y_eq /= np.sum(y_eq)
        r_eq = kinetics_ch_production(T_eq, P_Pa, y_eq, eta_endo=1.0, use_real_gas_eos=False)
        assert abs(r_eq) < 1e-13, f"Microscopic reversibility violated at y_CH={y_ch_eq}: r_eq={r_eq}"

    # 3. Graaf at y_H2=0, y_H2O=0 stays finite (no -1e20 blowup) & honors use_real_gas_eos
    y_graaf_zero = np.array([0.0, 0.10, 0.10, 0.05, 0.0, 0.50, 0.25])
    r1_z, r2_z, r3_z = kinetics_graaf_benchmark(503.15, 76.98e5, y_graaf_zero, eta_exo=1.0, use_real_gas_eos=False)
    assert all(np.isfinite(v) and abs(v) < 1e-6 for v in (r1_z, r2_z, r3_z))

    r_gr_ig = kinetics_graaf_benchmark(503.15, 76.98e5, cfg.feed_tube_bench.y0, eta_exo=1.0, use_real_gas_eos=False)
    r_gr_rg = kinetics_graaf_benchmark(503.15, 76.98e5, cfg.feed_tube_bench.y0, eta_exo=1.0, use_real_gas_eos=True)
    assert r_gr_ig != r_gr_rg

    # 4. calc_thiele_tube(..., kinetics_mode="benchmark_graaf") uses Graaf rates (Phi < 2.5) & shell Deff = 1e-7
    phi_gr, eta_gr = calc_thiele_tube(
        503.15, cfg.feed_tube_bench.P0, cfg.feed_tube_bench.y0,
        dp=cfg.cat_tube.dp, rho_b=cfg.cat_tube.rho_b, eps=cfg.cat_tube.eps,
        kinetics_mode="benchmark_graaf", use_real_gas_eos=False
    )
    assert 0.0 < phi_gr < 2.5 and 0.5 < eta_gr <= 1.0, f"Unexpected Graaf Thiele Phi={phi_gr}, eta={eta_gr}"

    phi_sh_rev, _ = calc_thiele_shell(
        450.0, 2.5e5, np.array([0.05, 0.45, 0.50, 0.0]),
        dp=cfg.cat_shell.dp, rho_b=cfg.cat_shell.rho_b, eps=cfg.cat_shell.eps,
        use_real_gas_eos=False
    )
    assert phi_sh_rev > 0.0, "Reverse-rate abs(r_obs) Thiele guard failed"


def test_t24_solvers_real_gas_enthalpy_events_and_picard(cfg, geom):
    """
    T24: Verify real-gas energy balance closure (< 0.05% incl. H_dep), terminal pressure-collapse
    event halting before negative pressures, and strict Counter-Current Picard dual tolerance check.
    """
    from tcr.thermo import is_use_real_gas_eos

    # 1. Real-gas CMR closes First-Law enthalpy balance (including H_dep) to < 0.05%
    eos_before = is_use_real_gas_eos()
    sol_rg = solve_conventional(
        geom, cfg.cat_tube, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        T_coolant=cfg.transport.T_coolant, kinetics_mode="production_vbf",
        use_dynamic_thiele=False, use_real_gas_eos=True
    )
    assert is_use_real_gas_eos() == eos_before
    assert sol_rg.success and not sol_rg.pressure_collapsed
    m_rg = evaluate_run_metrics(
        sol_rg, geom, mode="conventional", is_conventional=True,
        cat_tube=cfg.cat_tube, trans=cfg.transport, use_real_gas_eos=True
    )
    assert m_rg["enthalpy_err_tube_pct"] < 0.05, f"Real-gas closure err {m_rg['enthalpy_err_tube_pct']:.4f}%"

    # 2. Pressure collapse event fires cleanly BEFORE negative pressure (1.013 bar Khademi flow, non-isobaric)
    sol_collapse = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell_bench.y0, 423.0, 1.01325e5, 0.111,
        kinetics_mode="production_vbf", isobaric_shell=False, use_real_gas_eos=False
    )
    assert sol_collapse.pressure_collapsed is True and sol_collapse.success is False
    assert float(np.min(sol_collapse.y[14, :])) >= 1.4e4, "Pressure dropped below collapse threshold!"

    # 3. Counter-Current Picard strict convergence check (non-converged when max_iter=2)
    sol_cfg_short = copy.deepcopy(cfg.solver)
    sol_cfg_short.picard_max_iter = 2
    sol_short, info_short = solve_countercurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, sol_cfg_short,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_real_gas_eos=False
    )
    assert info_short["converged"] is False and sol_short.success is False

    # Converged baseline satisfies BOTH R_T <= tol_T AND R_F <= tol_F
    sol_conv, info_conv = solve_countercurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_real_gas_eos=False
    )
    assert info_conv["converged"] is True and sol_conv.success is True
    assert info_conv["final_res_T"] <= cfg.solver.picard_tol_T
    assert info_conv["final_res_F"] <= cfg.solver.picard_tol_F


def test_t25_pta_pinch_flash_and_iapws_asme(cfg, geom):
    """
    T25: Verify Rachford-Rice F_noncond == 0 stability, PTA pinch First/Second-Law consistency,
    invalid mode ValueError, and IAPWS-95 Psat(523.48 K) == 39.99 bar CMR operating hoop stress.
    """
    from tcr.metrics import (
        calc_downstream_separation_and_duties, calc_pinch_pta,
        calc_water_psat_bar
    )

    # 1. Invalid mode raises ValueError
    sol_cmr = solve_conventional(
        geom, cfg.cat_tube, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        T_coolant=523.48, kinetics_mode="production_vbf", use_real_gas_eos=False
    )
    with pytest.raises(ValueError):
        evaluate_run_metrics(sol_cmr, geom, mode="invalid_mode", is_conventional=False)

    # 2. IAPWS-95 Psat(523.48 K) == 39.99 bar (< 0.2 bar) & CMR operating hoop stress ~ 37.1 MPa
    p_sat = calc_water_psat_bar(523.48)
    assert abs(p_sat - 39.99) < 0.2, f"Expected ~39.99 bar, got {p_sat:.4f} bar"
    m_cmr = evaluate_run_metrics(
        sol_cmr, geom, mode="conventional", is_conventional=True,
        cat_tube=cfg.cat_tube, trans=cfg.transport
    )
    assert abs(m_cmr["hoop_stress_operating_MPa"] - 37.09) < 0.3, (
        f"Unexpected CMR operating hoop stress: {m_cmr['hoop_stress_operating_MPa']}"
    )

    # 3. Co-Current TCR duties: PTA First-Law & Second-Law verification + F_noncond==0 flash guard
    sol_co = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_real_gas_eos=False
    )
    duties = calc_downstream_separation_and_duties(sol_co, geom, mode="cocurrent", is_conventional=False)
    assert abs(duties["pinch_T_hot_K"] - duties["pinch_T_cold_K"] - 15.0) < 1e-9
    assert abs(
        duties["Q_flash_pinched_MW"] - max(duties["Q_flash_unpinched_MW"] - duties["fehe_recovered_MW"], 0.0)
    ) < 1e-12
    assert duties["T_bp_CH_K"] > 380.0 and duties["delta_H_vap_CH_kJ_mol"] < 29.0

    # Synthetic zero non-condensable flash check (subcooled C6 liquid, beta == 0 without brentq crash)
    sol_sub = copy.deepcopy(sol_co)
    sol_sub.y[7:11, -1] = np.array([0.030, 0.010, 0.0, 0.0])
    duties_sub = calc_downstream_separation_and_duties(sol_sub, geom, mode="cocurrent", is_conventional=False)
    assert duties_sub["shell_flash_c6_vapor_slip_pct"] == 0.0

    # Direct Second-Law PTA check on plateau boiling + cooling stream
    pta = calc_pinch_pta(
        hot_streams=[{'T_in': 500.0, 'T_out': 308.15, 'FCp': 20.0}],
        cold_streams=[
            {'T_in': 298.15, 'T_out': 390.0, 'FCp': 10.0},
            {'T_in': 390.0, 'T_out': 390.0, 'Q_lat': 1500.0},
            {'T_in': 390.0, 'T_out': 485.0, 'FCp': 12.0},
        ],
        dT_min=15.0,
    )
    assert pta["min_cascade_after_pinch_W"] >= -1e-9
    assert abs((pta["Q_hot_total_W"] - pta["Q_C_min_W"]) - (pta["Q_cold_total_W"] - pta["Q_H_min_W"])) < 1e-9


def test_t26_optimize_benchmark_io_smoke(cfg, geom):
    """
    T26: Verify optimize_cmr enforces fine-grid T_radial_max <= 535.0 K, run_khademi_benchmark
    uses Graaf Thiele (tube_Phi_max < 2.5) and preserves _ITOH_BENCHMARK_MODE_OVERRIDE,
    and calc_process_thermal_duties handles Ar/C6H6 cleanly in agreement with tcr.metrics.
    """
    from tcr.optimize import optimize_cmr
    from tcr.benchmark import run_khademi_benchmark
    from tcr.kinetics import get_itoh_benchmark_mode, set_itoh_benchmark_mode
    from tcr.io import calc_process_thermal_duties
    from tcr.metrics import calc_downstream_separation_and_duties

    # 1. optimize_cmr strict fine-grid constraint T_radial_max <= 535.0 K
    cmr_opt = optimize_cmr(cfg, use_real_gas_eos=False)
    assert cmr_opt["T_radial_max"] <= 535.0, f"CMR_opt T_radial_max={cmr_opt['T_radial_max']:.4f} > 535.0 K"
    assert cmr_opt["yield_net_COx"] > 29.0

    # 2. run_khademi_benchmark: Graaf Thiele (tube_Phi_max < 2.5) & clean override restore
    orig_mode = get_itoh_benchmark_mode()
    set_itoh_benchmark_mode("khademi_thermo")
    try:
        bench = run_khademi_benchmark(cfg, run_otp=False)
        assert get_itoh_benchmark_mode() == "khademi_thermo"
    finally:
        set_itoh_benchmark_mode(orig_mode)

    thiele = bench["thiele_analysis"]
    assert 0.1 < thiele["tube_Phi_max"] < 2.5, (
        f"Expected Graaf Thiele tube_Phi_max < 2.5, got {thiele['tube_Phi_max']:.3f}"
    )

    # 3. calc_process_thermal_duties handles Ar/C6H6 and agrees closely with metrics.py
    sol_co = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_real_gas_eos=False
    )
    m_duties = calc_downstream_separation_and_duties(sol_co, geom, mode="cocurrent", is_conventional=False)
    res_mock = {
        "decision_variables": {
            "T_exo_0_K": cfg.feed_tube.T0,
            "T_endo_0_K": cfg.feed_shell.T0,
            "F_endo_mol_s": cfg.feed_shell.F_total0,
            "P_endo_0_bar": cfg.feed_shell.P0 / 1e5,
            "F_exo_mol_s": cfg.feed_tube.F_total0,
        }
    }
    io_duties = calc_process_thermal_duties(cfg, geom, res_mock)
    assert abs(io_duties["syngas_preheat_duty_MW"] - m_duties["syngas_preheat_duty_MW"]) < 1e-4
    assert abs(
        io_duties["cyclohexane_vaporization_and_preheat_duty_MW"]
        - m_duties["cyclohexane_vaporization_and_preheat_duty_MW"]
    ) < 1e-4

    # Also test 4-component Ar-containing mixture in io_duties without crashing
    cfg_ar = copy.deepcopy(cfg)
    cfg_ar.feed_shell.y0 = np.array([0.50, 0.10, 0.05, 0.35], dtype=float)
    io_ar = calc_process_thermal_duties(cfg_ar, geom, res_mock)
    assert np.isfinite(io_ar["total_feed_preheat_duty_MW"]) and io_ar["total_feed_preheat_duty_MW"] > 0.0


def test_t27_plots_smoke(cfg, geom, tmp_path):
    """T27: Fast smoke check verifying all 6 plot functions in tcr/plots.py run cleanly on saved JSON."""
    if not os.path.exists("simulation_results.json"):
        pytest.skip("simulation_results.json not present")

    from tcr.plots import (
        plot_reactor_schematic,
        plot_reactor_results,
        plot_multiphysics_profiles,
        plot_comparison_coupled_vs_conventional,
        plot_pareto_frontier,
        plot_sensitivity_analysis,
    )

    with open("simulation_results.json", "r", encoding="utf-8") as f:
        res_json = json.load(f)

    sol_cv = solve_conventional(
        geom, cfg.cat_tube, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        T_coolant=cfg.transport.T_coolant, kinetics_mode="production_vbf",
        use_dynamic_thiele=False, use_real_gas_eos=cfg.use_real_gas_eos,
    )
    sol_co = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=False, use_real_gas_eos=cfg.use_real_gas_eos,
    )

    out1 = tmp_path / "p1.png"
    out2 = tmp_path / "p2.png"
    out3 = tmp_path / "p3.png"
    out4 = tmp_path / "p4.png"
    out5 = tmp_path / "p5.png"
    out6 = tmp_path / "p6.png"

    plot_reactor_schematic(out_path=str(out1), results_dict=res_json, cfg=cfg)
    plot_reactor_results(
        sol_co, geom, otp_audit=res_json.get("otp_and_eos_audit"),
        metrics_dict=res_json, sol_cmr_opt=sol_cv, sol_knee=sol_co, out_path=str(out2)
    )
    plot_multiphysics_profiles(
        sol_co, sol_co, sol_cv, geom, sol_knee=sol_co, sol_cmr_opt=sol_cv,
        metrics_dict=res_json, rho_b_shell=cfg.cat_shell.rho_b, cfg=cfg, out_path=str(out3)
    )
    plot_comparison_coupled_vs_conventional(
        sol_co, sol_cv, metrics_dict=res_json,
        battery_limit=res_json.get("battery_limit_energy"), out_path=str(out4)
    )
    knee_res = res_json["tcr_nsga2_optimum"]
    kv = knee_res["decision_variables"]
    opt_mock = {
        "F_pareto": np.array([[-float(knee_res["yield_net_COx"]), -float(knee_res["Benzene_rate_plant"]), float(knee_res["T_max_exo"])]]),
        "X_pareto": np.array([[float(kv["T_exo_0_K"]), float(kv["T_endo_0_K"]), float(kv["F_endo_mol_s"]), float(kv["P_endo_0_bar"]) * 1e5]]),
        "knee_idx": 0,
        "knee_results": knee_res,
    }
    plot_pareto_frontier(opt_mock, metrics_dict=res_json, otp_audit=res_json.get("otp_and_eos_audit"), out_path=str(out5))
    plot_sensitivity_analysis(res_json.get("sensitivity_analysis", {}), metrics_dict=res_json, out_path=str(out6))

    for p in (out1, out2, out3, out4, out5, out6):
        assert p.exists() and p.stat().st_size > 10000, f"Smoke plot missing or empty: {p}"




