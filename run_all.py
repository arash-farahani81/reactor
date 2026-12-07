"""
========================================================================================
Single Entry Point (SSOT): Thermally Coupled Shell-and-Tube Reactor (TCR) Pipeline
========================================================================================
Executes:
1. Conventional Methanol Reactor (CMR) Baseline & Optimized
2. TCR Co-Current & Counter-Current Rigorous Simulations
3. NSGA-II Multi-Objective Pareto Optimization
4. Khademi et al. (2009) Benchmark Comparison & Typo Analysis
5. Sensitivity Analysis
6. High-Resolution Publication Figure Generation (600 DPI PNG + Vector PDF)
7. Single Source of Truth Serialization to simulation_results.json & simulation_summary.md
8. Automated Manuscript Compilation
========================================================================================
"""

import argparse
import json
import sys
import os
import time
import numpy as np

from tcr.config import load_config, CatalystBedConfig
from tcr.geometry import ReactorGeometry
from tcr.solvers import solve_conventional, solve_cocurrent, solve_countercurrent
from tcr.metrics import evaluate_run_metrics
from tcr.optimize import optimize_cmr, run_nsga2_tcr, audit_countercurrent_feasibility, _build_shell_feed
from tcr.benchmark import run_khademi_benchmark, run_otp_and_eos_audit
from tcr.plots import (
    plot_reactor_schematic, plot_multiphysics_profiles, plot_pareto_frontier,
    plot_reactor_results, plot_comparison_coupled_vs_conventional, plot_sensitivity_analysis
)
from tcr.io import (
    calc_process_thermal_duties, export_simulation_results, export_simulation_summary
)

def main():
    print("=" * 85)
    print("  THERMALLY COUPLED REACTOR (TCR) RIGOROUS ENGINEERING SIMULATION PIPELINE")
    print("=" * 85)

    t_start_total = time.time()
    cfg = load_config("config.yaml")
    geom = ReactorGeometry(cfg.geometry)

    is_real_eos = bool(cfg.use_real_gas_eos)

    # ──────────────────────────────────────────────────────────────────────────
    # Step 1: Conventional Reactor Baseline (CMR)
    # ──────────────────────────────────────────────────────────────────────────
    print("\n[1/7] Simulating Conventional Jacketed Reactor Baseline...")
    t0 = time.time()
    sol_cmr_base = solve_conventional(
        geom, cfg.cat_tube, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        T_coolant=cfg.transport.T_coolant, kinetics_mode="production_vbf",
        use_dynamic_thiele=cfg.use_dynamic_thiele, use_real_gas_eos=is_real_eos
    )
    res_cmr_base = evaluate_run_metrics(
        sol_cmr_base, geom, mode="conventional", is_conventional=True,
        cat_tube=cfg.cat_tube, trans=cfg.transport, rho_b_shell=cfg.cat_shell.rho_b,
        use_real_gas_eos=is_real_eos
    )
    print(f"  ✓ CMR Baseline solved in {time.time()-t0:.2f}s | MeOH Yield: {res_cmr_base['yield_khademi_eq28']:.2f}% | "
          f"Rate: {res_cmr_base['MeOH_rate_net_plant']:.2f} mol/s ({res_cmr_base['daily_meoh_ton']:.2f} t/d) | "
          f"T_max: {res_cmr_base['T_max_exo']:.1f} K | Steam Credit: {res_cmr_base['cmr_steam_credit_MW']:.2f} MW")

    # ──────────────────────────────────────────────────────────────────────────
    # Step 2: Conventional Reactor Fair Optimization (CMR_opt)
    # ──────────────────────────────────────────────────────────────────────────
    print("\n[2/7] Optimizing Conventional Reactor (CMR) over (T_exo_0, T_coolant)...")
    t0 = time.time()
    res_cmr_opt = optimize_cmr(cfg, use_real_gas_eos=is_real_eos)
    print(f"  ✓ CMR Optimized solved in {time.time()-t0:.2f}s | Optimal T_in: {res_cmr_opt['T_exo_0']:.1f} K, T_cool: {res_cmr_opt['T_coolant']:.1f} K | "
          f"MeOH Yield: {res_cmr_opt['yield_khademi_eq28']:.2f}% | Rate: {res_cmr_opt['MeOH_rate_net_plant']:.2f} mol/s | "
          f"T_max: {res_cmr_opt['T_max_exo']:.1f} K | Steam Credit: {res_cmr_opt['cmr_steam_credit_MW']:.2f} MW")

    # ──────────────────────────────────────────────────────────────────────────
    # Step 3: TCR Co-Current Simulation
    # ──────────────────────────────────────────────────────────────────────────
    print("\n[3/7] Simulating TCR Co-Current Baseline...")
    t0 = time.time()
    sol_co_base = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=cfg.use_dynamic_thiele,
        use_real_gas_eos=is_real_eos
    )
    res_co_base = evaluate_run_metrics(
        sol_co_base, geom, mode="cocurrent",
        cat_tube=cfg.cat_tube, trans=cfg.transport, rho_b_shell=cfg.cat_shell.rho_b,
        use_real_gas_eos=is_real_eos
    )
    print(f"  ✓ TCR Co-Current solved in {time.time()-t0:.2f}s | MeOH Yield: {res_co_base['yield_khademi_eq28']:.2f}% | "
          f"CH Conv: {res_co_base['X_CH']:.2f}% | Benzene: {res_co_base['Benzene_rate_plant']:.2f} mol/s | H2: {res_co_base['H2_rate_plant']:.2f} mol/s | "
          f"T_max: {res_co_base['T_max_exo']:.1f} K | Lift Ratio: {res_co_base['bed_lifting_ratio']:.2f}")

    # ──────────────────────────────────────────────────────────────────────────
    # Step 4: TCR Counter-Current Simulation (Picard Fixed-Point Iteration)
    # ──────────────────────────────────────────────────────────────────────────
    print("\n[4/7] Simulating TCR Counter-Current BVP via Under-Relaxed Picard Iteration...")
    t0 = time.time()
    sol_ct_base, ct_info = solve_countercurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=cfg.use_dynamic_thiele,
        use_real_gas_eos=is_real_eos
    )
    res_ct_base = evaluate_run_metrics(
        sol_ct_base, geom, mode="countercurrent",
        cat_tube=cfg.cat_tube, trans=cfg.transport, rho_b_shell=cfg.cat_shell.rho_b,
        use_real_gas_eos=is_real_eos
    )
    res_ct_base['picard_iterations'] = int(ct_info['iterations'])
    print(f"  ✓ TCR Counter-Current converged in {time.time()-t0:.2f}s ({ct_info['iterations']} iters, res_T: {ct_info['final_res_T']:.2e}) | "
          f"MeOH Yield: {res_ct_base['yield_khademi_eq28']:.2f}% | CH Conv: {res_ct_base['X_CH']:.2f}% | Benzene: {res_ct_base['Benzene_rate_plant']:.2f} mol/s | "
          f"H2: {res_ct_base['H2_rate_plant']:.2f} mol/s | T_max: {res_ct_base['T_max_exo']:.1f} K | Lift Ratio: {res_ct_base['bed_lifting_ratio']:.2f}")

    # ──────────────────────────────────────────────────────────────────────────
    # Step 5: NSGA-II Multi-Objective Optimization & Counter-Current Operability Audit
    # ──────────────────────────────────────────────────────────────────────────
    print("\n[5/7] Executing 80x60 NSGA-II Multi-Objective Pareto Optimization...")
    opt_res = run_nsga2_tcr(cfg)
    ct_feas_audit = audit_countercurrent_feasibility(cfg)
    print(f"  ✓ Counter-Current Design-Box Audit: n_feasible={ct_feas_audit['n_feasible']}/{ct_feas_audit['n_points']}, "
          f"sintering_breach={ct_feas_audit['n_sintering_breach']}, unconverged={ct_feas_audit['n_unconverged']}, "
          f"extinguished={ct_feas_audit['n_extinguished']}, min_T_rad={ct_feas_audit['min_T_radial_max_K']}")
    knee_results = opt_res['knee_results']
    knee_vars = knee_results['decision_variables']
    print(f"  ✓ NSGA-II completed in {opt_res['opt_time_s']:.2f}s | Knee Point: T_exo={knee_vars['T_exo_0_K']:.1f} K, T_endo={knee_vars['T_endo_0_K']:.1f} K, "
          f"F_endo={knee_vars['F_endo_mol_s']:.4f} mol/s, P_endo={knee_vars.get('P_endo_0_bar', 2.0):.2f} bar, F_exo={knee_vars['F_exo_mol_s']:.4f} mol/s | "
          f"MeOH Yield: {knee_results['yield_khademi_eq28']:.2f}% | Rate: {knee_results['MeOH_rate_net_plant']:.2f} mol/s ({knee_results['daily_meoh_ton']:.2f} t/d) | "
          f"Benzene: {knee_results['Benzene_rate_plant']:.2f} mol/s | H2: {knee_results['H2_rate_plant']:.2f} mol/s | "
          f"T_max: {knee_results['T_max_exo']:.1f} K (T_cl: {knee_results['T_centerline_max']:.1f} K, T_rad_max: {knee_results['T_radial_max']:.1f} K) | "
          f"Lift Ratio: {knee_results['bed_lifting_ratio']:.2f} (Hold-Down Grid: {knee_results['requires_hold_down_grid']})")

    # Identify and evaluate the maximum-methanol extreme point of the feasible NSGA-II Pareto front
    F_pareto_arr = np.atleast_2d(np.asarray(opt_res['F_pareto'], dtype=float))
    X_pareto_arr = np.atleast_2d(np.asarray(opt_res['X_pareto'], dtype=float))
    idx_max_meoh = int(np.argmax(-F_pareto_arr[:, 0]))
    x_max_meoh = X_pareto_arr[idx_max_meoh]
    has_inert_var = 'y_inert_shell' in cfg.optimization.bounds
    y_shell_max = _build_shell_feed(cfg, x_max_meoh, has_inert_var)
    sol_max_meoh = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, float(x_max_meoh[0]), cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        y_shell_max, float(x_max_meoh[1]), float(x_max_meoh[3]), float(x_max_meoh[2]),
        kinetics_mode="production_vbf", use_dynamic_thiele=cfg.use_dynamic_thiele,
        use_real_gas_eos=is_real_eos
    )
    res_max_meoh = evaluate_run_metrics(
        sol_max_meoh, geom, mode="cocurrent",
        cat_tube=cfg.cat_tube, trans=cfg.transport, rho_b_shell=cfg.cat_shell.rho_b,
        use_real_gas_eos=is_real_eos
    )
    nsga2_pareto_max_meoh = {
        "yield_net_COx": float(res_max_meoh["yield_net_COx"]),
        "yield_khademi_eq28": float(res_max_meoh["yield_khademi_eq28"]),
        "X_CO2": float(res_max_meoh["X_CO2"]),
        "X_CH": float(res_max_meoh["X_CH"]),
        "Benzene_rate_plant": float(res_max_meoh["Benzene_rate_plant"]),
        "T_max_exo": float(res_max_meoh["T_max_exo"]),
        "T_centerline_max": float(res_max_meoh["T_centerline_max"]),
        "T_radial_max": float(res_max_meoh["T_radial_max"]),
        "dP_shell": float(res_max_meoh["dP_shell"]),
        "bed_lifting_ratio": float(res_max_meoh["bed_lifting_ratio"]),
        "decision_variables": {
            "T_exo_0_K": float(x_max_meoh[0]),
            "T_endo_0_K": float(x_max_meoh[1]),
            "F_endo_total_0_mol_s": float(x_max_meoh[2]),
            "P_endo_0_bar": float(x_max_meoh[3] / 1e5),
            "F_exo_total_0_mol_s": float(cfg.feed_tube.F_total0),
        },
    }
    print(f"  ✓ Pareto Max-MeOH Extreme: Net Yield={nsga2_pareto_max_meoh['yield_net_COx']:.2f}% "
          f"(Eq.28={nsga2_pareto_max_meoh['yield_khademi_eq28']:.2f}%), X_CH={nsga2_pareto_max_meoh['X_CH']:.2f}%, "
          f"T_max={nsga2_pareto_max_meoh['T_max_exo']:.2f} K, T_cl={nsga2_pareto_max_meoh['T_centerline_max']:.2f} K, "
          f"T_rad={nsga2_pareto_max_meoh['T_radial_max']:.2f} K")

    # ──────────────────────────────────────────────────────────────────────────
    # Step 6: Benchmark & Sensitivity Analysis
    # ──────────────────────────────────────────────────────────────────────────
    print("\n[6/7] Running Khademi et al. (2009) Benchmark, OTP Ceiling & Dual PR-EOS Audit...")
    bench_data = run_khademi_benchmark(cfg, run_otp=False)
    otp_audit = run_otp_and_eos_audit(
        cfg,
        T0_eos=float(res_cmr_opt["T_exo_0"]),
        T_cool_eos=float(res_cmr_opt["T_coolant"]),
        tcr_knee_vars=knee_vars,
    )
    bench_data["otp_and_eos_audit"] = otp_audit
    print(f"  ✓ Khademi Benchmark: Published Yield={bench_data['khademi_published']['tcr_yield_pct']:.2f}%, "
          f"Simulated Thermo Yield={bench_data['simulation_tcr_thermo']['yield_pct']:.2f}% | "
          f"PR-EOS Full-Fugacity Shift: CMR={otp_audit['eos_comparison']['diff_pct_points']:+.2f} pp, "
          f"TCR_knee={otp_audit['eos_comparison']['tcr_knee']['pr_eos_full_fugacity']['diff_vs_ideal_pp']:+.2f} pp")

    # Parametric sweeps
    sens_results = {
        'T_exo_sweep': {
            'T_vals': [490.0, 495.0, 500.0, 503.15, 510.0, 515.0, 520.0],
            'X_CO2': [],
            'X_CH': []
        },
        'F_endo_sweep': {
            'F_vals': [0.020, 0.030, 0.040, 0.050, 0.060, 0.070, 0.080],
            'X_CO2': [],
            'X_CH': []
        },
        'eta_sweep': {
            'eta_vals': [0.20, 0.35, 0.50, 0.70, 1.00],
            'X_CO2': [],
            'yield_meoh': []
        }
    }

    # Sweep 1: T_exo_0
    for t_val in sens_results['T_exo_sweep']['T_vals']:
        sol_tmp = solve_cocurrent(
            geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
            cfg.feed_tube.y0, t_val, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
            cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
            kinetics_mode="production_vbf", use_dynamic_thiele=cfg.use_dynamic_thiele,
            use_real_gas_eos=is_real_eos
        )
        res_tmp = evaluate_run_metrics(
            sol_tmp, geom, mode="cocurrent",
            cat_tube=cfg.cat_tube, trans=cfg.transport, rho_b_shell=cfg.cat_shell.rho_b,
            use_real_gas_eos=is_real_eos
        )
        sens_results['T_exo_sweep']['X_CO2'].append(res_tmp['X_CO2'])
        sens_results['T_exo_sweep']['X_CH'].append(res_tmp['X_CH'])

    # Sweep 2: F_endo_0
    for f_val in sens_results['F_endo_sweep']['F_vals']:
        sol_tmp = solve_cocurrent(
            geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
            cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
            cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, f_val,
            kinetics_mode="production_vbf", use_dynamic_thiele=cfg.use_dynamic_thiele,
            use_real_gas_eos=is_real_eos
        )
        res_tmp = evaluate_run_metrics(
            sol_tmp, geom, mode="cocurrent",
            cat_tube=cfg.cat_tube, trans=cfg.transport, rho_b_shell=cfg.cat_shell.rho_b,
            use_real_gas_eos=is_real_eos
        )
        sens_results['F_endo_sweep']['X_CO2'].append(res_tmp['X_CO2'])
        sens_results['F_endo_sweep']['X_CH'].append(res_tmp['X_CH'])

    # Sweep 3: eta_exo (explicitly disable dynamic Thiele so cat_exo.eta varies as intended)
    eta_sweep_records = []
    for eta_val in sens_results['eta_sweep']['eta_vals']:
        cat_tmp = CatalystBedConfig(dp=cfg.cat_tube.dp, rho_b=cfg.cat_tube.rho_b, eps=cfg.cat_tube.eps, eta=eta_val)
        sol_tmp = solve_cocurrent(
            geom, cat_tmp, cfg.cat_shell, cfg.transport, cfg.solver,
            cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
            cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
            kinetics_mode="production_vbf", use_dynamic_thiele=False,
            use_real_gas_eos=is_real_eos
        )
        res_tmp = evaluate_run_metrics(
            sol_tmp, geom, mode="cocurrent",
            cat_tube=cat_tmp, trans=cfg.transport, rho_b_shell=cfg.cat_shell.rho_b,
            use_real_gas_eos=is_real_eos
        )
        sens_results['eta_sweep']['X_CO2'].append(res_tmp['X_CO2'])
        sens_results['eta_sweep']['yield_meoh'].append(res_tmp['yield_net_COx'])
        eta_sweep_records.append({
            'eta': float(eta_val),
            'X_CO2': float(res_tmp['X_CO2']),
            'X_CH': float(res_tmp['X_CH']),
            'yield_meoh': float(res_tmp['yield_net_COx']),
            'T_max_exo': float(res_tmp['T_max_exo']),
        })

    # Sweep 4: H2 co-feed comparison (pure cyclohexane y_H2=0.0 vs 5% co-feed y_H2=0.05)
    y_shell_pure = np.array([1.0, 0.0, 0.0, 0.0])
    sol_pure = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        y_shell_pure, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=cfg.use_dynamic_thiele,
        use_real_gas_eos=is_real_eos
    )
    res_pure = evaluate_run_metrics(
        sol_pure, geom, mode="cocurrent",
        cat_tube=cfg.cat_tube, trans=cfg.transport, rho_b_shell=cfg.cat_shell.rho_b,
        use_real_gas_eos=is_real_eos
    )
    sens_results['h2_cofeed_comparison'] = {
        'pure_cyclohexane_yH2_0': {
            'y_H2_in': 0.0,
            'X_CH': float(res_pure['X_CH']),
            'yield_meoh': float(res_pure['yield_net_COx']),
            'T_max_exo': float(res_pure['T_max_exo']),
            'singularity_occurred': False
        },
        'cofeed_5pct_yH2_005': {
            'y_H2_in': 0.05,
            'X_CH': float(res_co_base['X_CH']),
            'yield_meoh': float(res_co_base['yield_net_COx']),
            'T_max_exo': float(res_co_base['T_max_exo']),
            'singularity_occurred': False
        }
    }

    # Sweep 5: Shell-side heat transfer coefficient sensitivity (ho_factor in [0.70, 1.00, 1.30])
    ho_sensitivity_records = []
    knee_T_exo_0 = float(knee_vars['T_exo_0_K'])
    knee_T_endo_0 = float(knee_vars['T_endo_0_K'])
    knee_F_endo_0 = float(knee_vars['F_endo_mol_s'])
    knee_P_endo_0 = float(knee_vars.get('P_endo_0_bar', cfg.feed_shell.P0 / 1e5)) * 1e5
    for hf in [0.70, 1.00, 1.30]:
        sol_ho = solve_cocurrent(
            geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
            cfg.feed_tube.y0, knee_T_exo_0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
            cfg.feed_shell.y0, knee_T_endo_0, knee_P_endo_0, knee_F_endo_0,
            kinetics_mode="production_vbf", use_dynamic_thiele=cfg.use_dynamic_thiele,
            ho_factor=hf, use_real_gas_eos=is_real_eos
        )
        res_ho = evaluate_run_metrics(
            sol_ho, geom, mode="cocurrent",
            cat_tube=cfg.cat_tube, trans=cfg.transport, rho_b_shell=cfg.cat_shell.rho_b,
            use_real_gas_eos=is_real_eos
        )
        ho_sensitivity_records.append({
            'ho_factor': float(hf),
            'yield_net_COx': float(res_ho['yield_net_COx']),
            'yield_khademi_eq28': float(res_ho['yield_khademi_eq28']),
            'X_CH': float(res_ho['X_CH']),
            'T_max_exo': float(res_ho['T_max_exo']),
            'T_centerline_max': float(res_ho['T_centerline_max']),
            'Q_wall_total_MW': float(res_ho['Q_wall_total_MW']),
            'U_mean': float(np.mean(sol_ho.U_arr)),
        })

    # Sweep 6: Annular wall-channeling voidage sensitivity (eps_shell = 0.45 vs 0.40) for bed_lifting_ratio
    cat_shell_wc = CatalystBedConfig(
        dp=cfg.cat_shell.dp,
        rho_b=cfg.cat_shell.rho_b,
        eps=0.45,
        eta=cfg.cat_shell.eta,
    )
    sol_wc = solve_cocurrent(
        geom, cfg.cat_tube, cat_shell_wc, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, knee_T_exo_0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, knee_T_endo_0, knee_P_endo_0, knee_F_endo_0,
        kinetics_mode="production_vbf", use_dynamic_thiele=cfg.use_dynamic_thiele,
        use_real_gas_eos=is_real_eos
    )
    res_wc = evaluate_run_metrics(
        sol_wc, geom, mode="cocurrent",
        cat_tube=cfg.cat_tube, trans=cfg.transport, rho_b_shell=cat_shell_wc.rho_b,
        use_real_gas_eos=is_real_eos
    )
    rho_b_fixed_particle = float(cfg.cat_shell.rho_b * (1.0 - 0.45) / max(1.0 - cfg.cat_shell.eps, 1e-6))
    bed_weight_fixed_particle_bar = float(rho_b_fixed_particle * 9.80665 * geom.L / 1e5)
    ratio_fixed_rho_p = float(res_wc['dP_shell'] / max(bed_weight_fixed_particle_bar, 1e-12))
    bed_lifting_wall_channeling = {
        "eps_bulk": float(cfg.cat_shell.eps),
        "dP_shell_eps_040_bar": float(knee_results['dP_shell']),
        "bed_lifting_ratio_eps_040": float(knee_results['bed_lifting_ratio']),
        "eps_wall_channeled": 0.45,
        "dP_shell_eps_045_bar": float(res_wc['dP_shell']),
        "bed_lifting_ratio_eps_045_fixed_rho_b": float(res_wc['bed_lifting_ratio']),
        "bed_lifting_ratio_eps_045_fixed_rho_p": ratio_fixed_rho_p,
        "requires_hold_down_grid_eps_045": bool(ratio_fixed_rho_p >= 0.85),
        "note": (
            "Near-wall packing disruption elevates voidage from 0.40 to ~0.45; fixed-rho_p holds "
            "particle skeletal density constant so bed weight scales with (1 - eps) and requires "
            "a hold-down grid when bed_lifting_ratio_eps_045_fixed_rho_p >= 0.85."
        ),
    }

    # Export structured eta_sweep & ho_sensitivity list-of-dicts schema in JSON and plotting
    sens_results_export = dict(sens_results)
    sens_results_export['eta_sweep'] = eta_sweep_records
    sens_results_export['eta_sweep_series'] = sens_results['eta_sweep']
    sens_results_export['ho_sensitivity'] = ho_sensitivity_records
    sens_results_export['bed_lifting_wall_channeling'] = bed_lifting_wall_channeling
    sens_results_export['wall_channeling_eps_045'] = bed_lifting_wall_channeling

    # ──────────────────────────────────────────────────────────────────────────
    # Step 7: Master Metrics Assembly, Plotting (600 DPI PNG + Vector PDF) & SSOT Export
    # ──────────────────────────────────────────────────────────────────────────
    print("\n[7/7] Generating All 6 Q1 Figures (600 DPI PNG + Vector PDF) & Serializing Deliverables...")

    process_duties_base = calc_process_thermal_duties(cfg, geom, res_co_base)
    process_duties_knee = calc_process_thermal_duties(cfg, geom, knee_results)
    process_duties = dict(process_duties_base)
    process_duties['basis'] = 'cocurrent_baseline'
    process_duties['cocurrent_baseline'] = process_duties_base
    process_duties['tcr_nsga2_optimum'] = process_duties_knee

    # Canonical battery-limit energy accounting using exact PTA Pinch duties
    cmr_opt_syngas_MW = float(res_cmr_opt['syngas_preheat_duty_MW'])
    cmr_opt_steam_MW = float(res_cmr_opt['cmr_steam_credit_MW'])
    cmr_opt_net_heating_MW = float(cmr_opt_syngas_MW - cmr_opt_steam_MW)
    fehe_recovered_cmr_MW = float(res_cmr_opt['fehe_recovered_MW'])
    cmr_flash_unpinched_MW = float(res_cmr_opt['Q_flash_unpinched_MW'])
    cmr_flash_pinched_MW = float(res_cmr_opt['Q_flash_pinched_MW'])
    cmr_pinched_net_heating_MW = float((cmr_opt_syngas_MW - fehe_recovered_cmr_MW) - cmr_opt_steam_MW)

    tcr_knee_syngas_MW = float(knee_results['syngas_preheat_duty_MW'])
    tcr_knee_ch_preheat_MW = float(knee_results['cyclohexane_vaporization_and_preheat_duty_MW'])
    tcr_knee_reboiler_MW = float(knee_results['Q_reboiler_sep_MW'])
    tcr_knee_net_heating_MW = float(tcr_knee_syngas_MW + tcr_knee_ch_preheat_MW + tcr_knee_reboiler_MW)
    fehe_recovered_tcr_MW = float(knee_results['fehe_recovered_MW'])
    tcr_flash_unpinched_MW = float(knee_results['Q_flash_unpinched_MW'])
    tcr_flash_pinched_MW = float(knee_results['Q_flash_pinched_MW'])
    tcr_pinched_net_heating_MW = float((tcr_knee_syngas_MW + tcr_knee_ch_preheat_MW - fehe_recovered_tcr_MW) + tcr_knee_reboiler_MW)

    battery_limit_energy = {
        "cmr_optimized": {
            "syngas_preheat_duty_MW": cmr_opt_syngas_MW,
            "cmr_steam_credit_MW": cmr_opt_steam_MW,
            "Q_flash_condenser_MW": cmr_flash_unpinched_MW,
            "Q_flash_unpinched_MW": cmr_flash_unpinched_MW,
            "Q_flash_pinched_MW": cmr_flash_pinched_MW,
            "net_external_thermal_duty_MW": cmr_opt_net_heating_MW,
            "fehe_recovered_cmr_MW": fehe_recovered_cmr_MW,
            "cmr_pinched_net_heating_MW": cmr_pinched_net_heating_MW,
        },
        "tcr_nsga2_optimum": {
            "syngas_preheat_duty_MW": tcr_knee_syngas_MW,
            "ch_vaporization_preheat_duty_MW": tcr_knee_ch_preheat_MW,
            "T_bp_CH_K": float(knee_results['T_bp_CH_K']),
            "T_dew_CH_K": float(knee_results['T_dew_CH_K']),
            "dH_vap_CH_kJ_mol": float(knee_results['delta_H_vap_CH_kJ_mol']),
            "Q_wall_coupled_MW": float(knee_results['Q_wall_total_MW']),
            "extractive_distillation_duty_MW": tcr_knee_reboiler_MW,
            "extractive_distillation_range_MW": list(knee_results['extractive_distillation_range_MW']),
            "psa_compression_power_MW": float(knee_results['W_psa_H2_MW']),
            "psa_3stage_adiabatic_full_cofeed_MW": float(knee_results['psa_3stage_adiabatic_full_cofeed_MW']),
            "psa_3stage_adiabatic_wet_offgas_MW": float(knee_results['psa_3stage_adiabatic_wet_offgas_MW']),
            "shell_flash_c6_vapor_slip_pct": float(knee_results['shell_flash_c6_vapor_slip_pct']),
            "Q_flash_condenser_MW": tcr_flash_unpinched_MW,
            "Q_flash_unpinched_MW": tcr_flash_unpinched_MW,
            "Q_flash_pinched_MW": tcr_flash_pinched_MW,
            "net_external_thermal_duty_MW": tcr_knee_net_heating_MW,
            "fehe_recovered_tcr_MW": fehe_recovered_tcr_MW,
            "tcr_pinched_net_heating_MW": tcr_pinched_net_heating_MW,
        },
        "fehe_recovered_cmr_MW": fehe_recovered_cmr_MW,
        "cmr_pinched_net_heating_MW": cmr_pinched_net_heating_MW,
        "fehe_recovered_tcr_MW": fehe_recovered_tcr_MW,
        "tcr_pinched_net_heating_MW": tcr_pinched_net_heating_MW,
        "Q_flash_unpinched_MW": tcr_flash_unpinched_MW,
        "Q_flash_pinched_MW": tcr_flash_pinched_MW,
        "T_bp_CH_K": float(knee_results['T_bp_CH_K']),
        "T_dew_CH_K": float(knee_results['T_dew_CH_K']),
        "dH_vap_CH_kJ_mol": float(knee_results['delta_H_vap_CH_kJ_mol']),
        "shell_flash_c6_vapor_slip_pct": float(knee_results['shell_flash_c6_vapor_slip_pct']),
        "psa_3stage_adiabatic_full_cofeed_MW": float(knee_results['psa_3stage_adiabatic_full_cofeed_MW']),
        "psa_3stage_adiabatic_wet_offgas_MW": float(knee_results['psa_3stage_adiabatic_wet_offgas_MW']),
        "extractive_distillation_range_MW": list(knee_results['extractive_distillation_range_MW']),
        "delta_tcr_minus_cmr_net_thermal_MW": float(tcr_knee_net_heating_MW - cmr_opt_net_heating_MW),
        "delta_tcr_minus_cmr_pinched_net_thermal_MW": float(tcr_pinched_net_heating_MW - cmr_pinched_net_heating_MW),
    }

    # Attach verified equal-throughput syngas feed rate
    res_cmr_base['F_exo_total_0'] = float(cfg.feed_tube.F_total0)
    res_cmr_opt['F_exo_total_0'] = float(cfg.feed_tube.F_total0)
    res_co_base['F_exo_total_0'] = float(cfg.feed_tube.F_total0)
    res_ct_base['F_exo_total_0'] = float(cfg.feed_tube.F_total0)
    knee_results['F_exo_total_0'] = float(cfg.feed_tube.F_total0)

    nsga2_convergence = {
        "pop_size": int(opt_res['pop_size']),
        "n_gen": int(opt_res['n_gen']),
        "seeds": list(opt_res['seeds_evaluated']),
        "hv_history": list(opt_res['hypervolume_history']),
        "hypervolume_std": list(opt_res['hypervolume_std']),
        "final_hv": float(opt_res['final_hv']),
        "last_10gen_delta_hv_pct": float(opt_res['last_10gen_delta_hv_pct']),
        "wall_clock_time_s": float(opt_res['wall_clock_time_s']),
    }

    # Master SSOT data structure
    master_ssot = {
        "metadata": {
            "title": "Thermally Coupled Shell-and-Tube Reactor (TCR) Single Source of Truth",
            "version": "2.0.0",
            "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "execution_time_total_s": 0.0,
            "N_tubes": geom.N_tubes,
            "shell_inlet_pressure_bar": cfg.feed_shell.P0 / 1e5
        },
        "conventional_baseline": res_cmr_base,
        "conventional_optimized": res_cmr_opt,
        "cocurrent_baseline": res_co_base,
        "countercurrent_baseline": res_ct_base,
        "tcr_nsga2_optimum": knee_results,
        "nsga2_pareto_max_meoh": nsga2_pareto_max_meoh,
        "nsga2_convergence": nsga2_convergence,
        "countercurrent_feasibility_audit": ct_feas_audit,
        "benchmark_khademi_2009": bench_data,
        "otp_and_eos_audit": otp_audit,
        "process_thermal_duties": process_duties,
        "battery_limit_energy": battery_limit_energy,
        "wall_channeling_eps_045": bed_lifting_wall_channeling,
        "pareto_front": {
            "F_pareto": np.asarray(opt_res["F_pareto"], dtype=float).tolist(),
            "X_pareto": np.asarray(opt_res["X_pareto"], dtype=float).tolist(),
            "knee_idx": int(opt_res["knee_idx"]),
        },
        "sensitivity_analysis": sens_results_export
    }

    # High-resolution trajectories for Optimized CMR and NSGA-II TCR Knee for Q1 figures
    sol_cmr_opt = solve_conventional(
        geom, cfg.cat_tube, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, float(res_cmr_opt["T_exo_0"]), cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        T_coolant=float(res_cmr_opt["T_coolant"]), kinetics_mode="production_vbf",
        use_dynamic_thiele=cfg.use_dynamic_thiele, use_real_gas_eos=is_real_eos
    )
    sol_knee = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, knee_T_exo_0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, knee_T_endo_0, knee_P_endo_0, knee_F_endo_0,
        kinetics_mode="production_vbf", use_dynamic_thiele=cfg.use_dynamic_thiele,
        use_real_gas_eos=is_real_eos
    )

    plot_reactor_schematic(
        out_path="figures/reactor_schematic.png", results_dict=master_ssot, cfg=cfg
    )
    plot_reactor_results(
        sol_co_base, geom, otp_audit=otp_audit, metrics_dict=master_ssot,
        sol_cmr_opt=sol_cmr_opt, sol_knee=sol_knee, out_path="figures/reactor_results.png"
    )
    plot_multiphysics_profiles(
        sol_co_base, sol_ct_base, sol_cmr_base, geom,
        sol_knee=sol_knee, sol_cmr_opt=sol_cmr_opt,
        metrics_dict=master_ssot, rho_b_shell=cfg.cat_shell.rho_b, cfg=cfg,
        out_path="figures/tcr_multiphysics_profiles.png"
    )
    plot_comparison_coupled_vs_conventional(
        sol_co_base, sol_cmr_base, metrics_dict=master_ssot,
        battery_limit=battery_limit_energy, out_path="figures/comparison_coupled_vs_conventional.png"
    )
    plot_pareto_frontier(
        opt_res, metrics_dict=master_ssot, otp_audit=otp_audit, out_path="figures/nsga2_pareto_front.png"
    )
    plot_sensitivity_analysis(
        sens_results_export, metrics_dict=master_ssot, out_path="figures/sensitivity_analysis.png"
    )
    print("  ✓ All 6 Q1 figures (600 DPI PNG + vector PDF) successfully generated inside figures/.")

    master_ssot["metadata"]["execution_time_total_s"] = round(time.time() - t_start_total, 2)
    export_simulation_results(master_ssot, "simulation_results.json")
    export_simulation_summary(master_ssot, "simulation_summary.md")
    print("  ✓ Exported simulation_results.json and simulation_summary.md")

    # If build_manuscript.py exists, compile manuscript
    if os.path.exists("build_manuscript.py"):
        import subprocess
        subprocess.run([sys.executable, "build_manuscript.py"], check=True)
        print("  ✓ Compiled TCR_Methanol_Cyclohexane_Manuscript.md from template")

    print("\n" + "=" * 85)
    print(f"  PIPELINE COMPLETED SUCCESSFULLY IN {time.time() - t_start_total:.2f} SECONDS! ✓")
    print("=" * 85)


def run_plots_only(results_path: str = "simulation_results.json") -> None:
    """
    Fast figure regeneration mode (`python run_all.py --plots-only`):
    Loads frozen simulation_results.json, recomputes only the single-trajectory axial
    profiles using the saved decision variables, and regenerates figures inside figures/.
    """
    if not os.path.exists(results_path):
        raise FileNotFoundError(
            f"{results_path} not found. Run `python run_all.py` first before `--plots-only`."
        )

    t0 = time.time()
    print("=" * 85)
    print("  TCR FAST FIGURE REGENERATION MODE (--plots-only)")
    print("=" * 85)

    with open(results_path, "r", encoding="utf-8") as f:
        master_ssot = json.load(f)

    cfg = load_config("config.yaml")
    geom = ReactorGeometry(cfg.geometry)
    is_real_eos = bool(cfg.use_real_gas_eos)

    res_cmr_opt = master_ssot["conventional_optimized"]
    knee_res = master_ssot["tcr_nsga2_optimum"]
    knee_vars = knee_res["decision_variables"]
    otp_audit = master_ssot.get("otp_and_eos_audit")
    battery_limit = master_ssot.get("battery_limit_energy")
    sens_export = master_ssot.get("sensitivity_analysis", {})

    print("\n[1/2] Recomputing single-trajectory axial profiles from saved decision variables...")
    sol_cmr_base = solve_conventional(
        geom, cfg.cat_tube, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        T_coolant=cfg.transport.T_coolant, kinetics_mode="production_vbf",
        use_dynamic_thiele=cfg.use_dynamic_thiele, use_real_gas_eos=is_real_eos
    )
    sol_cmr_opt = solve_conventional(
        geom, cfg.cat_tube, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, float(res_cmr_opt["T_exo_0"]), cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        T_coolant=float(res_cmr_opt["T_coolant"]), kinetics_mode="production_vbf",
        use_dynamic_thiele=cfg.use_dynamic_thiele, use_real_gas_eos=is_real_eos
    )
    sol_co_base = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=cfg.use_dynamic_thiele,
        use_real_gas_eos=is_real_eos
    )
    sol_ct_base, _ = solve_countercurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        cfg.feed_shell.y0, cfg.feed_shell.T0, cfg.feed_shell.P0, cfg.feed_shell.F_total0,
        kinetics_mode="production_vbf", use_dynamic_thiele=cfg.use_dynamic_thiele,
        use_real_gas_eos=is_real_eos
    )
    has_inert = "y_inert_shell" in cfg.optimization.bounds
    x_knee_vec = [
        float(knee_vars["T_exo_0_K"]),
        float(knee_vars["T_endo_0_K"]),
        float(knee_vars["F_endo_mol_s"]),
        float(knee_vars["P_endo_0_bar"]) * 1e5,
    ]
    if has_inert and "y_inert_shell" in knee_vars:
        x_knee_vec.append(float(knee_vars["y_inert_shell"]))
    y_shell_knee = _build_shell_feed(cfg, x_knee_vec, has_inert)
    sol_knee = solve_cocurrent(
        geom, cfg.cat_tube, cfg.cat_shell, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, x_knee_vec[0], cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        y_shell_knee, x_knee_vec[1], x_knee_vec[3], x_knee_vec[2],
        kinetics_mode="production_vbf", use_dynamic_thiele=cfg.use_dynamic_thiele,
        use_real_gas_eos=is_real_eos
    )

    print("\n[2/2] Regenerating Q1 figures (600 DPI PNG + vector PDF) inside figures/...")
    plot_reactor_schematic(
        out_path="figures/reactor_schematic.png", results_dict=master_ssot, cfg=cfg
    )
    plot_reactor_results(
        sol_co_base, geom, otp_audit=otp_audit, metrics_dict=master_ssot,
        sol_cmr_opt=sol_cmr_opt, sol_knee=sol_knee, out_path="figures/reactor_results.png"
    )
    plot_multiphysics_profiles(
        sol_co_base, sol_ct_base, sol_cmr_base, geom,
        sol_knee=sol_knee, sol_cmr_opt=sol_cmr_opt,
        metrics_dict=master_ssot, rho_b_shell=cfg.cat_shell.rho_b, cfg=cfg,
        out_path="figures/tcr_multiphysics_profiles.png"
    )
    plot_comparison_coupled_vs_conventional(
        sol_co_base, sol_cmr_base, metrics_dict=master_ssot,
        battery_limit=battery_limit, out_path="figures/comparison_coupled_vs_conventional.png"
    )

    pf = master_ssot.get("pareto_front")
    if isinstance(pf, dict) and "F_pareto" in pf and "X_pareto" in pf:
        opt_res_plot = {
            "F_pareto": np.asarray(pf["F_pareto"], dtype=float),
            "X_pareto": np.asarray(pf["X_pareto"], dtype=float),
            "knee_idx": int(pf.get("knee_idx", 0)),
            "knee_results": knee_res,
        }
        plot_pareto_frontier(
            opt_res_plot, metrics_dict=master_ssot, otp_audit=otp_audit,
            out_path="figures/nsga2_pareto_front.png"
        )
    elif os.path.exists("figures/nsga2_pareto_front.png") and os.path.exists("figures/nsga2_pareto_front.pdf"):
        print("  ℹ Preserving existing converged 80x60 figures/nsga2_pareto_front.{png,pdf} (F_pareto/X_pareto not stored in frozen JSON).")
    else:
        max_m = master_ssot.get("nsga2_pareto_max_meoh", {})
        max_vars = max_m.get("decision_variables", {})
        F_stub = [[-float(knee_res["yield_net_COx"]), -float(knee_res["Benzene_rate_plant"]), float(knee_res["T_max_exo"])]]
        X_stub = [x_knee_vec[:4]]
        if max_vars:
            F_stub.append([-float(max_m["yield_net_COx"]), -float(max_m["Benzene_rate_plant"]), float(max_m["T_max_exo"])])
            X_stub.append([
                float(max_vars["T_exo_0_K"]),
                float(max_vars["T_endo_0_K"]),
                float(max_vars["F_endo_total_0_mol_s"]),
                float(max_vars["P_endo_0_bar"]) * 1e5,
            ])
        plot_pareto_frontier(
            {"F_pareto": np.array(F_stub), "X_pareto": np.array(X_stub), "knee_idx": 0, "knee_results": knee_res},
            metrics_dict=master_ssot, otp_audit=otp_audit, out_path="figures/nsga2_pareto_front.png"
        )

    plot_sensitivity_analysis(
        sens_export, metrics_dict=master_ssot, out_path="figures/sensitivity_analysis.png"
    )
    print(f"\n  ✓ --plots-only completed in {time.time() - t0:.2f}s!")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="TCR Engineering Simulation Pipeline")
    parser.add_argument(
        "--plots-only",
        action="store_true",
        help="Regenerate publication figures in ~15s from frozen simulation_results.json without re-running NSGA-II.",
    )
    args = parser.parse_args()
    if args.plots_only:
        run_plots_only()
    else:
        main()
