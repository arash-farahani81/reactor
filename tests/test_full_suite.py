"""
Comprehensive Automated Verification Suite (T8, T9, T10, T12).
Strict gates for:
- T8: Determinism / reproducibility: identical consecutive runs produce identical results.
- T9: No-hardcode scan: manuscript template uses dynamic placeholders for all results.
- T10: Manuscript consistency, Elsevier formatting, citation bijection, and figure assets.
- T12: Benchmark verification: Khademi (2009) benchmark, Table 4 typo proof, and eta_exo sensitivity.
"""

import json
import os
import re
import pytest
from tcr.config import load_config
from tcr.geometry import ReactorGeometry
from tcr.solvers import solve_conventional
from tcr.metrics import evaluate_run_metrics
from check_manuscript_consistency import (
    check_consistency, _extract_section, _parse_citation_tokens, _parse_citation_sequence
)


@pytest.fixture(scope="module")
def results():
    with open("simulation_results.json", "r", encoding="utf-8") as f:
        return json.load(f)


def test_t8_reproducibility():
    """T8: Determinism / reproducibility: identical runs yield identical results."""
    cfg = load_config("config.yaml")
    geom = ReactorGeometry(cfg.geometry)

    sol1 = solve_conventional(
        geom, cfg.cat_tube, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        T_coolant=cfg.transport.T_coolant, kinetics_mode="production_vbf",
        use_dynamic_thiele=False
    )
    m1 = evaluate_run_metrics(sol1, geom, mode="conventional", is_conventional=True)

    sol2 = solve_conventional(
        geom, cfg.cat_tube, cfg.transport, cfg.solver,
        cfg.feed_tube.y0, cfg.feed_tube.T0, cfg.feed_tube.P0, cfg.feed_tube.F_total0,
        T_coolant=cfg.transport.T_coolant, kinetics_mode="production_vbf",
        use_dynamic_thiele=False
    )
    m2 = evaluate_run_metrics(sol2, geom, mode="conventional", is_conventional=True)

    assert abs(m1["yield_khademi_eq28"] - m2["yield_khademi_eq28"]) < 1e-10, "Run 1 and Run 2 yields must be identical"
    assert abs(m1["T_max_exo"] - m2["T_max_exo"]) < 1e-10, "Run 1 and Run 2 peak T must be identical"
    assert abs(m1["MeOH_rate_net_plant"] - m2["MeOH_rate_net_plant"]) < 1e-10, "Run 1 and Run 2 rates must be identical"


def test_t9_no_hardcode_scan():
    """T9: No-hardcode scan: ensure template uses dynamic placeholders."""
    template_path = "manuscript_template.md"
    assert os.path.exists(template_path), "manuscript_template.md must exist"

    with open(template_path, "r", encoding="utf-8") as f:
        content = f.read()

    assert "{{ conventional_baseline.yield_khademi_eq28 }}" in content
    assert "{{ conventional_optimized.yield_khademi_eq28 }}" in content
    assert "{{ cocurrent_baseline.yield_khademi_eq28 }}" in content
    assert "{{ countercurrent_baseline.yield_khademi_eq28 }}" in content
    assert "{{ tcr_nsga2_optimum.yield_khademi_eq28 }}" in content
    assert "{{ process_thermal_duties.total_feed_preheat_duty_MW }}" in content
    assert "{{ otp.eta035.otp_net }}" in content
    assert "{{ eos.yield_net_real_eos }}" in content
    assert "{{ conventional_optimized.cmr_steam_credit_MW }}" in content
    assert "{{ tcr_nsga2_optimum.bed_lifting_ratio }}" in content
    assert "2.45e4" not in content


def test_t10_manuscript_consistency_and_assets():
    """T10: Manuscript consistency, Elsevier formatting, citation bijection, and figure assets."""
    check_consistency()

    expected_stems = [
        "reactor_schematic",
        "reactor_results",
        "tcr_multiphysics_profiles",
        "comparison_coupled_vs_conventional",
        "nsga2_pareto_front",
        "sensitivity_analysis",
    ]
    for stem in expected_stems:
        assert os.path.exists(f"figures/{stem}.png") and os.path.getsize(f"figures/{stem}.png") > 10000, f"Missing/empty figures/{stem}.png"
        assert os.path.exists(f"figures/{stem}.pdf") and os.path.getsize(f"figures/{stem}.pdf") > 5000, f"Missing/empty figures/{stem}.pdf"
        assert not os.path.exists(f"{stem}.png"), f"Duplicate root PNG {stem}.png should not exist"

    for stale in ("fig1_thermal_profiles", "fig2_conversion_profiles", "fig3_enthalpy_balance", "fig4_pareto_frontier"):
        assert not os.path.exists(f"figures/{stale}.png"), f"Stale figure figures/{stale}.png should be removed"

    with open("TCR_Methanol_Cyclohexane_Manuscript.md", "r", encoding="utf-8") as f:
        ms = f.read()

    abstract_sec = re.sub(r"\n---\s*$", "", _extract_section(ms, "Abstract")).strip()
    assert len(re.findall(r"\S+", abstract_sec)) <= 250

    highlights_sec = _extract_section(ms, "Highlights")
    bullets = [ln.strip()[2:].strip() for ln in highlights_sec.splitlines() if ln.strip().startswith("- ")]
    assert len(bullets) == 4
    for b in bullets:
        assert len(b) <= 85, f"Highlight exceeds 85 chars: {b}"

    ref_m = re.search(r"^##\s+8\.\s+References\s*$", ms, flags=re.MULTILINE)
    assert ref_m is not None
    ref_nums = [int(n) for n in re.findall(r"^(\d+)\.\s+", ms[ref_m.end():], flags=re.MULTILINE)]
    cited = _parse_citation_tokens(ms[:ref_m.start()])
    cited_seq = _parse_citation_sequence(ms[:ref_m.start()])
    assert set(ref_nums) == cited
    assert cited_seq == ref_nums, f"Citations not sequential on first appearance: {cited_seq} vs {ref_nums}"


def test_t12_benchmark_verification(results):
    """T12: Benchmark verification: Khademi (2009) benchmark, Table 4 typo proof, OTP/EOS audit, and sensitivity."""
    bench = results.get("benchmark_khademi_2009")
    assert bench is not None, "benchmark_khademi_2009 must be present in simulation_results.json"

    typo = bench.get("table4_typo_proof")
    assert typo is not None, "table4_typo_proof must be present"
    assert typo["apparent_delta_H_over_R"] == -3190.0
    assert abs(typo["true_delta_H_over_R"] - (-24703.95)) < 1.0

    sens = bench.get("eta_exo_sensitivity")
    assert sens is not None, "eta_exo_sensitivity must be present"
    for k in ("eta_1.0", "eta_0.7", "eta_0.5", "eta_0.35"):
        assert k in sens

    otp_eos = bench.get("otp_and_eos_audit")
    assert otp_eos is not None, "otp_and_eos_audit must be present in benchmark_khademi_2009"
    assert "eta_0.35" in otp_eos and "eta_1.0" in otp_eos and "eos_comparison" in otp_eos
