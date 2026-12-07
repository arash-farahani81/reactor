r"""
Automated consistency checker for the TCR manuscript.
Verifies that:
1. No unrendered template tags {{ ... }} exist.
2. No forbidden marketing/overstated terms, internal jargon, or stale hardcoded artifacts exist.
3. Mandatory engineering derivations and concepts are present.
4. LaTeX syntax integrity: line-by-line scan for balanced $ delimiters, strictly
   escaped \% inside math mode, and no non-ASCII en-dashes inside math mode.
5. Elsevier structural & formatting gates:
   - Single-paragraph Abstract <= 250 words
   - Highlights bullets strictly <= 85 characters each (including spaces)
   - 100% 1-to-1 citation bijection between body [1]-[N] and References
   - Sequential Tables 1-9, Figures 1-6 (in figures/), and numbered Equations (1)-(N)
6. Every simulated metric in TCR_Methanol_Cyclohexane_Manuscript.md strictly
   matches simulation_results.json.
7. Synchronization of simulation_summary.md with simulation_results.json.
"""

import json
import os
import re
import sys


def _pattern_present(text: str, pattern: str) -> bool:
    """Match plain-text or LaTeX-escaped variants of a formatted numeric metric."""
    alt_pct = pattern.replace("%", r"\%")
    alt_unit = (
        pattern.replace(" K", r"\text{ K}")
        .replace(" MW", r"\text{ MW}")
        .replace(" bar", r"\text{ bar}")
        .replace(" pp", r"\text{ pp}")
    )
    alt_both = (
        pattern.replace("%", r"\%")
        .replace(" K", r"\text{ K}")
        .replace(" MW", r"\text{ MW}")
        .replace(" bar", r"\text{ bar}")
        .replace(" pp", r"\text{ pp}")
    )
    return (
        pattern in text
        or alt_pct in text
        or alt_unit in text
        or alt_both in text
    )


def _require_key(mapping: dict, key: str, desc: str):
    if not isinstance(mapping, dict) or key not in mapping or mapping[key] is None:
        raise KeyError(
            f"Missing required simulation key '{desc}' in simulation_results.json. "
            "Re-run `python run_all.py` before running check_manuscript_consistency.py."
        )
    return mapping[key]


FORBIDDEN_PATTERNS = [
    ("Obsolete equilibrium constant '2.45e4'", r"2\.45e4|2\.45\s*\\times\s*10\^4"),
    ("Stale constant k_er = 2.20 W/(m*K)", r"k_\{?er\}?\s*[=≈~]\s*2\.20|2\.20\s*\\?text\{?W/\(m"),
    ("Stale Biot number Bi_h = 3.45 (from k_er=2.20)", r"Bi_h\s*=\s*3\.45"),
    ("Stale radial overshoot 3.98 K (from k_er=2.20)", r"3\.98\s*\\?text\{?\s*K\}?"),
    ("Stale ideal-gas underprediction claim (+3-6 pp)", r"\+3[-–]6\s*(?:%|percentage\s+points)|3[-–]6\s*percentage\s+points"),
    ("Forbidden overclaim term 'techno-economic'", r"techno[-\s]?economic"),
    ("Raw mermaid code block", r"```mermaid"),
]

INTERNAL_JARGON_PATTERNS = [
    ("Internal phase label 'Path A'", r"\bPath A\b"),
    ("Internal acronym 'SSOT'", r"\bSSOT\b"),
    ("Raw identifier 'use_dynamic_thiele'", r"use_dynamic_thiele"),
    ("Raw identifier 'ho_factor'", r"ho_factor"),
    ("Raw identifier 'kinetics_graaf_benchmark'", r"kinetics_graaf_benchmark"),
    ("Raw identifier 'khademi_literal'", r"khademi_literal"),
    ("Raw identifier 'khademi_thermo'", r"khademi_thermo"),
]


def _extract_section(text: str, heading: str) -> str:
    """Extract markdown section body between `## <heading>` and the next `## ` heading."""
    m = re.search(rf"^##\s+{re.escape(heading)}\s*$", text, flags=re.MULTILINE)
    if not m:
        return ""
    rest = text[m.end():]
    m_next = re.search(r"^##\s+", rest, flags=re.MULTILINE)
    return (rest[:m_next.start()] if m_next else rest).strip()


def _parse_citation_sequence(body_text: str) -> list[int]:
    """Return unique bracketed citation IDs [k] / [k1,k2] / [k1-k2] in strict first-appearance order."""
    seen: list[int] = []
    seen_set: set[int] = set()
    cleaned = re.sub(r"ORCID:\s*\[[^\]]*\]", " ", body_text)
    cleaned = re.sub(r"!?\[[^\]]*\]\([^\)]*\)", " ", cleaned)
    cleaned = re.sub(r"\$\$.*?\$\$", " ", cleaned, flags=re.DOTALL)
    cleaned = re.sub(r"\$[^\$\n]+\$", " ", cleaned)
    for grp in re.findall(r"(?<!\\)\[(\d+(?:\s*(?:,|-|–)\s*\d+)*)\]", cleaned):
        for part in re.split(r"\s*,\s*", grp.strip()):
            bounds = re.split(r"\s*[-–]\s*", part)
            if len(bounds) == 2:
                lo, hi = int(bounds[0]), int(bounds[1])
                nums = range(lo, hi + 1) if (hi >= lo and (hi - lo) <= 50) else ()
            elif len(bounds) == 1:
                nums = (int(bounds[0]),)
            else:
                nums = ()
            for n in nums:
                if n not in seen_set:
                    seen_set.add(n)
                    seen.append(n)
    return seen


def _parse_citation_tokens(body_text: str) -> set[int]:
    """Extract all numeric bracketed citation IDs [k] or [k1, k2] or [k1-k2] from prose/tables."""
    return set(_parse_citation_sequence(body_text))


def check_consistency(
    results_path: str = "simulation_results.json",
    manuscript_path: str = "TCR_Methanol_Cyclohexane_Manuscript.md",
    summary_path: str = "simulation_summary.md",
) -> None:
    with open(results_path, "r", encoding="utf-8") as f:
        res = json.load(f)

    with open(manuscript_path, "r", encoding="utf-8") as f:
        text = f.read()

    errors = []

    # 1. Check for unrendered template tags
    unrendered = re.findall(r"\{\{.*?\}\}", text)
    if unrendered:
        errors.append(f"Found unrendered template tags: {unrendered}")

    # 2. Check for forbidden misleading terms, stale artifacts & internal jargon
    text_lower = text.lower()
    if "multi-scale" in text_lower:
        errors.append("Forbidden term 'multi-scale' found in manuscript (must use 1D pseudo-homogeneous).")
    if "green hydrogen" in text_lower:
        errors.append("Unqualified 'green hydrogen' found in manuscript (must specify hydrocarbon/LOHC dehydrogenation co-product).")
    if "high-purity hydrogen" in text_lower:
        errors.append("Forbidden overstated claim 'high-purity hydrogen' found in manuscript (must use 'H2-rich reformate stream').")
    if "chemical-grade benzene" in text_lower:
        errors.append("Forbidden overstated claim 'chemical-grade benzene' found in manuscript (must use 'co-produced benzene').")

    for label, pat in FORBIDDEN_PATTERNS:
        if re.search(pat, text, flags=re.IGNORECASE):
            errors.append(f"Stale/forbidden artifact found in manuscript: {label}.")

    for label, pat in INTERNAL_JARGON_PATTERNS:
        if re.search(pat, text):
            errors.append(f"Internal jargon found in manuscript: {label}.")

    # 2b. Check for duplicate sign typography (++ or +-)
    dup_signs = re.findall(r"(?:\+\+|\+-)\d", text)
    if dup_signs:
        errors.append(f"Duplicate sign typography detected in manuscript: {dup_signs}")

    # 3. Check for mandatory engineering derivations & concepts
    required_concepts = [
        ("Wassiljewa variable fluid thermal conductivity", "wassiljewa"),
        ("Le Chatelier equilibrium conversion bound", "le chatelier"),
        ("Van Heerden thermal capacity ratio C = 0.340", "0.340"),
        ("Unified dynamic Bauer-Schluender k_er", "bauer"),
        ("Optimal Temperature Profile (OTP) ceiling", "optimal temperature profile"),
        ("Real-gas Peng-Robinson EOS audit", "peng"),
        ("CMR boiling-water steam generation credit", "steam"),
        ("Downstream extractive distillation reboiler duty", "extractive distillation"),
        ("Downstream PSA hydrogen purification work", "psa"),
        ("Upward-flow bed-lifting ratio & hold-down grid", "bed-lifting"),
        ("Hold-down grid hydraulic mitigation", "hold-down grid"),
        ("Industrial operability & scope limitations", "industrial operability"),
        ("Extractive distillation literature basis (Qin et al.)", "qin et al."),
        ("Nomenclature section", "## nomenclature"),
        ("CRediT Authorship Contribution Statement", "## credit authorship contribution statement"),
        ("Declaration of Competing Interest", "## declaration of competing interest"),
        ("Funding section", "## funding"),
        ("Data and Code Availability", "## data and code availability"),
    ]
    for name, snippet in required_concepts:
        if snippet not in text_lower:
            errors.append(f"Missing mandatory concept/section in manuscript: {name} ('{snippet}' not found).")

    # 3b. Elsevier Highlights (<= 85 chars each) & Abstract (single paragraph, <= 250 words)
    highlights_sec = _extract_section(text, "Highlights")
    highlight_lines = [ln.strip() for ln in highlights_sec.splitlines() if ln.strip().startswith("- ") and ln.strip() != "---"]
    if not (3 <= len(highlight_lines) <= 5):
        errors.append(f"Highlights must have 3-5 bullets, found {len(highlight_lines)}.")
    for idx, hline in enumerate(highlight_lines, start=1):
        bullet_txt = hline[2:].strip()
        if len(bullet_txt) > 85:
            errors.append(f"Highlight {idx} exceeds 85 characters ({len(bullet_txt)} chars): '{bullet_txt}'")

    abstract_sec = re.sub(r"\n---\s*$", "", _extract_section(text, "Abstract")).strip()
    abstract_paras = [p.strip() for p in re.split(r"\n\s*\n", abstract_sec) if p.strip()]
    if len(abstract_paras) != 1:
        errors.append(f"Abstract must be a single paragraph, found {len(abstract_paras)} paragraphs.")
    abstract_words = re.findall(r"\S+", abstract_sec)
    if not (150 <= len(abstract_words) <= 250):
        errors.append(f"Abstract word count must be 150-250 words, found {len(abstract_words)} words.")

    # 3c. Citation bijection & strict first-appearance sequential order [1, 2, ..., N]
    ref_match = re.search(r"^##\s+8\.\s+References\s*$", text, flags=re.MULTILINE)
    if not ref_match:
        errors.append("Missing '## 8. References' section.")
    else:
        body_part = text[:ref_match.start()]
        refs_part = text[ref_match.end():]
        ref_nums = [int(n) for n in re.findall(r"^(\d+)\.\s+", refs_part, flags=re.MULTILINE)]
        expected_seq = list(range(1, len(ref_nums) + 1))
        if ref_nums != expected_seq:
            errors.append(f"References are not numbered sequentially 1..N: {ref_nums}")
        ref_set = set(ref_nums)
        cited_seq = _parse_citation_sequence(body_part)
        cited_set = set(cited_seq)
        uncited = sorted(ref_set - cited_set)
        orphan = sorted(cited_set - ref_set)
        if uncited:
            errors.append(f"Uncited references in References list: {uncited}")
        if orphan:
            errors.append(f"Orphan citation numbers in body text not in References: {orphan}")
        if cited_seq != expected_seq:
            errors.append(
                f"In-text citations are not in strict first-appearance sequential order 1..{len(expected_seq)}: {cited_seq}"
            )

    # 3c-bis. Strict 3-column Nomenclature table row integrity check (catches unescaped '|' pipes)
    nom_sec = _extract_section(text, "Nomenclature")
    for nom_idx, nom_line in enumerate(nom_sec.splitlines(), start=1):
        ln_strip = nom_line.strip()
        if ln_strip.startswith("|"):
            cells = re.split(r"(?<!\\)\|", ln_strip.strip("|"))
            if len(cells) != 3:
                errors.append(
                    f"Nomenclature table row {nom_idx} must have strictly 3 columns, found {len(cells)}: {ln_strip}"
                )

    # 3d. Sequential Tables 1-9, Figures 1-6 in figures/, and Equations (1)-(N)
    table_nums = [int(n) for n in re.findall(r"^\*\*Table\s+(\d+)\.\*\*", text, flags=re.MULTILINE)]
    if table_nums != list(range(1, 10)):
        errors.append(f"Tables must be sequentially captioned Tables 1..9, found {table_nums}")

    fig_imgs = re.findall(r"!\[Figure\s+(\d+):[^\]]*\]\(([^)]+)\)", text)
    fig_nums = [int(n) for n, _ in fig_imgs]
    if fig_nums != list(range(1, 7)):
        errors.append(f"Figures must be sequentially numbered Figures 1..6, found {fig_nums}")
    for fnum, fpath in fig_imgs:
        if not fpath.startswith("figures/"):
            errors.append(f"Figure {fnum} image link must point to 'figures/', found '{fpath}'")

    eq_tags = [int(n) for n in re.findall(r"\\tag\{(\d+)\}", text)]
    if not eq_tags or eq_tags != list(range(1, len(eq_tags) + 1)):
        errors.append(f"Display equations must have sequential \\tag{{1}}..{{N}}, found {eq_tags}")

    # 4. LaTeX syntax gate handling both single-line and multi-line $$...$$ math blocks
    for block in re.findall(r"\$\$(.*?)\$\$", text, flags=re.DOTALL):
        if re.search(r"(?<!\\)%", block):
            errors.append(f"Unescaped '%' found inside display math block: '$${block}$$'")
        if "\u2013" in block:
            errors.append(f"Non-ASCII en-dash found inside display math block: '$${block}$$'")

    text_no_display = re.sub(r"\$\$.*?\$\$", "", text, flags=re.DOTALL)
    for line_idx, line_str in enumerate(text_no_display.splitlines(), start=1):
        if line_str.count("$") % 2 != 0:
            errors.append(f"Line {line_idx}: Odd number of '$' math delimiters: {line_str.strip()}")

        for block in re.findall(r"\$([^\$\n]+)\$", line_str):
            if re.search(r"(?<!\\)%", block):
                errors.append(f"Line {line_idx}: Unescaped '%' found inside inline math: '${block}$'")
            if "\u2013" in block:
                errors.append(f"Line {line_idx}: Non-ASCII en-dash found inside inline math: '${block}$'")

    # 5. Exact numerical consistency checks against simulation_results.json
    cmr_base = _require_key(res, "conventional_baseline", "conventional_baseline")
    cmr_opt = _require_key(res, "conventional_optimized", "conventional_optimized")
    co = _require_key(res, "cocurrent_baseline", "cocurrent_baseline")
    counter = _require_key(res, "countercurrent_baseline", "countercurrent_baseline")
    knee = _require_key(res, "tcr_nsga2_optimum", "tcr_nsga2_optimum")
    duties = _require_key(res, "process_thermal_duties", "process_thermal_duties")
    bench = _require_key(res, "benchmark_khademi_2009", "benchmark_khademi_2009")
    otp_audit = _require_key(bench, "otp_and_eos_audit", "benchmark_khademi_2009.otp_and_eos_audit")
    otp_035 = _require_key(otp_audit, "eta_0.35", "otp_and_eos_audit.eta_0.35")
    otp_100 = _require_key(otp_audit, "eta_1.0", "otp_and_eos_audit.eta_1.0")
    eos_cmp = _require_key(otp_audit, "eos_comparison", "otp_and_eos_audit.eos_comparison")
    bench_cmr = _require_key(bench, "simulation_cmr", "benchmark_khademi_2009.simulation_cmr")
    bench_tcr = _require_key(bench, "simulation_tcr_thermo", "benchmark_khademi_2009.simulation_tcr_thermo")
    bench_lit = _require_key(bench, "simulation_tcr_literal", "benchmark_khademi_2009.simulation_tcr_literal")

    knee_vars = _require_key(knee, "decision_variables", "tcr_nsga2_optimum.decision_variables")
    eos_diff = float(_require_key(eos_cmp, "diff_pct_points", "eos_comparison.diff_pct_points"))
    eos_diff_str = f"{'+' if eos_diff >= 0.0 else ''}{eos_diff:.2f}"

    checks = [
        ("Locked syngas feed rate", f"{float(_require_key(knee_vars, 'F_exo_mol_s', 'knee.F_exo_mol_s')):.3f}"),
        ("CMR baseline Eq.28 yield", f"{float(cmr_base['yield_khademi_eq28']):.2f}%"),
        ("CMR baseline net yield", f"{float(cmr_base['yield_net_COx']):.2f}%"),
        ("CMR baseline daily ton", f"{float(cmr_base['daily_meoh_ton']):.2f}"),
        ("CMR baseline peak T", f"{float(cmr_base['T_max_exo']):.1f} K"),
        ("CMR baseline centerline T", f"{float(cmr_base['T_centerline_max']):.1f} K"),
        ("CMR baseline steam credit", f"{float(cmr_base['cmr_steam_credit_MW']):.2f} MW"),
        ("CMR opt Eq.28 yield", f"{float(cmr_opt['yield_khademi_eq28']):.2f}%"),
        ("CMR opt net yield", f"{float(cmr_opt['yield_net_COx']):.2f}%"),
        ("CMR opt daily ton", f"{float(cmr_opt['daily_meoh_ton']):.2f}"),
        ("CMR opt peak T", f"{float(cmr_opt['T_max_exo']):.1f} K"),
        ("CMR opt centerline T", f"{float(cmr_opt['T_centerline_max']):.1f} K"),
        ("CMR opt dynamic k_er", f"{float(cmr_opt['k_er_mean']):.2f}"),
        ("CMR opt steam credit", f"{float(cmr_opt['cmr_steam_credit_MW']):.2f} MW"),
        ("TCR Co-current Eq.28 yield", f"{float(co['yield_khademi_eq28']):.2f}%"),
        ("TCR Co-current net yield", f"{float(co['yield_net_COx']):.2f}%"),
        ("TCR Co-current benzene ton", f"{float(co['daily_benzene_ton']):.2f}"),
        ("TCR Co-current H2 ton", f"{float(co['daily_h2_ton']):.2f}"),
        ("TCR Co-current bed-lifting ratio", f"{float(co['bed_lifting_ratio']):.2f}"),
        ("TCR Counter-current Eq.28 yield", f"{float(counter['yield_khademi_eq28']):.2f}%"),
        ("TCR Counter-current net yield", f"{float(counter['yield_net_COx']):.2f}%"),
        ("TCR Counter-current benzene ton", f"{float(counter['daily_benzene_ton']):.2f}"),
        ("TCR Counter-current H2 ton", f"{float(counter['daily_h2_ton']):.2f}"),
        ("TCR Counter-current bed-lifting ratio", f"{float(counter['bed_lifting_ratio']):.2f}"),
        ("TCR Knee Eq.28 yield", f"{float(knee['yield_khademi_eq28']):.2f}%"),
        ("TCR Knee net yield", f"{float(knee['yield_net_COx']):.2f}%"),
        ("TCR Knee daily ton", f"{float(knee['daily_meoh_ton']):.2f}"),
        ("TCR Knee benzene ton", f"{float(knee['daily_benzene_ton']):.2f}"),
        ("TCR Knee H2 ton", f"{float(knee['daily_h2_ton']):.2f}"),
        ("TCR Knee peak T", f"{float(knee['T_max_exo']):.1f} K"),
        ("TCR Knee centerline T", f"{float(knee['T_centerline_max']):.1f} K"),
        ("TCR Knee dynamic k_er", f"{float(knee['k_er_mean']):.2f}"),
        ("TCR Knee bed-lifting ratio", f"{float(knee['bed_lifting_ratio']):.2f}"),
        ("TCR Knee bed weight bar", f"{float(knee['bed_weight_bar']):.3f}"),
        ("Baseline TCR total feed preheat duty", f"{float(duties['total_feed_preheat_duty_MW']):.2f} MW"),
        ("TCR Knee feed preheat duty", f"{float(knee['total_feed_preheat_duty_MW']):.2f} MW"),
        ("TCR Knee extractive distillation reboiler", f"{float(knee['Q_reboiler_sep_MW']):.2f} MW"),
        ("TCR Knee PSA H2 work", f"{float(knee['W_psa_H2_MW']):.2f}"),
        ("Benchmark CMR Eq.28 yield", f"{float(bench_cmr['yield_pct']):.2f}%"),
        ("Benchmark CMR net yield", f"{float(bench_cmr['yield_net_pct']):.2f}%"),
        ("Benchmark OTCR thermo Eq.28 yield", f"{float(bench_tcr['yield_pct']):.2f}%"),
        ("Benchmark OTCR thermo net yield", f"{float(bench_tcr['yield_net_pct']):.2f}%"),
        ("Benchmark OTCR literal Eq.28 yield", f"{float(bench_lit['yield_pct']):.2f}%"),
        ("Benchmark OTCR literal net yield", f"{float(bench_lit['yield_net_pct']):.2f}%"),
        ("OTP ceiling net yield (eta=0.35)", f"{float(otp_035['otp_yield_net']):.2f}%"),
        ("Best isothermal net yield (eta=0.35)", f"{float(otp_035['best_isothermal_yield_net']):.2f}%"),
        ("OTP ceiling net yield (eta=1.0)", f"{float(otp_100['otp_yield_net']):.2f}%"),
        ("EOS audit ideal net yield", f"{float(eos_cmp['yield_net_ideal']):.2f}%"),
        ("EOS audit real PR-EOS net yield", f"{float(eos_cmp['yield_net_real_eos']):.2f}%"),
        ("EOS audit delta pp", eos_diff_str),
    ]

    eos_cmr_kphi = eos_cmp.get("cmr_optimized", {}).get("pr_eos_kphi_z_only", {})
    if "yield_net_COx" in eos_cmr_kphi:
        checks.append(("EOS CMR K_phi+Z net yield", f"{float(eos_cmr_kphi['yield_net_COx']):.2f}%"))
    eos_tcr_full = eos_cmp.get("tcr_knee", {}).get("pr_eos_full_fugacity", {})
    if "yield_net_COx" in eos_tcr_full:
        checks.append(("EOS TCR Knee full-fugacity net yield", f"{float(eos_tcr_full['yield_net_COx']):.2f}%"))
    ble = res.get("battery_limit_energy", {})
    if "fehe_recovered_cmr_MW" in ble:
        checks.append(("FEHE recovered CMR", f"{float(ble['fehe_recovered_cmr_MW']):.2f}"))
        checks.append(("FEHE recovered TCR", f"{float(ble['fehe_recovered_tcr_MW']):.2f}"))
        checks.append(("Shell flash C6 vapor slip", f"{float(ble['shell_flash_c6_vapor_slip_pct']):.2f}%"))
        checks.append(("PSA 3-stage adiabatic full co-feed", f"{float(ble['psa_3stage_adiabatic_full_cofeed_MW']):.2f}"))

    for label, pattern in checks:
        if not _pattern_present(text, pattern):
            errors.append(f"Missing expected value for {label}: '{pattern}' not found in manuscript.")

    sens = res.get("sensitivity_analysis", {})
    eta_sweep = sens.get("eta_sweep")
    if isinstance(eta_sweep, list):
        for rec in eta_sweep:
            y_str = f"{float(rec['yield_meoh']):.2f}%"
            if not _pattern_present(text, y_str):
                errors.append(f"Missing eta_sweep yield ({rec['eta']}): '{y_str}' not found in manuscript.")

    ho_sweep = sens.get("ho_sensitivity")
    if isinstance(ho_sweep, list):
        for rec in ho_sweep:
            for field, fmt in [
                ("yield_net_COx", "{:.2f}%"),
                ("X_CH", "{:.2f}%"),
                ("T_max_exo", "{:.1f} K"),
                ("Q_wall_total_MW", "{:.2f}"),
            ]:
                if field in rec:
                    val_str = fmt.format(float(rec[field]))
                    if not _pattern_present(text, val_str):
                        errors.append(
                            f"Missing ho_sensitivity {field} (ho_factor={rec.get('ho_factor')}): '{val_str}' not found in manuscript."
                        )

    if "shell_catalyst_mass_ton" in knee:
        cat_str = f"{float(knee['shell_catalyst_mass_ton']):.2f}"
        if cat_str not in text:
            errors.append(f"Missing knee shell_catalyst_mass_ton: '{cat_str}' not found in manuscript.")
    if "shell_pt_inventory_kg_min" in knee and "shell_pt_inventory_kg_max" in knee:
        pt_min_str = f"{float(knee['shell_pt_inventory_kg_min']):.1f}"
        pt_max_str = f"{float(knee['shell_pt_inventory_kg_max']):.1f}"
        if pt_min_str not in text or pt_max_str not in text:
            errors.append(f"Missing knee shell Pt inventory range: '{pt_min_str}'–'{pt_max_str}' not found in manuscript.")
    if "picard_iterations" in counter:
        it_n = int(counter["picard_iterations"])
        if f"${it_n}$ iterations" not in text and f"{it_n} iterations" not in text:
            errors.append(f"Missing countercurrent_baseline picard_iterations: '${it_n}$ iterations' not found in manuscript.")

    # 5b. JSON Physics Invariant Gates (clamp_violations==0, enthalpy <0.5%, T_radial_max <= 535.0 K)
    for reg_key in ("conventional_baseline", "conventional_optimized", "cocurrent_baseline", "countercurrent_baseline", "tcr_nsga2_optimum"):
        reg = res[reg_key]
        if int(reg.get("clamp_violations", -1)) != 0:
            errors.append(f"JSON invariant breach: {reg_key}.clamp_violations = {reg.get('clamp_violations')} != 0")
        if float(reg.get("enthalpy_err_tube_pct", 999.0)) >= 0.5:
            errors.append(f"JSON invariant breach: {reg_key}.enthalpy_err_tube_pct = {reg.get('enthalpy_err_tube_pct')} >= 0.5%")
        if "enthalpy_err_shell_pct" in reg and reg["enthalpy_err_shell_pct"] is not None:
            if float(reg["enthalpy_err_shell_pct"]) >= 0.5:
                errors.append(f"JSON invariant breach: {reg_key}.enthalpy_err_shell_pct = {reg['enthalpy_err_shell_pct']} >= 0.5%")

    for bkey in ("simulation_cmr", "simulation_tcr_thermo", "simulation_tcr_literal"):
        if int(bench[bkey].get("clamp_violations", -1)) != 0:
            errors.append(f"JSON invariant breach: benchmark.{bkey}.clamp_violations != 0")

    for opt_key in ("conventional_optimized", "tcr_nsga2_optimum", "nsga2_pareto_max_meoh"):
        opt_blk = _require_key(res, opt_key, opt_key)
        t_rad = float(_require_key(opt_blk, "T_radial_max", f"{opt_key}.T_radial_max"))
        if t_rad > 535.0:
            errors.append(f"JSON invariant breach: {opt_key}.T_radial_max = {t_rad:.4f} K > 535.0 K")

    eos_reopt_blk = _require_key(eos_cmp.get("cmr_optimized", {}), "pr_eos_full_fugacity_constrained", "eos_cmr_reopt")
    t_rad_eos_cmr = float(_require_key(eos_reopt_blk, "T_radial_max_reopt_K", "eos_reopt.T_radial_max_reopt_K"))
    if t_rad_eos_cmr > 535.0:
        errors.append(f"JSON invariant breach: PR-EOS constrained CMR_opt T_radial_max = {t_rad_eos_cmr:.4f} K > 535.0 K")

    t_cl_eos_tcr = float(_require_key(eos_cmp.get("tcr_knee", {}).get("pr_eos_full_fugacity", {}), "T_centerline_max", "eos_tcr_full.T_centerline_max"))
    if t_cl_eos_tcr > 535.0:
        errors.append(f"JSON invariant breach: PR-EOS TCR knee T_centerline_max = {t_cl_eos_tcr:.4f} K > 535.0 K")

    # 6. Check simulation_summary.md synchronization
    if os.path.exists(summary_path):
        with open(summary_path, "r", encoding="utf-8") as f:
            summary_text = f.read()
        summary_checks = [
            ("Summary CMR baseline MeOH t/d", f"{float(cmr_base['daily_meoh_ton']):.2f}"),
            ("Summary CMR opt MeOH t/d", f"{float(cmr_opt['daily_meoh_ton']):.2f}"),
            ("Summary Co-current MeOH t/d", f"{float(co['daily_meoh_ton']):.2f}"),
            ("Summary Counter-current MeOH t/d", f"{float(counter['daily_meoh_ton']):.2f}"),
            ("Summary Knee MeOH t/d", f"{float(knee['daily_meoh_ton']):.2f}"),
            ("Summary Knee Benzene t/d", f"{float(knee['daily_benzene_ton']):.2f}"),
            ("Summary Knee H2 t/d", f"{float(knee['daily_h2_ton']):.2f}"),
        ]
        for label, val in summary_checks:
            if val not in summary_text:
                errors.append(f"Discrepancy in simulation_summary.md: '{val}' ({label}) not found.")

    if errors:
        print("❌ Manuscript Consistency Check FAILED:")
        for e in errors:
            print(f"  - {e}")
        sys.exit(1)
    else:
        print(
            f"✓ Manuscript Consistency Check PASSED! "
            f"(Abstract={len(abstract_words)} words, Highlights={len(highlight_lines)}<=85 chars, "
            f"Refs=1..{len(ref_nums)} bijection, Tables=1..9, Figures=1..6, Eqs=1..{len(eq_tags)})"
        )


if __name__ == "__main__":
    check_consistency()
