# Pre-Submission Swarm Audit: Coupled Methanol–Cyclohexane Thermochemical Reactor (TCR)

**Repository:** `c:\Users\arash\Desktop\reactor` (`HEAD 7b97277`)  
**Target Manuscript:** `TCR_Methanol_Cyclohexane_Manuscript.md` (369 lines, 9,022 words)  
**Target Journals:** *International Journal of Hydrogen Energy* (IJHE) / *Chemical Engineering and Processing – Process Intensification* (CEP-PI)  
**Audit Scope:** 10 independent read-only specialist audits (Board Messages `#13, #15, #16, #17, #18, #19, #21, #23, #27, #31`)

---

## 1. Executive Pre-Submission Verdict

### Editorial Decision: **HOLD FOR MAJOR FIXES (Reject-and-Resubmit Risk Without Remediation)**

While the core numerical engineering—benchmark forensics against Khademi et al. (2009), the 5-node Optimal Temperature Profile (OTP) ceiling vs. equal-throughput Conventional Methanol Reactor (CMR), and First-Law energy-quality segregation (`MW_th` vs. `MW_cw` vs. `MW_e`)—is reproducible from `simulation_results.json` and passes the existing 15-test gate (`pytest tests/`, 177.52 s) and `check_manuscript_consistency.py`, the package is **not ready for Elsevier submission or public GitHub release**.

Specifically, four classes of blocking issues invalidate submission as-is:
1. **Equation-to-Code Physics Mismatches:** The manuscript prints full-fugacity ($f_i = \phi_i y_i P$) VBF kinetics (whereas `tcr/kinetics.py` applies $K_\phi$ only in $K_{\text{eq}}$ and `config.yaml` sets `use_real_gas_eos: false` for all primary runs), claims "unified dynamic Bauer–Schlünder $k_{er}$" while `tcr/solvers.py` still hardcodes `k_er = 2.20 W/(m·K)` in every production ODE RHS and `sol.T_centerline_arr`, misstates $Pe_{hr} = 11.9432$ vs. coded `9.0`, falsely claims tube-side Wassiljewa conductivity (`Kg_exo = 0.12` constant), and prints a thin-wall hoop-stress equation alongside a thick-wall Lamé result for an inconsistent steel grade.
2. **Elsevier Structural & Formatting Blockers:** Placeholder author block, 677-word numbered Abstract (vs. 150–250 word single paragraph), missing Highlights, Graphical Abstract, Nomenclature, CRediT, Competing Interests, and Data/Code Availability, raw ```` ```mermaid ```` diagram, zero numbered equations, and 9 tables with missing/colliding captions.
3. **Unaddressed Reviewer #2 Scope Vulnerabilities:** Unoptimized counter-current TCR (`optimize_both_modes` exists but was not run), artificial `530 K` CMR upper bound leaving `+0.41` to `+0.49 pp` untapped, unpinched `+48.38 MW_th` battery-limit duty (plus Table 8 misattributing the `24.13 MW_th` knee preheat as "baseline TCR"), unsourced shell-side $h_o$ correlation (`0.20 Re_p^0.75 Pr^(1/3)`), and `DELTA_S_R_298['ch']` anchored to `355.774` instead of claimed NIST `362.96 J/(mol·K)`.
4. **Dossier Bugs & Repository/Copyright Hygiene:** `build_ai_dossier.py` suffers from a 14-vs-15 state-vector off-by-one bug and fabricated hardcodes, while copyrighted `khademi2009.pdf` / `khademi2009_extracted.txt` and internal swarm/course provenance files are tracked in git.

### Summary Scorecard & Finding Counts

| Agent | Role (Board Seq) | Verdict / Key Scope | Raw `[P0]` | Raw `[P1]` | Raw `[P2]` | `[PASS]` |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: |
| **1** | Kinetics & Stoichiometry (`#21`) | VBF/Graaf/Itoh laws, 3-to-2 map, PR-EOS fugacity parity | 1 | 2 | 3 | 4 |
| **2** | Thermodynamics & PR-EOS (`#19`) | Kirchhoff/van 't Hoff, PR-EOS $\phi_i$/$K_\phi$, $\Delta S_{r,298}^{\circ}$ | 1 | 1 | 3 | 3 |
| **3** | Transport & Hydraulics (`#23`) | $k_{er}$, Wassiljewa, $h_i$/$h_o$, Ergun/Eisfeld, hoop stress | 2 | 7* | 4 | 3 |
| **4** | Khademi Benchmark & Citations (`#17`) | Khademi Tables 1–9, attribution, 16-ref bijection | 0 | 4 | 4 | 4 |
| **5** | Optimization, OTP & Robustness (`#31`) | CMR/TCR bounds, OTP 5/7/9 nodes, Picard uniqueness | 0 | 2 | 1 | 3 |
| **6** | Energy, Battery-Limit & Economics (`#13`) | First-Law audit, HEN/FEHE pinch, flash VLE, PSA, distillation | 0 | 4 | 4 | 3 |
| **7** | Complete SSOT, Prose & Formatting (`#18`) | `build_manuscript.py` parity, equations, tables, prose | 5 | 7 | 4 | 1 |
| **8** | Visual & Figure Quality (`#27`) | 5 PNG/PDF figures (600 DPI), subplot overlaps, `preview_server` | 0 | 3 | 4 | 2+ |
| **9** | Software Architecture, Tests & Hygiene (`#15`) | `pytest` (15/15), `build_ai_dossier.py`, coverage, git hygiene | 3 | 9 | 4 | 1 |
| **10** | Harsh Associate Editor & Reviewer #2 (`#16`) | Overreach audit, Top 5 R2 criticisms, Elsevier readiness | 11 | 6 | 1 | 0 |
| **Total Raw** | **All 10 Agents** | **Sum of unmerged agent-reported items** | **23** | **45** | **32** | — |
| **Deduplicated** | **Master Registry (Sec. 2)** | **Unique cross-agent findings (highest severity kept)** | **12** | **21** | **9** | — |

*\*Agent 3's header summary reports `7 [P1 - MAJOR]`; its body contains 8 P1 sub-bullets across Sections 1–4 (grouping the two Section 4 mechanical bullets).*

---

## 2. Master Deduplicated Findings Registry

### Cross-Agent Deduplication Map (Raw -> Unique IDs)
- **`P0-01`**: A1-P0#1, A2-P0#1, A7-P2#4(part), A10-P0#1
- **`P0-02`**: A1-P1#1(part), A3-P0#1, A7-P1#2, A9-P1#3, A10-P0#2(part)
- **`P0-03`**: A3-P1#1, A7-P0#5, A10-P0#2(part)
- **`P0-04`**: A3-P0#2, A7-P1#1(part), A10-P0#3
- **`P0-05`**: A3-P1#7/#8, A4-P2#2(part), A7-P0#4, A10-P1#4
- **`P0-06`**: A7-P0#1, A10-P0#10
- **`P0-07`**: A7-P0#2, A10-P0#11
- **`P0-08`**: A7-P0#3, A10-P0#4, A10-P0#6, A10-P0#7, A10-P0#8
- **`P0-09`**: A10-P0#5
- **`P0-10`**: A10-P0#9
- **`P0-11`**: A9-P0#1, A9-P0#2
- **`P0-12`**: A9-P0#3

---

### 2.1 Critical Blockers (`[P0 - BLOCKER]` — 12 Unique Items)

#### `P0-01` — PR-EOS Kinetic Equation-to-Code Parity Mismatch & Incomplete Real-Gas Audit
- **Reported By:** Agent 1 (`#21`), Agent 2 (`#19`), Agent 7 (`#18`), Agent 10 (`#16`)
- **Affected Files:** `tcr/kinetics.py:189-233`, `tcr/solvers.py:385-391`, `tcr/thermo.py:566`, `tcr/benchmark.py:207`, `config.yaml:198`, `TCR_Methanol_Cyclohexane_Manuscript.md:10, 17, 32, 95-97, 260-267, 348`
- **Consolidated Evidence & Numeric Proof:**
  1. `config.yaml:198` sets `use_real_gas_eos: false` for **all** baseline, optimized CMR, TCR, OTP, and NSGA-II runs; PR-EOS is only toggled on for a single post-hoc CMR check (`tcr/benchmark.py:207`), contradicting Abstract `L10` (*"coupled with ... Peng–Robinson real-gas fugacities"*).
  2. Manuscript `L95-97` writes VBF $r_{\text{MeOH}}$ and $r_{\text{RWGS}}$ entirely in component fugacities $f_i = \phi_i y_i P$ (numerator prefactors $f_{\text{CO}_2} f_{\text{H}_2}$ and $f_{\text{CO}_2}$, equilibrium quotients, and LHHW denominator $1 + K_{\text{ad},1} f_{\text{H}_2\text{O}}/f_{\text{H}_2} + K_{\text{ad},2}\sqrt{f_{\text{H}_2}} + K_{\text{ad},3} f_{\text{H}_2\text{O}}$), and Table 4 (`L265`) / `L267` explicitly claim PR-EOS *"shifts the relative adsorption terms ($K_{\text{ad},1} f_{\text{H}_2\text{O}}/f_{\text{H}_2} + K_{\text{ad},3} f_{\text{H}_2\text{O}}$) in the VBF kinetic denominator."*
  3. In code (`tcr/kinetics.py:189-220`), `p = y_safe * P_bar` **never** multiplies by $\phi_i$ in `df1`, `df2`, or `denom`. PR-EOS enters **only** in `calc_keq1`/`calc_keq2` (`:209-210`, dividing $K_{\text{ideal}}$ by $K_\phi$) and `Z` in Ergun `dP` (`tcr/solvers.py:386`, `<0.0006 pp` effect). Also $k_{ij} = 0$ (`tcr/thermo.py:566`) is undisclosed for polar $\text{CH}_3\text{OH}/\text{H}_2\text{O}+\text{H}_2$.
  4. **Python Proof (`76.98 bar`, `eta_exo=0.35`, VBF):**
     - Point rates at `T=530.0 K`, `y0`: Ideal `r_meoh=9.330826e-02, r_rwgs=7.568676e-02`; Code PR-EOS (`K_phi` only) `9.332227e-02, 7.580293e-02`; Manuscript verbatim `Full f=phi*p` `9.179969e-02, 7.410265e-02 mol/(kg_cat·s)`.
     - `CMR_opt (530.00 K, 520.00 K)`: Ideal `30.690098%` | Code (`K_phi`+`Z`): `30.815889%` (**`+0.125791 pp`**) | Code (`Z=1`): `30.816449%` (`+0.126351 pp`) | **True Full-Fugacity `f_i`**: `32.923938%` (**`+2.233840 pp`**, **17.8× larger** than `+0.13 pp`, because $\phi_{\text{H}_2\text{O}} \approx 0.890\text{–}0.917 < 1$ and $\phi_{\text{H}_2} \approx 1.022\text{–}1.026$ shrink `denom^3` by $1.19\text{–}1.28\times$ and boost $r_{\text{MeOH}}$ by `+24%` to `+70%`).
     - `(500.26 K, 517.83 K)`: Ideal `29.898129%` | Code (`K_phi`+`Z`): `29.732746%` (**`-0.165383 pp`**) | **True Full-Fugacity `f_i`**: `32.043270%` (**`+2.145141 pp`**, positive rather than negative).
     - `TCR_knee` with `use_real_gas_eos=True`: **`-0.087 pp`** (`29.84% -> 29.75%`) — omitted from Manuscript `L262-267`.
- **Remediation:** Decide between (A) implementing `f_i = phi_i * p_i` in all terms of `kinetics_vbf_production` (and reporting the resulting ~`+2.2 pp` shift) or (B) keeping ideal-pressure LHHW kinetics with $K_\phi$-corrected equilibrium and $Z$-corrected Ergun $\Delta P$, rewriting Manuscript `L95-97`, `L265-267` to state that explicitly, disclosing `use_real_gas_eos: false` in primary runs (`L10, L17`), and adding `TCR_knee` (`-0.087 pp`), `500/518 K` (`-0.165 pp`), $\phi_i$/$K_\phi$, and $k_{ij}=0$ details.

#### `P0-02` — Active Hardcoded `k_er = 2.20 W/(m·K)` in Production Solvers & Centerline Validation Overreach
- **Reported By:** Agent 1 (`#21`), Agent 3 (`#23`), Agent 7 (`#18`), Agent 9 (`#15`), Agent 10 (`#16`)
- **Affected Files:** `tcr/solvers.py:50-52, 199, 353, 420, 468, 567, 638, 848`, `tcr/metrics.py:110, 118-173`, `tcr/benchmark.py:103`, `TCR_Methanol_Cyclohexane_Manuscript.md:10, 16, 35, 66-71, 246, 347`
- **Consolidated Evidence & Numeric Proof:**
  1. `calc_tube_kinetics_radial_quadrature` (`tcr/solvers.py:50-52`) computes `delta_T_rad = q_v * R_in^2 / (8 * k_er)` with **hardcoded `k_er = 2.20` W/(m·K)** inside every production ODE RHS (`solve_conventional:353`, `solve_cocurrent:468`, `solve_countercurrent:638`, `cross_check_countercurrent_bvp:199`), whereas `tcr/metrics.py:118-173` uses dynamic Bauer–Schlünder `k_er ≈ 11.3 W/(m·K)` and `tcr/benchmark.py:103` (OTP) bypasses radial quadrature completely.
  2. At `530 K, 76.98 bar` inlet (`q_v = 2,807,551 W/m^3`), `k_er = 2.20` produces `dT_rad = 57.59 K` (vs. `10.88 K` with dynamic `k_er = 11.65 W/(m·K)`), placing Gauss nodes at `563.25 K` / `496.75 K` and distorting `r_meoh` (`0.088734` vs. bulk `0.093308`, `-4.90%`) and `r_rwgs` (`0.179235` vs. `0.075687`, **`+136.8%` RWGS distortion at `z=0`**).
  3. Replacing `k_er = 2.20` in `solvers.py:51` with dynamic `calc_ker(..., Pe_hr=9.0)` shifts:
     - `CMR_opt (530/520 K)`: `Y_net` `30.6901% -> 30.9030%` (**`+0.2129 pp`**), `T_max` `530.000 -> 530.595 K` (breaches `530.0 K`).
     - `CMR_base (503.15/503.15 K)`: `Y_net` `20.8716% -> 20.9400%` (`+0.068 pp`), `T_max` `507.055 -> 507.311 K`.
     - `TCR_knee`: `Y_net` `29.8380% -> 30.1745%` (**`+0.337 pp`**), `T_max` `530.072 -> 530.598 K`, `T_cl` `530.897 -> 531.448 K`.
     - `Co-current baseline`: `Y_net` `28.8349% -> 29.0535%` (`+0.219 pp`), `T_max` `535.892 -> 536.162 K`.
  4. `sol.T_centerline_arr` (`tcr/solvers.py:420, 567, 848`) also still uses `k_er = 2.20`, yielding `543.3507 K` (`CMR_opt` > `535 K`), `512.2200 K` (`CMR_base`), `539.2056 K` (`Co-Base`), `558.3819 K` (`Ctr-Base`), `534.3873 K` (`TCR_knee`) vs. `tcr/metrics.py` (`532.5218`, `508.0489`, `536.5136`, `554.3845`, `530.8969 K`).
  5. Claiming an algebraic parabolic 1D estimate *"directly validates the 1D pseudo-homogeneous approximation"* (`L71, L246, L347`) overreaches without 2D radial–axial PDE or gas–solid interphase $\Delta T$ comparisons.
- **Remediation:** Replace `k_er = 2.20` in `tcr/solvers.py:51,420,567,848` and `tcr/metrics.py:110` with dynamic `calc_ker`, re-run `run_all.py`, and reframe `L71, L246, L347` as an *a posteriori* radial-gradient sanity check rather than 2D validation.

#### `P0-03` — Bauer–Schlünder `Pe_hr` Equation-to-Code Mismatch (`11.9432` vs. `9.0`)
- **Reported By:** Agent 3 (`#23`), Agent 7 (`#18`), Agent 10 (`#16`)
- **Affected Files:** `tcr/transport.py:191, 305, 362`, `TCR_Methanol_Cyclohexane_Manuscript.md:68`
- **Consolidated Evidence & Numeric Proof:**
  - Manuscript `L68` states $Pe_{hr} = 8.0 [2 - (1 - 2 d_p / D_{\text{in}})^2]$, which evaluates to **`11.9432`** (tube; `10.7049` shell with `Dh_shell`), whereas `calc_ker` (`tcr/transport.py:191, 305, 362`) hardcodes `Pe_hr = 9.0` (`ker_stagnant = 0.22`), a **32.7% discrepancy**.
  - Switching `Pe_hr` from `9.0` to `11.9432` drops `k_er_mean` by **24.2%**: `CMR_opt` `11.288 -> 8.561 W/(m·K)` (`T_cl_max`: `532.522 -> 533.326 K` [Agent 3] / `533.8 K` [Agent 10]); `TCR_knee` `11.322 -> 8.586 W/(m·K)` (`T_cl_max`: `530.897 -> 531.162 K`).
- **Remediation:** Either pass `Pe_hr = 8.0 * (2.0 - (1.0 - 2.0 * dp / D)**2)` into `calc_ker` in `tcr/transport.py` (and `tcr/metrics.py`) or update `TCR_Methanol_Cyclohexane_Manuscript.md:68` to document `Pe_hr = 9.0` (with literature basis).

#### `P0-04` — False Tube-Side Wassiljewa Conductivity Claim & Constant Viscosities
- **Reported By:** Agent 3 (`#23`), Agent 7 (`#18`), Agent 10 (`#16`)
- **Affected Files:** `tcr/transport.py:68-183, 297, 353-355`, `config.yaml:168`, `TCR_Methanol_Cyclohexane_Manuscript.md:74`
- **Consolidated Evidence & Numeric Proof:**
  - Manuscript `L74` claims *"Local gas mixture thermal conductivity **on both tube and shell sides** is evaluated via the Wassiljewa equation with Mason–Saxena interaction parameters."*
  - In code, `SHELL_TRANSPORT_PROPS` (`tcr/transport.py:68-97`) contains only `[C6H12, C6H6, H2, Ar]`; `calc_hw_tube` (`:297`) uses hardcoded constant `Kg_exo = 0.12 W/(m·K)` (`config.yaml:168`) and constant `mu_exo = 1.8e-5 Pa·s` (whereas Wassiljewa/Wilke for inlet syngas at `500 K` gives `k_mix = 0.1551 W/(m·K)` and `mu_mix = 2.136e-5 Pa·s`). Furthermore, `calc_hw_shell` (`:353, 355`) still uses constant `mu_endo = 1.2e-5 Pa·s` (vs. `3.20e-5 Pa·s` for Ar in the 90% Ar benchmark).
- **Remediation:** Either implement composition- and $T$-dependent Wassiljewa/Wilke gas properties on the tube side (and shell viscosity), or revise `L74` to state accurately that Wassiljewa is used on the shell side while constant effective syngas transport properties (`Kg_exo = 0.12 W/(m·K)`, `mu_exo = 1.8e-5 Pa·s`) are used on the tube side.

#### `P0-05` — Tube Hoop-Stress Thin-Wall Formula vs. Lamé Value & Steel Grade / ASME Stress Mismatch
- **Reported By:** Agent 3 (`#23`), Agent 4 (`#17`), Agent 7 (`#18`), Agent 10 (`#16`)
- **Affected Files:** `TCR_Methanol_Cyclohexane_Manuscript.md:47, 62`, `tcr/metrics.py:176-202`, `config.yaml:45`, `simulation_results.json:346-356`
- **Consolidated Evidence & Numeric Proof:**
  1. Manuscript `L62` prints the thin-wall formula $\sigma_\theta = \Delta P_{\max} R_{\text{in}} / t = 75.9\text{ MPa}$ (`SF = 1.82`) at $\Delta P_{\max} = 76.98 - 1.0 = 75.98\text{ bar}$. Exact thin-wall evaluation gives `7.598 * 19.0 / 2.0 = 72.181 MPa` (`SF = 1.912`), **not `75.9 MPa`**.
  2. The printed `75.9 MPa` (`75.9348 MPa`, `SF = 1.8173`) comes from `tcr_nsga2_optimum` computed by `tcr/metrics.py:190-191` using the **thick-wall Lamé equation** $\Delta P (D_{\text{out}}^2 + D_{\text{in}}^2)/(D_{\text{out}}^2 - D_{\text{in}}^2) = 10.025\,\Delta P$ at knee $\Delta P = 75.7455\text{ bar}$ (CMR worst-case Lamé at `P_shell = 1.01325 bar` gives `76.1567 MPa`, `SF = 1.812`).
  3. Three different steels are named across files: **carbon steel** (`Kw = 48.0`, `config.yaml:45`, Manuscript `L47`), **SA-213 T22** (`tcr/metrics.py:184`), and **SA-213 T11** (Manuscript `L62`). Per ASME BPVC Section II Part D Table 1A at 500 °F (533 K), allowable stress $S$ is **~118 MPa (17.1 ksi)** for SA-213 T11 and **~123 MPa (17.9 ksi)** for SA-213 T22—not `138.0 MPa` (20.0 ksi). Additionally, `metrics.py:193` enforces `safety_factor >= 1.50` on top of ASME $S_{\text{allow}}$, which already embeds ASME design factors.
- **Remediation:** Unify on **SA-213 T22** (or T11) across `config.yaml`, `tcr/metrics.py:184`, and `TCR_Methanol_Cyclohexane_Manuscript.md:47, 62`; print the exact Lamé formula used by `metrics.py:190-191`; verify $S_{\text{allow}}(533\text{–}550\text{ K})$ against ASME Sec. II Part D Table 1A (`~118–123 MPa` vs. `138 MPa`); and clarify ASME allowable-stress design vs. yield margin.

#### `P0-06` — Unnumbered Geometry Table, Missing Captions on Tables 1–4 & 8, and Khademi Table Collision
- **Reported By:** Agent 7 (`#18`), Agent 10 (`#16`)
- **Affected Files:** `TCR_Methanol_Cyclohexane_Manuscript.md:49-59, 175-183, 194-201, 212-236, 262-265, 309-323`, `manuscript_template.md`, `build_manuscript.py:89, 104, 138`
- **Consolidated Evidence:** The manuscript contains **9 Markdown tables** while numbering only `1–8`: the Sec. 2.1 geometry/feed table (`L49-59`) is unnumbered, uncaptioned, and unreferenced in prose; Tables 1 (`L177`), 2 (`L194`), 3 (`L212`), 4 (`L262`), and 8 (`L309`) lack `**Table X.**` caption lines (only Tables 5–7 from `build_manuscript.py:89, 104, 138` have captions). Moreover, `Table 1/4/7/8` collide in prose with Khademi (2009)'s Tables 1, 4, 7, 8, 9 (e.g., `L175`: *"Khademi Table 7/8 ... Table 1 contrasts"*).
- **Remediation:** Number and caption all 9 tables sequentially (`Tables 1–9`) in `manuscript_template.md` / `build_manuscript.py`, update every in-text table callout, and disambiguate Khademi citations (e.g., *"Khademi et al. [2], Table 7"*).

#### `P0-07` — Raw `mermaid` Block, Zero Equation Numbers, and LaTeX/`elsarticle`/DOCX Export Unreadiness
- **Reported By:** Agent 7 (`#18`), Agent 10 (`#16`)
- **Affected Files:** `TCR_Methanol_Cyclohexane_Manuscript.md:68-153, 126-146, 205-299`, `manuscript_template.md:126-146`
- **Consolidated Evidence:**
  - `L126-146` embeds a raw ```` ```mermaid ```` flowchart without a figure number; Pandoc, LaTeX (`elsarticle`), and DOCX render it as literal code.
  - All ~19 display equations (`L68-153`) have **zero equation numbers**, despite text referencing Khademi `Eq. (28)`.
  - Image links embed bare root `.png` filenames instead of `figures/*.pdf` / `figures/*.png` or `\includegraphics`, and no `elsarticle` `.tex` build exists.
- **Remediation:** Render the process/boundary schematic as a publication-grade vector PDF + 600 DPI PNG (`Figure 1`, renumbering current Figures 1–5 to `Figures 2–6`), assign sequential equation numbers `(1)–(N)`, reference `figures/*.pdf`, and generate an `elsarticle` `.tex` (or verified submission DOCX) build.

#### `P0-08` — Missing Author Block, Highlights, Graphical Abstract, and Mandatory Elsevier Declarations
- **Reported By:** Agent 7 (`#18`), Agent 10 (`#16`)
- **Affected Files:** `TCR_Methanol_Cyclohexane_Manuscript.md:3`, `manuscript_template.md:3`
- **Consolidated Evidence:** `L3` lists generic placeholder `"Process Systems Engineering & Reaction Engineering Research Group"` with no author names, affiliations, physical addresses, ORCIDs, or corresponding email. The manuscript completely omits mandatory Elsevier IJHE/CEP-PI items: **Highlights** (3–5 bullets, $\le 85$ characters including spaces each), **Graphical Abstract**, **CRediT authorship contribution statement**, **Declaration of Competing Interest**, **Data & Code Availability statement**, and **Funding / Acknowledgements**.
- **Remediation:** Populate real author metadata and add all mandatory Elsevier header/backmatter sections to `manuscript_template.md` and `TCR_Methanol_Cyclohexane_Manuscript.md`.

#### `P0-09` — Abstract Violates Elsevier Format & Length (677 Words vs. $\le 250$ Words)
- **Reported By:** Agent 10 (`#16`)
- **Affected Files:** `TCR_Methanol_Cyclohexane_Manuscript.md:8-17`, `manuscript_template.md:8-17`
- **Consolidated Evidence:** Current Abstract is **677 words** containing a 5-item numbered list. IJHE and CEP-PI Editorial Manager enforce a single-paragraph **150–250 word** limit.
- **Remediation:** Condense Abstract into one self-contained $\le 250$-word paragraph (moving quantitative minutiae to Highlights and Results).

#### `P0-10` — Missing Nomenclature Section
- **Reported By:** Agent 10 (`#16`)
- **Affected Files:** `TCR_Methanol_Cyclohexane_Manuscript.md`
- **Consolidated Evidence:** Both IJHE and CEP-PI require a dedicated Nomenclature table covering Latin symbols (`A_tube`, `A_shell`, `a_H`, `C`, `C_p`, `D_in`, `D_out`, `D_shell,eff`, `d_p`, `f_i`, `F_i`, `h_w`, `k_er`, `K_w`, `K_ad`, `K_eq`, `K_p`, `K_phi`, `L`, `N_tubes`, `P_bed`, `Pe_hr`, `Pr`, `p_t`, `q_v`, `q''`, `Q_wall`, `R_in`, `Re_p`, `R_lift`, `T_cl`, `U`, `u_s`, `y_i`, `z`), Greek symbols, and subscripts/superscripts.
- **Remediation:** Add a complete `## Nomenclature` section with SI/reported units matching all equations and tables.

#### `P0-11` — `build_ai_dossier.py` 14-vs-15 State-Vector Bug, Wrong Kinetics/`use_dynamic_thiele`, & Fabricated Hardcodes Corrupting `AI_COMPLETE_PROJECT_DOSSIER.md`
- **Reported By:** Agent 9 (`#15`)
- **Affected Files:** `build_ai_dossier.py:49, 70, 284, 293-316, 378-406, 445-448, 460, 473-485, 549-552`, `AI_COMPLETE_PROJECT_DOSSIER.md`
- **Consolidated Evidence & Numeric Proof:**
  1. Production TCR `sol.y` has **15 rows** (`len_endo=4`: `['C6H12','C6H6','H2','Ar']`), placing `F_Ar` at `yk[10]`, `T_exo` at `yk[11]`, `T_endo` at `yk[12]`, `P_exo` at `yk[13]`, `P_endo` at `yk[14]`. `build_ai_dossier.py:445-448` hardcodes `T_t = yk[10]; T_s = yk[11]; P_t = yk[12]/1e5; P_s = yk[13]/1e5` and `:460` passes shifted states + `yk[7:10], SPECIES_SHELL[:3]` into `calc_U_tcr`. In `AI_COMPLETE_PROJECT_DOSSIER.md` Table 5.1 (`z=7.022`), TCR rows print `T_tube = 0.0`, `T_shell = 536.7`, `P_tube = 0.01`, `P_shell = 76.51`, `U = 153.5`.
  2. `:378-406, 473-485` omit `use_dynamic_thiele=False`, shifting Table 5.1 `Y_MeOH` to `37.60%, 40.32%, 33.91%, 31.07%, 35.77%` vs. `simulation_results.json` (`24.44%, 34.26%, 32.41%, 32.27%, 33.41%`).
  3. `:549-552` hardcode fabricated Pareto points (`T_endo_0=450.0` outside `[460,510]` bounds; Benzene `88.40, 118.50, 72.30, 98.20 mol/s` vs. knee `18.25 mol/s`); `:70` prints Graaf denominator terms as VBF (1996); `:49, 284, 293-316` contain stale `k_w = 43.0`, `14 strict test gates`, and 15+ obsolete metric values.
- **Remediation:** Either remove `build_ai_dossier.py` and `AI_COMPLETE_PROJECT_DOSSIER.md` from the release repository (`P1-21`) or repair indexing (`yk[11..14]`), pass `use_dynamic_thiele=False`, and read all numbers dynamically from `simulation_results.json` / `config.yaml`.

#### `P0-12` — Copyrighted Third-Party Elsevier PDF (`khademi2009.pdf`) & Extracted Text Tracked in Git
- **Reported By:** Agent 9 (`#15`)
- **Affected Files:** `khademi2009.pdf` (582,538 B), `khademi2009_extracted.txt` (64,307 B)
- **Consolidated Evidence:** Both files are tracked (`git ls-files`); distributing a copyrighted Elsevier PDF in a public repository violates publisher copyright.
- **Remediation:** `git rm` both files (and purge from git history with `git filter-repo` before making the repository public) and cite Khademi et al. (2009) via DOI only.

---

### 2.2 Major Deficiencies (`[P1 - MAJOR]` — 21 Unique Items)

1. **`P1-01` — `DELTA_S_R_298['ch']` Anchoring Mismatch (`355.774` vs. Claimed NIST `362.96 J/(mol·K)`)** *(Agents 1, 2, 4, 7)*
   - **Files:** `tcr/thermo.py:69, 76, 78, 137, 163`, `tcr/kinetics.py:298, 461`, `config.yaml:8-9, 70`, `TCR_Methanol_Cyclohexane_Manuscript.md:106, 172`
   - **Proof:** NIST `S_298` sum gives `269.31 + 3*130.68 - 298.39 = 362.9600 J/(mol·K)`, but `tcr/thermo.py:137, 163` anchors to Itoh's 500 K constant `43.30` (`_LN_KP_CH_REF_500 = -6.107883`), giving **`DELTA_S_R_298['ch'] = 355.774152 J/(mol·K)`** (`-7.185848 J/(mol·K)`). This lowers `Kp_ch` by **`2.373246×`** at all $T$: `X_CH,eq(500 K, 2.5 bar)` shifts `4.10% -> 5.53%` (co-feed), `cocurrent_baseline` `X_CH` `12.22% -> 13.78%` / `T_max` `535.89 -> 533.00 K`, `tcr_nsga2_optimum` `X_CH` `9.74% -> 10.63%` / `Q_wall` `5.221 -> 5.429 MW` / `Y_net` `29.84% -> 29.64%`, and `simulation_tcr_thermo` `X_CH` `92.76% -> 94.37%`.
   - **Fix:** Decide whether to keep Itoh's `500 K` `43.30` anchor (and correct `L106`/`config.yaml` text) or switch to true NIST `362.96 J/(mol·K)` anchoring and re-run SSOT.

2. **`P1-02` — Dead `cfg.use_dynamic_thiele` Flag, Diverging Solver Defaults, `Deff` Mismatches, & Constant $\eta=0.35$ Scope** *(Agents 1, 9, 10)*
   - **Files:** `tcr/solvers.py:29, 168, 334, 437, 589`, `tcr/config.py:102, 196`, `config.yaml:199`, `tcr/kinetics.py:112, 141, 496`, `TCR_Methanol_Cyclohexane_Manuscript.md:14, 98`
   - **Proof:** `AppConfig.use_dynamic_thiele` (`false` in `config.yaml:199`) is never read by solvers, whose defaults are `use_dynamic_thiele=True` (CMR baseline shifts `34.0266%` / `515.43 K` at `True` vs. `20.8716%` / `507.06 K` at `False`). `calc_axial_thiele_profile` (`:496`, `Deff_tube=Deff_shell=2.5e-6`) contradicts `calc_thiele_tube` (`:112`, `Deff=5.5e-7`: `Phi=6.349, eta=0.398` vs. `2.978, 0.674` at `527.8 K`) and `calc_thiele_shell` (`:141`, `Deff=6.5e-9`: `Phi=15.893, eta=0.177` vs. `0.810, 0.959` at `500 K`). Locking `eta_exo=0.35` uniformly vs. `calc_thiele_tube` (`Deff=5.5e-7`) on `CMR_opt` changes $\bar{\eta}=0.917$ ($\eta_{\min}=0.394$ inlet only).
   - **Fix:** Wire `cfg.use_dynamic_thiele` into all solvers, align `Deff` defaults across `tcr/kinetics.py`, and report a sensitivity check vs. axial Thiele effectiveness in the manuscript.

3. **`P1-03` — Mis-defined Volumetric Heat Release `q_v(z)` in Centerline Calculation** *(Agents 3, 10)*
   - **Files:** `tcr/metrics.py:131, 170`, `tcr/solvers.py:50`, `TCR_Methanol_Cyclohexane_Manuscript.md:69`
   - **Proof:** `metrics.py:170` and `L69` define $q_v(z) = |Q_{\text{wall}}(z)|/A_{\text{tube}}$ (wall heat removal rate, `650.9 kW/m^3` at `CMR_opt` inlet, $\Delta T_{\text{wall}}=2.522\text{ K}$), whereas `solvers.py:50` uses local reaction heat release $q_{v,\text{rxn}} = \rho_b \sum(-\Delta H_r)r$ (`2807.6 kW/m^3` at `CMR_opt` inlet, $4.3\times$ higher, $\Delta T_{\text{rxn}}=10.877\text{ K}$).
   - **Fix:** Evaluate $T_{\text{cl}}(z)$ consistently using reaction-vs-cooling local thermal balance (or explicitly document why `metrics.py` uses wall flux vs. entry-length reaction heat).

4. **`P1-04` — Tube-Side Li & Finlayson `Pr^(1/3)` & Dixon Constant `6.133` vs. Biot-Dependent `R_radial` (Plus Omitted `R_radial` in Printed `1/U`)** *(Agents 3, 7)*
   - **Files:** `tcr/transport.py:280-311, 365-368, 409-422`, `TCR_Methanol_Cyclohexane_Manuscript.md:76-77`
   - **Proof:** `calc_hw_tube` (`:301`) uses `Nu_w = 0.17 * Re_p^0.79 * Pr^(1/3)`, whereas authentic Li & Finlayson (1977) for spheres in gas beds has no `Pr^(1/3)` (`h_film` `1461.3 -> 1115.1 W/(m^2·K)`, `h_eff` `819.8 -> 698.2` at `Pr=0.444`). Both `calc_hw_tube` (`:310`) and `calc_hw_shell` (`:367`) hardcode `6.133` instead of Dixon (1996) Biot-dependent `6*(Bi+4)/(Bi+3)` (`7.242` tube -> `740.6`; `7.335` shell -> `221.2`). Manuscript `L77` also omits `D/(6.133*k_er)` from printed `1/h_i,eff` and `1/h_o,eff`.
   - **Fix:** Correct `Nu_w` / Biot-dependent `D/(6 k_er) * (Bi+3)/(Bi+4)` in `tcr/transport.py` (or document the exact simplified correlation) and include the radial resistance term in Manuscript `L77`.

5. **`P1-05` — Unsourced & Unvalidated Shell-Side `h_o` Correlation (`0.20 * Re_p^0.75 * Pr^(1/3)`)** *(Agent 3)*
   - **Files:** `tcr/transport.py:336, 358, 367`, `TCR_Methanol_Cyclohexane_Manuscript.md:76`
   - **Proof:** Shell-side resistance accounts for **`69.0–81.6%` of `1/U`** across all TCR regimes (`co_base` `76.4–81.6%`, `ct_base` `75.5–81.3%`, `tcr_knee` `69.0–74.6%`), yet `Nu_w = 0.20 * Re_p^0.75 * Pr^(1/3)` (`:358`) has **zero literature citation or validation** for an outer-tube annular triangular-pitch packed bed (`gap = 13.23 mm = 3.73 dp`, `Dh_shell = 38.08 mm`), and `L76` falsely attributes it to Dixon / Li & Finlayson.
   - **Fix:** Replace with a cited annular/external-tube packed-bed wall correlation (or cite the exact source) and cross-reference the `±30%` `ho_factor` sensitivity explicitly as mitigating epistemic uncertainty.

6. **`P1-06` — Ergun + Eisfeld–Schnitzlein (2001) Formula & Printed Equation Mismatches** *(Agents 3, 7)*
   - **Files:** `tcr/transport.py:238-266`, `TCR_Methanol_Cyclohexane_Manuscript.md:81-82`
   - **Proof:** Manuscript `L82` omits `A_w` and `B_w` from the printed Ergun equation despite claiming Eisfeld–Schnitzlein at `L81`. Code (`:246, 258-265`) uses `150*A_w` and `B_w = [0.45*(dp/Dh)^2 + 1.0]^2` (`+2.23%` tube, `+1.16%` shell vs. bare Ergun), whereas authentic Eisfeld & Schnitzlein (2001) uses `K1 = 154 * A_w^2` and `B_w = [1.15*(dp/Dh)^2 + 0.87]^2` (`0.7989` tube, `0.7744` shell) in `A_w / B_w` for cylindrical tubes.
   - **Fix:** Align `tcr/transport.py:238-266` with authentic Eisfeld–Schnitzlein (2001) (or bare Ergun if shell bundle geometry violates cylindrical wall-factor assumptions) and print the exact implemented equation in `L82`.

7. **`P1-07` — Shell Hydraulic Diameter Ambiguity (`38.08 mm` vs. `16.00 mm`), Annular Wall Voidage, & Khademi Benchmark Shell Vacuum Collapse (`-42.855 bar`)** *(Agents 3, 10)*
   - **Files:** `tcr/geometry.py:58, 61, 68`, `tcr/benchmark.py:307-327`, `TCR_Methanol_Cyclohexane_Manuscript.md:318`
   - **Proof:** `Dh_shell` uses `Dh_shell_unit_cell = 38.08 mm` (`Dh/dp = 10.73`) vs. `Dh_shell_annular = 16.00 mm` (`Dh/dp = 4.51`; `U` shifts `172.60 -> 201.10 W/(m^2·K)`, Ergun `+5.27%`) in a `3.73 dp` gap (`eps_wall ~ 0.43–0.48` unmodeled, leaving `R_lift = 2.37` unvalidated against wall-channeled $\Delta P$). Worse, under Khademi Table 7/8/9 benchmark conditions (`P_shell_0 = 1.01325 bar`, `F_endo_0 = 0.111 mol/s`, `A_shell = 1.44199e-3 m^2`), `solve_cocurrent` collapses to **`P_shell_out = -42.855 bar`** (`dP_shell = 43.868 bar`, `clamp_violations = 263` silently clamped at `1e4 Pa`).
   - **Fix:** Add a wall-channeled annular $\Delta P_{\text{shell}}$ sensitivity check for `R_lift`, justify `Dh_shell_unit_cell` vs. `Dh_shell_annular`, and report/resolve the unphysical `1.013 bar` Khademi shell pressure collapse in `benchmark.py`.

8. **`P1-08` — CMR Artificial Upper Bounds `[(490, 530), (490, 520)]` Suppressing Optimum by `+0.41` to `+0.49 pp`** *(Agent 5)*
   - **Files:** `tcr/optimize.py:34, 42, 68`, `tcr/benchmark.py:149, 161`
   - **Proof:** `optimize_cmr` pins `(T_exo_0, T_cool)` at `(530.0, 520.0)` with `T_cl_max = 532.522 K` (`2.478 K` below `535 K`) and `Y_net = 30.6901%`—below `530 K` isothermal OTP (`30.9776%`). Expanding bounds to `[(490, 535), (490, 535)]` yields **`31.0976%` (`+0.4075 pp`)** at `T_cl_max = 535.000 K` (`x = 524.618, 523.522`) and **`31.1777%` (`+0.4876 pp`)** at `T_max_exo = 535.002 K` (`x = 535.000, 524.724`).
   - **Fix:** Expand `optimize_cmr` bounds to `535.0 K` constrained by `T_centerline_max <= 535.0 K` (matching TCR's constraint `g1`), and update the CMR-vs-TCR/OTP comparisons.

9. **`P1-09` — Counter-Current NSGA-II Picard Non-Convergence & Unoptimized Counter-Current / Single-Pass Generalization** *(Agents 5, 10)*
   - **Files:** `tcr/optimize.py:150-161, 470-476, 559`, `config.yaml:187-188`, `run_all.py:117`, `TCR_Methanol_Cyclohexane_Manuscript.md:14, 157, 203, 227, 253, 257, 345-346`
   - **Proof:** Counter-current `sol_fast` (`z_points=40, picard_max_iter=12, alpha=0.65`) fails to converge (`conv=False`, `res_T = 0.309 K` linear / `2.56 K` cold), introducing `+0.099 pp` to `+0.599 pp` yield error, and `TCROptimizationProblem._evaluate` never checks `info['converged']`. Furthermore, `run_all.py:117` runs only co-current `run_nsga2_tcr(cfg)` (never `optimize_both_modes`), leaving counter-current at one runaway baseline (`553.4 K`) while generalizing conclusions to "all TCRs" without closed recycle-loop modeling.
   - **Fix:** Increase `sol_fast` Picard budget/penalize non-convergence (`info['converged']`), run `optimize_both_modes` (or explicitly scope optimality claims to co-current single-pass TCR), and qualify single-pass vs. 3:1–5:1 Lurgi recycle loop limits.

10. **`P1-10` — Misattributed `"baseline TCR: 24.13 MW_th"` in Table 8 (`run_all.py:287` Bug)** *(Agents 6, 7)*
    - **Files:** `run_all.py:287`, `tcr/io.py:16-75`, `simulation_results.json:205, 284, 558-563`, `build_manuscript.py:410`, `manuscript_template.md:295`, `TCR_Methanol_Cyclohexane_Manuscript.md:314`, `check_manuscript_consistency.py:200`
    - **Proof:** `run_all.py:287` passes `knee_results` instead of `res_co_base` into `calc_process_thermal_duties`, storing `24.13 MW_th` (the NSGA-II knee preheat) as `"baseline TCR"` instead of the true baseline TCR preheat **`19.1710 MW_th`** (`12.3684 + 6.8026 MW_th`).
    - **Fix:** Pass `res_co_base` in `run_all.py:287` (or compute via `calc_battery_limit_energy`) and update Table 8 `L314`.

11. **`P1-11` — Unpinched Once-Through `+48.38 MW_th` Penalty & Unquantified HEN/FEHE Pinch Bounds** *(Agents 6, 10)*
    - **Files:** `tcr/metrics.py:232-319`, `TCR_Methanol_Cyclohexane_Manuscript.md:15, 312-317, 338, 346`
    - **Proof:** Abstract (`L15`) and Conclusions (`L346`) state `+48.38 MW_th` unqualified while rejecting `29.55 MW_cw` of `519–526 K` effluent heat to `308.15 K` CW. With FEHE (`dT_min = 15 K`), `CMR_opt` (`T_out = 521.46 K`) recovers `12.01 MW_th` of `14.06 MW_th` preheat (`2.04 - 6.98 = -4.94 MW_th` net exporter). On `TCR_knee`, tube (`526.28 K`, `12.32 MW`) + shell (`519.30 K`, `12.10 MW`) can preheat syngas, but Second-Law condensation of shell effluent (`1.23 bar`, `y_H2 = 25.6%`, dew point `~351 K`) cannot boil pressurized CH feed at `2.99 bar` (`T_boil ~ 390 K`) or drive the `31.33 MW_th` extractive reboiler.
    - **Fix:** Add a quantified FEHE/pinch recovery table/bound alongside Table 8 and qualify Abstract `L15` / Conclusions `L346` as once-through unpinched duties.

12. **`P1-12` — Shell Flash 100% Condensation Assumption (`6.68%` C6 VLE Slip), PSA Lower-Bound Omissions, & Composition-Blind `2.0 MJ/kg` Extractive Distillation** *(Agents 6, 10)*
    - **Files:** `tcr/metrics.py:212, 278-318`, `TCR_Methanol_Cyclohexane_Manuscript.md:315, 323, 326`
    - **Proof:** At `T_flash = 308.15 K`, `P_shell_out = 1.2345 bar` (`Psat_CH = 0.2007`, `Psat_Bz = 0.1977 bar`), Raoult's Law gives `y_C6_vap = 16.23 mol%` -> **`12.52 mol/s` (`6.68%` of shell C6)** remains uncondensed in H2 off-gas unless chilled/compressed before flashing. `W_psa_H2_MW = 0.5294 MW_e` omits the `5%` H2 co-feed (`9.86 mol/s`; total `64.62 mol/s` -> `0.6248 MW_e`, `+18.0%`), 3-stage adiabatic compression (`0.7155 MW_e`), and Stage-1 wet C6 vapor (`0.7617 MW_e`, `+43.9%`). Meanwhile `2.0 MJ/kg_C6` (`23.50–39.16 MW_th` over `1.5–2.5 MJ/kg`) from equimolar benchmarks is applied to dilute `9.74 mol%` benzene (`21.97 MJ/kg_Bz`), omitting ~`31 MW_cw` column condenser CW.
    - **Fix:** Report Raoult VLE C6 slip, full co-feed adiabatic PSA work (`0.72–0.76 MW_e`), the `1.5–2.5 MJ/kg` extractive reboiler range (`23.5–39.2 MW_th`), and column condenser CW explicitly in Sec. 6 / Table 8.

13. **`P1-13` — Inaccurate OTP/Isothermal Method Description, Picard Tolerance, & Stale/Hardcoded Constants in `manuscript_template.md` and Code** *(Agents 7, 9)*
    - **Files:** `manuscript_template.md:93-94, 106, 152-154, 172, 270`, `TCR_Methanol_Cyclohexane_Manuscript.md:149, 159`, `tcr/benchmark.py:73-75, 149, 161`, `tcr/optimize.py:43, 112, 223`, `tcr/plots.py:477`, `config.yaml:179`
    - **Proof:** `L159` claims OTP bounds `[450.0, 535.0] K` and a *"1D bounded Brent search ... in [460.0, 535.0] K"*, whereas `tcr/benchmark.py:149, 161` uses `[480.0, 535.0] K` and a 9-point grid `np.linspace(495.0, 535.0, 9)`. `L149` states Picard flow tol `< 1e-5` vs. `config.yaml:179` `1.0e-6`. `manuscript_template.md:152-154` hardcodes `C_p = 32.0 / 185.0 -> C = 0.361` (actual `tcr/thermo.py` inlet `33.01 / 179.51 -> C = 0.3398`); `L270` hardcodes `"71–78%"` (computed range is `69.02%–74.60%`, mean `71.22%` at TCR knee; `76.42%–81.56%`, mean `78.56%` at co-current baseline). Code also hardcodes `F_exo_fixed = 0.640`, `L = 7.022`, `P0 = 76.98e5`, `rho_b = 1077.0` instead of reading `cfg`.
    - **Fix:** Fix prose descriptions (`[480, 535] K`, 9-pt grid, `1e-6` tol), compute `C` and shell resistance ranges dynamically in `build_manuscript.py`, and read all geometry/feed constants from `cfg`.

14. **`P1-14` — Khademi (2009) Model Misattribution (`eta = 1.0` vs. 1D Heterogeneous Dusty Gas Model)** *(Agents 7, 10)*
    - **Files:** `TCR_Methanol_Cyclohexane_Manuscript.md:174, 179-180`, `khademi2009_extracted.txt:33, 1257-1400`
    - **Proof:** Table 1 (`L179-180`) labels Khademi's published CMR and OTCR as `Graaf (1988), eta = 1.0`, whereas Khademi et al. (2009) solved a **1D heterogeneous Dusty Gas Model** (`Appendix A`, `Eqs. A.1–A.9`) with interphase resistances—explaining why their OTCR peaked near `~531 K` (read from Fig. 9a, not tabulated in Table 9) rather than `555.0 K`.
    - **Fix:** Label Khademi's published rows as *1D heterogeneous DGM* and reframe `L174` as a feed/geometry/kinetics benchmark verification rather than exact PDE equivalence.

15. **`P1-15` — Unlabeled Gross Eq. (28) Yield & Omitted Dual-Reporting/Safety Metrics in `simulation_summary.md`** *(Agent 7)*
    - **Files:** `simulation_summary.md:7`, `tcr/io.py:95`
    - **Proof:** `simulation_summary.md:7` prints `yield_khademi_eq28` (`24.44%–34.26%`) as generic `"Methanol Single-Pass Yield (%)"` without `"Gross (Eq. 28)"`, omitting Net `CO_x` yield, `T_centerline_max`, and `bed_lifting_ratio`.
    - **Fix:** Update `tcr/io.py:export_simulation_summary` to report both Gross (Eq. 28) and Net $CO_x$ yields plus `T_centerline_max` and `bed_lifting_ratio`.

16. **`P1-16` — Leaked Internal Jargon (`"Path A"`, Python Identifiers) in Manuscript & `README.md`** *(Agents 7, 10)*
    - **Files:** `TCR_Methanol_Cyclohexane_Manuscript.md:16, 35, 98, 157, 168, 172, 185, 247, 249, 251, 270, 272, 289, 301`, `manuscript_template.md:249, 251`, `README.md:12, 69, 101`
    - **Proof:** `"Path A"` appears in Fig. 3 alt-text/caption (`L249, 251`) and `README.md`; raw Python identifiers (`use_dynamic_thiele = False`, `ho_factor`, `kinetics_graaf_benchmark`, `khademi_literal`, `khademi_thermo`, `SSOT`) and verbose `Required (bed-lifting ratio >= 0.85)` (`L16, L247`) appear in manuscript prose/tables.
    - **Fix:** Purge `"Path A"` and all Python symbol names from the manuscript, replacing them with standard engineering terminology.

17. **`P1-17` — Reference & Citation Audit Failures (Ref [8] Dixon 1997 Hallucination, Uncited Ref [12], Orphan Correlations, & Style Mismatch)** *(Agents 3, 4, 10)*
    - **Files:** `TCR_Methanol_Cyclohexane_Manuscript.md:73-76, 154, 352-369`, `config.yaml:12, 167`
    - **Proof:** `Ref [8]` (`L76, L361`) cites `Dixon, A. G. (1997), Chem. Eng. Process., 36(4), 283–290`—conflating Dixon (1996, *CEP* **35**(4/5), 323–331) and Dixon (1997, *IECR* **36**(8), 3053–3064). `Ref [12]` (`Deb et al., 2002`) has **0** in-text citations; `Wassiljewa` (1904), `Mason–Saxena` (1958), and `Van Heerden` (`L73-75, L154`) lack Section 8 entries; and body text mixes `(Author, Year)` with uncited Refs `[6, 7, 12, 13, 14]` instead of Elsevier `[1]–[N]` numbered citations.
    - **Fix:** Verify and correct Ref [8] to Dixon (1996), add Wassiljewa (1904) / Mason & Saxena (1958) / Van Heerden (1953) references, cite Deb et al. (2002) at NSGA-II, and standardize all citations to `[1]–[N]`.

18. **`P1-18` — Figure 1(a) Legend–Curve Collision & Figure 3(b) 535 K Limit Line–Label Overlap** *(Agent 8)*
    - **Files:** `tcr/plots.py:268, 686`, `reactor_results.png`, `comparison_coupled_vs_conventional.png`
    - **Proof:** In Fig. 1(a), `loc="lower left"` (`:268`) collides directly with the green dash-dot `TCR NSGA-II Knee` curve (`510.60 -> 513.95 K` across `z = 0..1.06 m`). In Fig. 3(b), the `Cu Sintering Limit (535.0 K)` crimson dashed line (`:686, zorder=4`) slices straight through vertical bar labels `"530.0"`, `"532.5"`, `"530.1"`, `"530.9"`.
    - **Fix:** Move Fig. 1(a) legend (e.g., outside/upper-right or expanded y-limit), and in Fig. 3(b) place the `535.0 K` line at `zorder=1` or add white bbox/offset vertical bar labels above `537 K`.

19. **`P1-19` — Stale Legacy `figures/fig1..fig4`, Byte-Identical Root PNG Duplicates, & Broken `preview_server.mjs`** *(Agents 8, 9)*
    - **Files:** `figures/fig1_thermal_profiles.png`, `fig2_conversion_profiles.png`, `fig3_enthalpy_balance.png`, `fig4_pareto_frontier.png`, root `./*.png`, `preview_server.mjs:11-66, 882`, `package.json`
    - **Proof:** `figures/` retains 4 obsolete Nov 15 (300 DPI, 1.56 MB) PNGs; all 5 canonical Nov 26 PNGs (5.63 MB) are duplicated byte-for-byte in root and `figures/`; `preview_server.mjs` exposes `fig1..4`, mislabels canonical figures, and reads nonexistent keys (`pub.ch_conv_pct`, `pub.tcr_T_max_K` vs. `X_CH_pct`, `T_max_K`).
    - **Fix:** Remove `figures/fig1..fig4`, remove root PNG duplicates (keep canonical PNG+PDF in `figures/`), and remove or fix `preview_server.mjs` / `package.json`.

20. **`P1-20` — Critical Test Suite Gaps (`use_dynamic_thiele=False` Untested, Weak/JSON-Only Gates, 0% Coverage on 7 Modules)** *(Agent 9)*
    - **Files:** `tests/test_physics.py:128-203, 361-386, 413-442`, `tests/test_full_suite.py:74-96`, `tcr/{plots,optimize,benchmark,io,thermo,metrics,transport}.py`
    - **Proof:** Live solver gates (`T1, T2, T4–T8, T11`) omit `use_dynamic_thiele=False` (testing `True` instead of the `run_all.py` production regime). `T11` checks only `Q_wall_total_MW > 0`; `T7` omits `F_endo -> 0`; `T14`/`T12` only parse `simulation_results.json`; `T3` uses local ODEs. Seven production modules (`plots`, `optimize`, `benchmark`, `io`, PR-EOS in `thermo`, battery-limit/hoop stress in `metrics`, Wassiljewa/`calc_ker`/`calc_hw_*` in `transport`) have 0% test execution.
    - **Fix:** Parameterize physics tests at `use_dynamic_thiele=False`, strengthen `T3/T7/T11/T12/T14` assertions, and add unit/integration tests for PR-EOS, Wassiljewa, `calc_ker`, `metrics`, `optimize`, `benchmark`, `io`, and `plots`.

21. **`P1-21` — Missing `LICENSE`, Incomplete `.gitignore`, & Internal Swarm/Course/Audit/Legacy Artifacts Tracked in Git** *(Agent 9)*
    - **Files:** `OPEN_ISSUES.md`, `FINAL_AUDIT.md`, `SWARM_REDTEAM_AUDIT.md`, `REVIEW_LOG.md`, `MODELING_AND_FORMULATION_CRITIQUE.md`, `ORIGINAL_REQUEST.md` (exposes *"Reactor Design course project"* & Farsi instructions), `AI_COMPLETE_PROJECT_DOSSIER.md`, `build_ai_dossier.py`, `baseline/` (7 files), `legacy/` (4 files), `.gitignore`, `.agents/`, `scratch/`, `run.log`
    - **Proof:** No `LICENSE` file; `.gitignore` omits `.pytest_cache/`, `node_modules/`, `.DS_Store`, `.env`, `dist/`, `build/`, `*.egg-info/`. Internal audit logs, course request, and stale `baseline/`/`legacy/` archives are tracked in git, while `.agents/` (22 files), `scratch/` (27 KB), and stale `run.log` (`280.32s`/`37.29%` vs. `107.24s`/`38.09%`) sit on disk.
    - **Fix:** Add an OSI `LICENSE` (e.g., MIT), expand `.gitignore`, archive/remove internal audit/course/legacy files before public release, and clean untracked disk caches before bundling.

---

### 2.3 Minor Polish Items (`[P2 - MINOR]` — 9 Unique Items)

1. **`P2-01` — Omitted VBF/Itoh Constants & Units in Manuscript and `P < 1000` vs. `P <= 500` Heuristic** *(Agent 1)*: `TCR_Methanol_Cyclohexane_Manuscript.md:92-98, 107` omit numerical parameters, bar-vs-Pa unit distinctions (`L96-97` bar vs. `L107` Pa), and volumetric-to-mass `k_vol / rho_b,endo` conversion; `tcr/kinetics.py:122,152,186,271,342,428` use `P < 1000.0` vs. `tcr/thermo.py:534` `P <= 500.0`.
2. **`P2-02` — `calc_dS_rxn` vs. `calc_entropy_species` Offset & Printed $\Delta H_{r,298}^{\circ}$ Values** *(Agents 2, 4, 7)*: `tcr/thermo.py:68-79` vs. `:160-165` differs by `-1.3279` (`meoh`), `+0.3668` (`rwgs`), `-7.1858` (`ch`), `-1.6947 J/(mol·K)` (`co`) due to 500 K $K_p$ anchoring; `L26,93,94,106,172` and `tcr/benchmark.py:436` print `-49.5 / +41.2 / +205.4 kJ/mol` (`-24703.95 K`) vs. `thermo.DELTA_H_R_298` (`-48.98 / +41.16 / +206.07 kJ/mol`, `-24784.52 K`).
3. **`P2-03` — `-3190/T` Docstring Slip & Khademi/Literature Source Attribution Slips** *(Agents 1, 4)*: `tcr/kinetics.py:11` & `tcr/benchmark.py:318` misprint `exp(-3190/T)` as the *printed* Table 4 typo (correctly `+3190/T` in `:422,454-457` and `L172`); `tcr/geometry.py:3`, `tcr/benchmark.py:3,244,285`, `config.yaml:98` cite Khademi `Table 6` (which is DE optimizer params); `531.0 K` (Fig. 9a), `pt/D_out = 1.315` (`Fig. 1`), `rho_b = 1077.0` (`Khademi`), and `1.5–2.5 MJ/kg_C6` (derived from Qin/Sun) need precise attribution.
4. **`P2-04` — Transport, Geometry & Precision Overreach Details** *(Agents 3, 6, 10)*: `ho_factor` scales `h_o,eff` rather than `h_w,shell`; buoyancy reduces `P_bed` by `-0.33%` (`0.73919 bar`); `config.yaml:78,82` keeps `rho_b = 1077.0` when `eps` rises `0.39 -> 0.40` (`-1.64%` `P_bed` at fixed $\rho_p$); `p_t = 0.05523` gives `A_shell = 1.256241e-3` vs. `1.256637e-3` (`-0.032%`); `L35` *"every transport correlation verified to machine precision"* overstates empirical correlations ($\pm 15\text{–}30\%$ epistemic uncertainty).
5. **`P2-05` — Optimizer & Mode Minor Gaps** *(Agents 5, 9)*: `select_knee_point` uses only `seed_results[0]` (seed 42) and its fallback paths (`tcr/optimize.py:290, 332, 343`) drop `has_inert_var`; `run_all.py:117` runs co-current only.
6. **`P2-06` — Energy & Summary Formatting Minor Gaps** *(Agents 6, 7, 9)*: `tcr/metrics.py:226-228` docstring says `F_H2_out_plant` vs. `:286` net `H2_prod`; `metrics.py:297-316` flash path uses gas `Cp` + `dH_vap(T_b)` (`+0.261 MW_cw` shell, `+0.197 MW_cw` tube vs. liquid `Cp`); `simulation_summary.md` uses unqualified `MW`, `"0.0 kW (Autothermal)"`, 2-dec `T_max`, and omits battery-limit rows; `tcr/io.py:16-75` duplicates `metrics.py` with 50-pt `np.trapezoid` + `round(..., 2)` and hardcoded fallbacks (`1.82, 1.78, 1.16`).
7. **`P2-07` — Manuscript Formatting, Rounding, & Bibliography Typos** *(Agents 4, 7)*: 15 non-ASCII `U+2013` en-dashes inside `$...$` math mode (`L24,67,108,270,326,332,336,337`); nested status strings (`Required (bed-lifting ratio >= 0.85)`); Table 8 2-decimal rounding `0.01 MW` sum offsets & unsigned `-6.98` note; author-without-year mentions for Refs `[6, 7, 14]`; Ref `[15]` pages `10754–10764` (`10766`), Ref `[11]` `4323–4329` (`4321–4329`, missing `confining`), Ref `[7]` `18(2)` (`18(1)`).
8. **`P2-08` — Visual Figure Polish** *(Agent 8)*: Fig. 2(a) legend (`loc="best"`, `tcr/plots.py:407`) grazes amber `Co-Curr. Base (Shell)` curve; Fig. 3(b) `Co-Curr. Base` `535.9 K` bar text is black (`:698`) while `536.5 K` is crimson (`:700`); Fig. 4(a) legend `(29.84%, 18.25 mol/s)` swaps callout order `(18.25 mol/s, 29.84%)` & Fig. 4(b) knee star is unlabeled green (`:924`) vs. vermilion (`:874`); Fig. 5(d) `30.69%` dashed line passes behind `loc="center left"` legend (`:1076`).
9. **`P2-09` — Code Hygiene, Dead Symbols, Weak Check, `README.md`, & Packaging** *(Agents 7, 9)*: Unused symbols (`calc_local_heat_fluxes`, `make_event_*`, `verify_van_t_hoff_identity`, `_build_van_t_hoff_params`, `_eval_van_t_hoff`, `extract_conventional_metrics`, `optimize_both_modes`, `get_itoh_benchmark_mode`); `check_manuscript_consistency.py:260-263` substring `"33"` matches 12 unrelated spots; `README.md:62-109` omits root/audit files and cites `0.5%` vs. `0.3%` in `tests/test_physics.py:103`; `tcr/requirements.txt` is not at root and lacks upper bounds / `pyproject.toml`.

---

## 3. Detailed Agent-by-Agent Reports (Agents 1–10)

### 3.1 Agent 1 — Kinetics & Stoichiometry Audit (`kinetics-auditor`, Seq `#21`)
- **Verdict:** `1 [P0 - BLOCKER]`, `2 [P1 - MAJOR]`, `3 [P2 - MINOR]`, `4 [PASS]`.
- **Verified [PASS] Items:**
  1. **VBF (1996) Constants & Reversibility (`tcr/kinetics.py:173-240`, `config.yaml:64-67`):** `P_bar = P_Pa / 1e5`, `k1 = 1.07 * exp(36696.0 / (R_GAS * T))` ($k'_5$), `k2 = 1.22e10 * exp(-94765.0 / (R_GAS * T))` ($k'_1$), `sqrt_KH2 = 0.499 * exp(17197.0 / (R_GAS * T))`, `KH2O = 6.62e-11 * exp(124119.0 / (R_GAS * T))`, `K_ratio = 3453.38`. `eta_exo = 0.35` is attributed to 5.47 mm commercial pellets (cf. Froment et al., 2011), never VBF (1996). Exact equilibrium (`T=510.0 K, P=76.98 bar`) yields `r_meoh = 0.000e+00`, `r_rwgs = 0.000e+00`.
  2. **Graaf et al. (1988) Table 5 & Call-Site Pressure Units (`tcr/kinetics.py:332-403`, `tcr/solvers.py:40,206,358,475,643`):** `k1 = 4.89e7*exp(-113000/(RT))`, `k2 = 9.64e11*exp(-152900/(RT))`, `k3 = 1.09e5*exp(-87500/(RT))`, `K_CO = 2.16e-5*exp(46800/(RT))`, `K_CO2 = 7.05e-7*exp(61700/(RT))`, `K_H2O_over_sqrt_KH2 = 6.37e-9*exp(84000/(RT))`, `Kp1 = 10**(5139/T-12.621)`, `Kp2 = 10**(-2073/T+2.029)`, `Kp3 = 10**(3066/T-10.592)` (`|Kp1*Kp2 - Kp3|/Kp3 = 1.289e-16` at `510 K`). All 5 solver call sites pass `P` in Pa (`76.98e5`), identically converted to bar (`kinetics_graaf_benchmark(503.15, 76.98, y0) == kinetics_graaf_benchmark(503.15, 76.98e5, y0) == (1.273257e-03, 5.812082e-04, 2.990425e-03) mol/(kg_cat·s)`).
  3. **3-to-2 Stoichiometric Mapping Across All 5 Call Sites (`tcr/solvers.py:39-41, 206-220, 358-369, 475-498, 643-654`):** `r_meoh = r1 + r3`, `r_rwgs = r2 - r1` verified identically at `503.15, 527.80, 555.00 K`: `max|R_3rxn - R_2rxn| = 0.000e+00` across `[H2, CO2, CO, CH3OH, H2O]` and Hess's Law `|q3 - q2| <= 9.095e-13 W/kg_cat`.
  4. **Itoh (1987) / Khademi (2009) Shell Kinetics (`tcr/kinetics.py:243-325, 406-488`):** `k_vol = 0.221 * exp(-4270.0 / T)` `[mol/(m^3_cat·s·Pa)]`, `k_mass = k_vol / 1077.0`, `K_B = 2.03e-10 * exp(6270.0 / T)` `[Pa^-1]`, `Kp_Pa3 = Kp_bar3 * 1e15` (`423 K, 1.01325 bar, 0% H2 -> 1.524941e-05 mol/(kg_cat·s)`; equilibrium `510 K, 2.5 bar -> 0.000e+00`).
- **Independent Python Rate Verification Summary (`eta = 1.0`, `mol/(kg_cat·s)`):**

| Model / Regime | Condition | Rate Outputs (`mol/(kg_cat·s)`) |
| :--- | :--- | :--- |
| Tube VBF (ideal) | `76.98 bar, y0, 503.15 K` | `eta=1.0`: `r_meoh=1.938339e-01`, `r_rwgs=5.245361e-02` (`eta=0.35`: `6.784188e-02`, `1.835876e-02`) |
| Tube VBF (ideal) | `76.98 bar, y0, 530.0 K, eta=0.35` | `r_meoh=9.330826e-02`, `r_rwgs=7.568676e-02` |
| Tube VBF (PR-EOS comparison) | `76.98 bar, y0, 530.0 K, eta=0.35` | Code (`K_phi` only): `9.332227e-02, 7.580293e-02` \| Full `f=phi*p`: `9.179969e-02, 7.410265e-02` |
| Tube Graaf (`eta=1.0`) | `76.98 bar, y0, 503.15 K` | `r1=1.273257e-03, r2=5.812082e-04, r3=2.990425e-03 -> r_meoh=4.263682e-03, r_rwgs=-6.920485e-04` |
| Tube Graaf (`eta=1.0`) | `76.98 bar, y0, 527.80 K` | `r1=4.753434e-03, r2=2.972216e-03, r3=7.267164e-03 -> r_meoh=1.202060e-02, r_rwgs=-1.781218e-03` |
| Tube Graaf (`eta=1.0`) | `76.98 bar, y0, 555.00 K` | `r1=1.618969e-02, r2=1.446666e-02, r3=1.688171e-02 -> r_meoh=3.307140e-02, r_rwgs=-1.723024e-03` |
| Shell CH (`eta=1.0`) | Prod inlet (`485 K, 2.5 bar, 95/5 CH/H2`) | `prod=3.025131e-04`, `literal=3.686470e-04` |
| Shell CH (`eta=1.0`) | Prod mid (`515 K, 2.0 bar, X=5%`) | `prod=6.485408e-04`, `literal=1.307378e-03` |
| Shell CH (`eta=1.0`) | Bench inlet (`423 K, 1.01325 bar, 10% CH / 90% Ar`) | `prod = thermo = literal = 1.524941e-05` |
| Shell CH (`eta=1.0`) | Bench mid (`500 K, 1.01325 bar, X=50%`) | `thermo = -5.136088e-06` (reversed), `literal = 7.075430e-04` |
| Shell CH (`eta=1.0`) | Bench high (`535 K, 1.01325 bar, X=50%`) | `thermo = 2.058697e-03`, `literal = 2.809787e-03` |

- **Findings:** Mapped to `P0-01` (PR-EOS fugacity parity), `P0-02`/`P1-02` (`k_er=2.20` & `use_dynamic_thiele`/`Deff`), `P1-01` (`DELTA_S_R_298['ch']`), `P2-01` (unprinted VBF/Itoh constants & `P < 1000` heuristic), and `P2-03` (`tcr/kinetics.py:11` docstring typo). Also verified `calc_keq1`/`calc_keq2` vs. VBF at 450 K (`-5.918%`, `-1.028%`), 500 K (`0.000%`), 530 K (`+1.032%`, `+0.048%`).

---

### 3.2 Agent 2 — Thermodynamics & PR-EOS Audit (`thermo-eos-auditor`, Seq `#19`)
- **Verdict:** `1 [P0 - BLOCKER]`, `1 [P1 - MAJOR]`, `3 [P2 - MINOR]`, `3 [PASS]`.
- **Kirchhoff Enthalpy & van 't Hoff Identity (`tcr/thermo.py:120-268, 409-449, 714-725`) — `[PASS]`:**
  - `|calc_dH_rxn(rxn, T) - sum(nu_i * calc_enthalpy_species(sp, T))|` across `T = [298.15, 423, 500, 523, 535, 550] K`:
    - `meoh`: `DELTA_H_R_298 = -48980.0 J/mol`; `dH(T) = [-48980.00, -54394.68, -57401.05, -58248.00, -58680.48, -59211.97] J/mol`; max `|diff| = 3.638e-11 J/mol` (`< 1e-15` rel); `Kp_code(T) = [1.8238e-1, 3.9976e-4, 3.4674e-5, 1.8809e-5, 1.3912e-5, 9.6927e-6] bar^-2` (`Kp_NIST_S298 / Kp_code = 1.1732`).
    - `rwgs`: `DELTA_H_R_298 = +41160.0 J/mol`; `dH(T) = [41160.00, 40473.03, 39854.10, 39647.18, 39535.76, 39393.37] J/mol`; max `|diff| = 2.910e-11 J/mol`; `Kp_code(T) = [1.0096e-5, 1.3143e-3, 7.6384e-3, 1.1631e-2, 1.4267e-2, 1.8172e-2]` (`Kp_NIST_S298 / Kp_code = 0.9568`).
    - `ch`: `DELTA_H_R_298 = +206070.0 J/mol`; `dH(T) = [206070.00, 212198.49, 215041.91, 215762.99, 216116.70, 216537.51] J/mol`; max `|diff| = 2.910e-11 J/mol`.
  - `verify_van_t_hoff_identity(300, 650, 100)` max rel err: `8.25e-16` (`meoh`), `5.52e-16` (`rwgs`), `4.22e-16` (`ch`); `_eval_van_t_hoff` matches `calc_kp` to `<= 1.60e-14` rel.
- **Peng–Robinson EOS Math & `run_otp_and_eos_audit` (`tcr/thermo.py:98-109, 473-657`, `tcr/benchmark.py:55-232`) — `[PASS]`:**
  - `_solve_cubic_pr` matches `np.roots` to `<= 6.66e-16`; analytical `phi_i` matches numerical `exp(d(n*ln_phi_mix)/dn_i)` to `<= 6.07e-10` rel error (`423–550 K`); PR-1978 `m(omega)` for `CH3OH` (`omega=0.5656`) shifts `alpha` by `-0.0192%` at `523 K`.
  - At `76.98 bar, 500–535 K`: feed `y0` gives `Z = 1.01699–1.01775`, `phi_MeOH = 0.9102–0.9338`, `phi_H2O = 0.9009–0.9199`, `phi_CO2 = 0.9766–0.9865`, `phi_H2 = 1.0233–1.0220`, `phi_CO = 1.0235–1.0252` -> `K_phi_1 = 0.78360–0.81575`, `K_phi_2 = 0.92262–0.93540`, `K_phi_3 = 0.84932–0.87208`; outlet `y_out` gives `Z = 1.00841–1.01092`, `K_phi_1 = 0.73344–0.77338`, `K_phi_2 = 0.90393–0.91998`.
  - `run_otp_and_eos_audit(cfg, 530.0, 520.0)` reproduces JSON bit-for-bit (`30.690097785232012%` vs. `30.815888870630932%`, `+0.12579108539891948 pp`).
- **`Kp_ch` (`bar^3`) Comparison Table (`NIST/Code = 2.373246×` across all $T$):**

| $T$ (K) | Code `Kp_ch` (`355.774`) | NIST `S_298` Kirchhoff (`362.960`) | Itoh `exp(-205400/RT + 43.3)` |
| :---: | :---: | :---: | :---: |
| `298.15` | `3.03019e-18` | `7.19139e-18` | `6.61345e-18` |
| `423.00` | `1.92979e-07` | `4.57987e-07` | `2.76307e-07` |
| `500.00` | `2.22526e-03` | `5.28108e-03` | `2.22526e-03` |
| `523.00` | `2.17255e-02` | `5.15601e-02` | `1.95443e-02` |
| `535.00` | `6.61770e-02` | `1.57054e-01` | `5.63828e-02` |
| `550.00` | `2.49301e-01` | `5.91653e-01` | `1.98641e-01` |

- **Findings:** Mapped to `P0-01` (PR-EOS kinetic equation mismatch & `(500.26, 517.83)`/`(530, 520)` proofs), `P1-01` (`DELTA_S_R_298['ch']`), `P2-02` (`calc_dS_rxn` & printed `DELTA_H_R_298`), and `P0-01`/`P2-04` (undisclosed `use_real_gas_eos: false`, shell `K_phi_ch` vs. `Z=1.0`, missing PR enthalpy/$C_p$ departure).

---

### 3.3 Agent 3 — Transport & Hydraulics Audit (`transport-hydraulics`, Seq `#23`)
- **Verdict:** `2 [P0 - BLOCKER]`, `7 [P1 - MAJOR]` (8 sub-items), `4 [P2 - MINOR]`, `3 [PASS]`.
- **Verified [PASS] Items:**
  1. `ho_factor` scaling (`tcr/transport.py:418`, `tcr/solvers.py:148,231,508,555,659,730,836,883`, `run_all.py:253-273`): reproduces `simulation_results.json["sensitivity_analysis"]["ho_sensitivity"]` (`hf = 0.70, 1.00, 1.30` -> `Y_net = 30.0810%, 29.8380%, 29.5212%`; `U_mean = 147.76, 193.05, 230.96 W/(m^2·K)`; `Q_wall = 5.1768, 5.2211, 5.2088 MW`).
  2. Static bed weight `P_bed` (`tcr/metrics.py:515`): `1077.0 * 9.80665 * 7.022 / 1e5 = 0.741647 bar` (`0.742 bar` in `L84`), consistent across `metrics.py`, `optimize.py:365`, `plots.py:477`, `simulation_results.json`.
  3. `calc_superficial_velocity` (`tcr/geometry.py:79-91`): exact (`u_exo_in = 0.3067 m/s`, `u_endo_in = 0.5136 m/s`).
- **Key Evaluated Shell Transport Diagnostics:**
  - `calc_kg_endo_wassiljewa` matches its printed formula (`0.0245` pure `C6H12` @ `500 K`; `0.0259` `95/5 CH/H2` @ `485 K`; `0.0516` at `X=20%`; `0.0630` at `X=30%`).
  - `co_base`: `Re_p=754.1, Pr=[0.628, 1.037], h_o_eff=[138.8, 186.4]`, shell share `76.4%-81.6%` of `1/U`.
  - `ct_base`: `Re_p=754.1, Pr=[0.555, 1.037], h_o_eff=[138.8, 198.9]`, shell share `75.5%-81.3%`.
  - `tcr_knee`: `Re_p=1255.7, Pr=[0.679, 1.038], h_o_eff=[209.3, 270.6]`, shell share `69.0%-74.6%`.
  - Khademi benchmark: `Re_p=1010.4, Pr=[0.208, 0.439], h_o_eff=[86.6, 125.5]`.
- **Findings:** Mapped to `P0-02` (`k_er=2.20` in `solvers.py`), `P0-03` (`Pe_hr` `9.0` vs. `11.9432`), `P0-04` (tube-side Wassiljewa & constant viscosities), `P0-05` (hoop-stress Lamé vs. thin-wall & SA-213 T11/T22 / `138 MPa`), `P1-03` (`q_vol`), `P1-04` (Li & Finlayson `Pr^(1/3)` & Dixon `6.133` vs. Biot), `P1-05` (unsourced `h_o`), `P1-06` (Ergun/Eisfeld–Schnitzlein), `P1-07` (`Dh_shell` ambiguity & Khademi shell `-42.855 bar` vacuum collapse), and `P2-04` (`ho_factor` label, buoyancy, `rho_b=1077` vs. `eps=0.40`, `A_shell` `-0.032%`).

---

### 3.4 Agent 4 — Benchmark & Citation Audit (`benchmark-citations`, Seq `#17`)
- **Verdict:** `0 [P0 - BLOCKER]`, `4 [P1 - MAJOR]`, `4 [P2 - MINOR]`, `4 [PASS]`.
- **Verified [PASS] Items:**
  1. **Khademi Table 1 (`khademi2009_extracted.txt:476-480`) vs. `tcr/kinetics.py:354-367` & `L168-171`:** Authentic Graaf (1988) constants verified; Khademi Table 1 typos (`63,000` vs. `113,000`, factor `1.5512e+05`; `9.64e6` vs. `9.64e11`) accurately documented. Tables 2 & 3 (`:470-486`) match verbatim.
  2. **Khademi Table 4 (`L487-493`), Eq. 8 (`L442-450`), Tables 7–9, Eq. 28:** Match `config.yaml`, `tcr/kinetics.py:289-310, 447-473`, and `tcr/benchmark.py:48-50, 252-273, 289-290, 397-401` (`+3.5714 pp` Eq. 28 recycle offset from `y_MeOH,0=0.0050`).
  3. **Parameter Attribution (`eta_exo=0.35`, `N_tubes=2962`):** `eta_exo=0.35` is strictly attributed to commercial 5.47 mm pellets (Froment et al., 2011), never VBF (1996); `N_tubes=2962` has 0 hits in `khademi2009_extracted.txt` and is attributed to commercial Lurgi scale.
  4. **`simulation_tcr_literal` (`+3190 K` vs. `-3190 K`):** Manuscript `L172, 182` accurately states Khademi Table 4 prints `+3190/T` and `khademi_literal` tests sign-restored `4.89e35 * exp(-3190/T)`, reproducing `simulation_results.json:403-410` (`eq28=38.275052%`, `net=34.703624%`, `X_CO2=25.720617%`, `X_CH=96.785770%`, `T_max=555.012694 K`), with `r(-3190/T)` and `r(+3190/T)` identical to `1.5e-16` rel. diff. across `423–555 K` due to `k/K_B` saturation.
- **Findings:** Mapped to `P1-01` (`DELTA_S_R_298['ch']`), `P1-17` (Ref [8] Dixon 1997 hallucination, uncited Ref [12] Deb et al. 2002, orphan Wassiljewa/Mason–Saxena/Van Heerden), `P2-03` (Khademi Table 6/`531 K`/`1.315`/`1077`/`1.5–2.5 MJ/kg` & `kinetics.py:11` docstring), and `P2-07` (missing years in body, Refs `[7, 11, 15]` metadata slips).

---

### 3.5 Agent 5 — Optimization Bounds, OTP & Solver Robustness (`opt-solver-audit3`, Seq `#31`)
- **Verdict:** `0 [P0 - BLOCKER]`, `2 [P1 - MAJOR]`, `1 [P2 - MINOR]`, `3 [PASS]`.
- **Literal Python Table 1 — CMR Expanded Bounds & TCR Headroom:**

```text
=== BASELINE optimize_cmr ===
T_exo_0=530.0000, T_cool=520.0000, yield_net=30.6901%, eq28=34.2615%, T_max_exo=530.0000, T_cl_max=532.5218

=== Exact optimize_cmr settings (Nelder-Mead, maxiter=60, penalty_w=10.0) with bounds [(490,535),(490,535)] ===
exact_settings(a_centerline): x=(524.618, 523.522), yield_net=31.0976%, eq28=34.6690%, T_max_exo=532.674, T_cl_max=535.000, nit=60
exact_settings(b_T_max_exo):  x=(535.000, 524.724), yield_net=31.1777%, eq28=34.7491%, T_max_exo=535.002, T_cl_max=537.611, nit=60

=== Cross-check Nelder-Mead / Powell (penalty_w=50.0) ===
T_centerline_max | Nelder-Mead | x0=[503.15, 503.15] -> x=(524.415, 523.541), yield_net=31.0976%, T_max_exo=532.678, T_cl_max=535.000, nit=65, nfev=130
T_centerline_max | Powell      | x0=[503.15, 503.15] -> x=(528.584, 523.104), yield_net=31.0923%, T_max_exo=532.591, T_cl_max=535.002, nit=2, nfev=114
T_max_exo        | Nelder-Mead | x0=[503.15, 503.15] -> x=(535.000, 524.724), yield_net=31.1777%, T_max_exo=535.002, T_cl_max=537.611, nit=61, nfev=113
T_max_exo        | Powell      | x0=[503.15, 503.15] -> x=(535.000, 524.723), yield_net=31.1777%, T_max_exo=535.001, T_cl_max=537.610, nit=2, nfev=143

=== TCR Co-current T_exo_0 > 530 K headroom at feasible P_shell_out >= 1.10 bar ===
-- knee_like (484.1, 0.0666, 2.992bar) --
  T_exo_0=510.6: yield=29.8384%, Bz=18.253, T_max_exo=530.073, T_cl_max=530.898, P_shell_out=1.234
  T_exo_0=520.0: yield=30.4937%, Bz=21.075, T_max_exo=534.744, T_cl_max=535.789, P_shell_out=1.117
  T_exo_0=530.0: yield=30.4139%, Bz=23.323, T_max_exo=539.241, T_cl_max=540.555, P_shell_out=1.015
-- cool_feasible (460.0, 0.065, 3.0bar) --
  T_exo_0=525.0: yield=30.4241%, Bz=18.854, T_max_exo=532.338, T_cl_max=533.257, P_shell_out=1.346
  T_exo_0=530.0: yield=30.5799%, Bz=20.120, T_max_exo=534.834, T_cl_max=535.902, P_shell_out=1.298
  T_exo_0=532.0: yield=30.5835%, Bz=20.569, T_max_exo=535.798, T_cl_max=536.928, P_shell_out=1.281
  T_exo_0=535.0: yield=30.5471%, Bz=21.199, T_max_exo=537.211, T_cl_max=539.976, P_shell_out=1.256
```
*(Confirms `[PASS]` for TCR `T_exo_0 <= 530.0 K`: zero feasible headroom for `T_exo_0 > 530 K` under `g1: T_centerline_max <= 535.0 K` and `g2: P_shell_out >= 1.10 bar`.)*

- **Literal Python Table 2 — OTP 5 / 7 / 9 Node & Initial-Guess Convergence (`L-BFGS-B`, `maxiter=35, eps=1e-2`) (`[PASS]`):**

```text
=== ETA = 0.35 ===
n=5 | decreasing | y_net=31.507347% (d=+0.000000 pp) | eq28=35.078776% | nit=7  nfev=48  ok=True  | nodes=[535.0, 535.0, 529.27, 523.98, 523.55]
n=5 | flat_520   | y_net=31.507347% (d=+0.000000 pp) | eq28=35.078776% | nit=9  nfev=150 ok=True  | nodes=[535.0, 535.0, 529.27, 523.98, 523.55]
n=5 | increasing | y_net=31.507347% (d=-0.000000 pp) | eq28=35.078776% | nit=9  nfev=66  ok=True  | nodes=[535.0, 535.0, 529.27, 523.98, 523.54]
n=7 | decreasing | y_net=31.508268% (d=+0.000921 pp) | eq28=35.079697% | nit=9  nfev=88  ok=True  | nodes=[535.0, 535.0, 534.61, 528.73, 525.98, 523.02, 524.17]
n=7 | flat_520   | y_net=31.508268% (d=+0.000921 pp) | eq28=35.079696% | nit=9  nfev=80  ok=True  | nodes=[535.0, 535.0, 534.6, 528.72, 525.98, 523.02, 524.18]
n=7 | increasing | y_net=31.508268% (d=+0.000921 pp) | eq28=35.079696% | nit=12 nfev=112 ok=True  | nodes=[535.0, 535.0, 534.6, 528.72, 525.99, 523.02, 524.17]
n=9 | decreasing | y_net=31.510267% (d=+0.002920 pp) | eq28=35.081696% | nit=9  nfev=370 ok=False | nodes=[535.0, 535.0, 535.0, 532.62, 528.98, 526.56, 524.61, 522.7, 524.61]
n=9 | flat_520   | y_net=31.510267% (d=+0.002920 pp) | eq28=35.081696% | nit=13 nfev=140 ok=True  | nodes=[535.0, 535.0, 535.0, 532.62, 528.98, 526.56, 524.61, 522.7, 524.61]
n=9 | increasing | y_net=31.510267% (d=+0.002920 pp) | eq28=35.081696% | nit=12 nfev=130 ok=True  | nodes=[535.0, 535.0, 535.0, 532.62, 528.98, 526.56, 524.61, 522.7, 524.61]
=== ETA = 1.0 ===
n=5 | decreasing | y_net=38.324864% (d=+0.000000 pp) | eq28=41.896292% | nit=7  nfev=48  ok=True | nodes=[535.0, 525.87, 517.4, 513.65, 512.43]
n=5 | flat_520   | y_net=38.324864% (d=+0.000000 pp) | eq28=41.896292% | nit=10 nfev=72  ok=True | nodes=[535.0, 525.88, 517.4, 513.65, 512.44]
n=5 | increasing | y_net=38.324864% (d=+0.000000 pp) | eq28=41.896292% | nit=13 nfev=84  ok=True | nodes=[535.0, 525.88, 517.4, 513.65, 512.44]
n=7 | decreasing | y_net=38.333849% (d=+0.008986 pp) | eq28=41.905278% | nit=7  nfev=64  ok=True | nodes=[535.0, 531.07, 521.4, 517.85, 515.02, 512.63, 512.9]
n=7 | flat_520   | y_net=38.333849% (d=+0.008985 pp) | eq28=41.905278% | nit=11 nfev=96  ok=True | nodes=[535.0, 531.07, 521.4, 517.85, 515.02, 512.63, 512.9]
n=7 | increasing | y_net=38.333849% (d=+0.008986 pp) | eq28=41.905278% | nit=12 nfev=104 ok=True | nodes=[535.0, 531.07, 521.4, 517.85, 515.02, 512.63, 512.9]
n=9 | decreasing | y_net=38.342083% (d=+0.017219 pp) | eq28=41.913512% | nit=9  nfev=120 ok=True | nodes=[535.0, 534.63, 524.42, 520.83, 517.75, 515.58, 513.93, 512.24, 513.22]
n=9 | flat_520   | y_net=38.342083% (d=+0.017219 pp) | eq28=41.913511% | nit=12 nfev=130 ok=True | nodes=[535.0, 534.63, 524.42, 520.83, 517.75, 515.58, 513.93, 512.23, 513.22]
n=9 | increasing | y_net=38.342083% (d=+0.017219 pp) | eq28=41.913512% | nit=14 nfev=150 ok=True | nodes=[535.0, 534.63, 524.42, 520.83, 517.75, 515.58, 513.93, 512.23, 513.22]
```

- **Literal Python Table 3 — Picard Uniqueness (`Full SolverConfig` vs. `Countercurrent NSGA-II fast SolverConfig`):**

```text
=== Full SolverConfig (z=300, max_iter=300) ===
linear: conv=True, iters=33, res_T=1.52e-04, res_F=9.80e-07, res_P=1.76e-02, T_max_exo=553.4402, yield_net=28.697066%
cold  : conv=True, iters=50, res_T=1.79e-04, res_F=4.78e-07, res_P=1.92e-03, T_max_exo=553.4402, yield_net=28.697065%
hot   : conv=True, iters=30, res_T=3.12e-04, res_F=9.70e-07, res_P=1.56e-02, T_max_exo=553.4403, yield_net=28.697058%
diff(linear,cold): max|dT_exo|=1.774e-04 K, max|dT_endo|=2.565e-04 K, max|dP_endo|=9.206e-03 Pa
diff(linear,hot):  max|dT_exo|=1.881e-04 K, max|dT_endo|=2.278e-04 K, max|dP_endo|=2.226e-02 Pa
diff(cold,hot):    max|dT_exo|=1.959e-04 K, max|dT_endo|=1.774e-04 K, max|dP_endo|=3.147e-02 Pa

=== Countercurrent NSGA-II fast SolverConfig (z=40, max_iter=12, alpha=0.65) ===
linear: conv=False, iters=12, res_T=3.09e-01, res_F=1.22e-02, res_P=2.25e+02, yield_net=28.796007%
cold  : conv=False, iters=12, res_T=2.56e+00, res_F=1.03e-01, res_P=1.50e+03, yield_net=29.296052%
hot   : conv=False, iters=12, res_T=8.62e-02, res_F=3.24e-03, res_P=5.20e+01, yield_net=28.684887%
```

- **Findings:** Mapped to `P1-08` (CMR bounds), `P1-09` (counter-current `sol_fast` non-convergence), and `P2-05` (`0.640` hardcode, single-mode `run_all.py`, seed-42-only `select_knee_point`, `has_inert_var` drop).

---

### 3.6 Agent 6 — First-Law Energy, Battery-Limit & Economics Audit (`energy-economics`, Seq `#13`)
- **Verdict:** `0 [P0 - BLOCKER]`, `4 [P1 - MAJOR]`, `4 [P2 - MINOR]`, `3 [PASS]`.
- **Battery-Limit Recomputation from Solved Radau States (`tcr/metrics.py:205-332,381,518`, `run_all.py:289-318`, `simulation_results.json:564-581`, Table 8 `L309-323`) — `[PASS]` (`max_diff = 0.000e+00` across all 5 regimes):**
  - **`cmr_optimized` (`T_exo_0=530.00 K`, `T_exo_out=521.4595 K`, `P_out=76.5192 bar`):**
    - `syngas_preheat_duty_MW`: `14.056483215743` vs. SSOT `14.056483215743` (`diff = 0.000e+00`; Table 8: `14.06 MW_th`)
    - `cmr_steam_credit_MW`: `6.983096119394` vs. SSOT `6.983096119394` (`diff = -8.882e-16`; `-dH_tube = 6.982686 MW`, `0.0059%` closure; Table 8: `-6.98 MW_th`)
    - `Q_flash_condenser_MW`: `17.083622892353` vs. SSOT `17.083622892353` (`diff = 0.000e+00`; Table 8: `17.08 MW_cw`)
    - `net_external_thermal_duty_MW`: `14.056483 - 6.983096 = 7.073387096349` vs. SSOT `7.073387096349` (`diff = +8.882e-16`; Table 8: `7.07 MW_th`)
  - **`tcr_nsga2_optimum` (`T_exo_0=510.5970 K`, `T_endo_0=484.0951 K`, `T_exo_out=526.2784 K`, `T_endo_out=519.2968 K`, `P_shell_out=1.234543 bar`):**
    - `syngas_preheat_duty_MW`: `12.835042003599` vs. SSOT `12.835042003599` (`diff = 0.000e+00`; Table 8: `12.84 MW_th`)
    - `ch_vaporization_preheat_duty_MW`: `11.295829757948` vs. SSOT `11.295829757948` (`diff = 0.000e+00`; Table 8: `11.30 MW_th`)
    - `Q_wall_coupled_MW`: `5.221090243837` vs. SSOT `5.221090243837` (`diff = 0.000e+00`; `-dH_tube = 5.220997 MW`, `dH_shell = 5.220997 MW`, `0.0018%` closure)
    - `extractive_distillation_duty_MW`: `F_CH_out=169.178142 mol/s (14.237948 kg/s) + F_Bz_out=18.252282 mol/s (1.425719 kg/s) = 15.663666 kg/s * 2.0 MJ/kg = 31.327332932567` vs. SSOT `31.327332932567` (`diff = 0.000e+00`; Table 8: `31.33 MW_th`)
    - `psa_compression_power_MW`: `H2_prod=54.756847 mol/s * 8.314462618 * 313.15 / 0.75 * ln(20.0 / 1.234542920711) * 1e-6 = 0.529412121683` vs. SSOT `0.529412121683` (`diff = 0.000e+00`; Table 8: `0.53 MW_e`)
    - `Q_flash_condenser_MW`: `17.339188092521 (tube) + 12.214027269783 (shell) = 29.553215362304` vs. SSOT `29.553215362304` (`diff = 0.000e+00`)
    - `net_external_thermal_duty_MW`: `12.835042 + 11.295830 + 31.327333 = 55.458204694114` vs. SSOT `55.458204694114` (`diff = 0.000e+00`; Table 8: `55.46 MW_th`)
  - **`delta_tcr_minus_cmr_net_thermal_MW`:** `55.458205 - 7.073387 = 48.384817597765` vs. SSOT `48.384817597765` (`diff = 0.000e+00`; Table 8: `+48.38 MW_th`).
- **First-Law Energy-Quality Separation & Catalyst/Pt Inventory — `[PASS]`:** `MW_th`, `MW_cw`, and `MW_e` are never mixed across JSON, Table 8, or Fig. 3(a). Shell catalyst mass = `2962 * 1.2562407417e-3 * 7.022 * 1077.0 / 1000 = 28.140671514705 t` (`28.14 t`); at `0.3–1.0 wt% Pt`, `84.422015–281.406715 kg` (`84.4–281.4 kg`).
- **Findings:** Mapped to `P1-10` (`run_all.py:287` `"baseline TCR"` bug), `P1-11` (HEN/FEHE pinch bounds), `P1-12` (shell flash C6 VLE slip, PSA co-feed/adiabatic work, composition-blind extractive distillation & condenser CW), `P2-04` (`p_t=0.05523` `A_shell`), and `P2-06` (`metrics.py` docstring, flash condenser gas-`Cp` path, `simulation_summary.md` formatting).

---

### 3.7 Agent 7 — Complete SSOT, Prose-vs-Number & Formatting Audit (`ssot-prose-auditor`, Seq `#18`)
- **Verdict:** `5 [P0 - BLOCKER]`, `7 [P1 - MAJOR]`, `4 [P2 - MINOR]`, plus `[PASS]` on SSOT build & JSON parity.
- **Verified [PASS] Items:**
  - `build_manuscript.py` reproduces `TCR_Methanol_Cyclohexane_Manuscript.md` byte-for-byte (`True`), 0 unused/missing keys, `check_manuscript_consistency.py` exits 0, `simulation_summary.md` reproduces `tcr/io.py:export_simulation_summary` byte-for-byte (`True`). All numeric values in Tables 1–8 and Figures 1–5 captions match `simulation_results.json` (including `+3.57 pp` Eq. 28 offset, `P_bed = 0.74165 bar`, and `500/518 K` PR-EOS `-0.1465 pp`). Zero odd/nested `$` delimiters, zero unescaped `%` in math, zero `++`/`+-` sign glitches, all 5 PNG/PDF figure pairs exist.
- **Findings:** Mapped to `P0-02` (`k_er=2.20`), `P0-03` (`Pe_hr`), `P0-05` (hoop stress), `P0-06` (tables/captions), `P0-07` (`mermaid`), `P0-08` (placeholder author), `P1-01` (`DELTA_S_R_298['ch']`), `P1-04`/`P1-06`/`P0-04` (`L74-82`), `P1-10` (`24.13 MW_th`), `P1-13` (OTP/Picard tol & `manuscript_template.md` hardcoded `C=0.361` / `71–78%` / `Delta H_298`), `P1-15` (`simulation_summary.md` gross Eq. 28 label), `P1-16` (`"Path A"`), `P2-06`, `P2-07`, and `P2-09`.

---

### 3.8 Agent 8 — Visual & Scientific Figure Quality Audit (`figure-inspect2`, Seq `#27`)
- **Verdict:** `0 [P0 - BLOCKER]`, `3 [P1 - MAJOR]`, `4 [P2 - MINOR]`.
- **Canonical PNG/PDF Asset Table (`[PASS]` — root and `figures/` PNGs are byte-identical SHA-256, `RGBA`, `599.9988` DPI, `2026-11-26 05:12`):**

| Figure | Canonical PNG | Size (Bytes) | Dimensions (px) | SHA-256 Prefix | Vector PDF (`figures/`) | PDF Size (Bytes) |
| :---: | :--- | :---: | :---: | :---: | :--- | :---: |
| **1** | `reactor_results.png` | `794,305` | `8041 × 3055` | `929398bbe3ef` | `figures/reactor_results.pdf` | `44,885` |
| **2** | `tcr_multiphysics_profiles.png` | `2,300,403` | `9845 × 5450` | `215a25fc0363` | `figures/tcr_multiphysics_profiles.pdf` | `59,441` |
| **3** | `comparison_coupled_vs_conventional.png` | `841,075` | `9836 × 3060` | `b74a21a7c0f6` | `figures/comparison_coupled_vs_conventional.pdf` | `48,020` |
| **4** | `nsga2_pareto_front.png` | `1,378,077` | `7414 × 3013` | `a3e8835e049a` | `figures/nsga2_pareto_front.pdf` | `60,237` |
| **5** | `sensitivity_analysis.png` | `1,319,716` | `8048 × 5452` | `edc5e43b8e67` | `figures/sensitivity_analysis.pdf` | `49,741` |

- **Subplot-by-Subplot Figure Verdicts (Visual + Numeric Parity):**

| Subplot | Verdict | Visual & Parity Notes (`tcr/plots.py` vs. `simulation_results.json`) |
| :--- | :---: | :--- |
| **Fig. 1(a)** Optimal Temperature Profiles | **`[P1 - MAJOR]`** | Legend (`loc="lower left"`, `:268`) collides directly with green dash-dot `TCR NSGA-II Knee` (`510.60 -> 513.95 K` across `z=0..1.06 m`). Parity `[PASS]` (`OTP eta=0.35`: `[535.0, 535.0, 529.27, 523.98, 523.55] K`, `31.51%`; `eta=1.00`: `38.32%`; Opt. CMR `30.69%`; Knee `29.84%`). |
| **Fig. 1(b)** Yield Ceiling & PR-EOS Audit | **`[PASS]`** | Clean bars (`20.87%, 29.84%, 30.69%, 30.82%, 30.98%, 31.51%`) & callout (`+0.82 pp`, `+0.13 pp`) match JSON; `zorder=5` cleanly masks `30.69%` dotted line. |
| **Fig. 2(a)** Tube & Shell Temps | **`[P2 - MINOR]`** | Legend (`loc="best"`, `:407`) slightly grazes amber dotted `Co-Curr. Base (Shell)` (`495.78–501.22 K` at `z=0.70–1.41 m`). |
| **Fig. 2(b)** Net MeOH Yield | **`[PASS]`** | Clean `lower right` legend; endpoints match JSON (`30.69%, 29.84%, 28.83%, 28.70%`). |
| **Fig. 2(c)** Shell `C6H12` Conv. | **`[PASS]`** | Clean `upper right` legend; counter-current `X_CH` hook verified (`0%` at `z=L` -> `17.01%` peak at `z=0.68 m` -> `16.31%` at `z=0`). |
| **Fig. 2(d)** Wall Heat Flux `q''` | **`[PASS]`** | Clean `upper right` legend, zero overlaps. |
| **Fig. 2(e)** Packed-Bed `dP(z)` & Weight | **`[PASS]`** | Clean `upper left` legend; `0.742 bar` bed weight & endpoints (`0.461, 0.466, 0.660, 0.753, 1.758 bar`) match JSON. |
| **Fig. 2(f)** Overall `U(z)` | **`[PASS]`** | Clean `center right` legend; Knee mean `U = 193.05 W/(m^2·K)` matches `ho_sensitivity[1.0].U_mean`. |
| **Fig. 3(a)** Battery-Limit Duties | **`[PASS]`** | Zero overlaps; bars (`14.1, -7.0, 7.1`; `12.8, 11.3, 31.3, 55.5 MW_th`) & callout (`17.08 MW_cw`, `29.55 MW_cw`, `0.53 MW_e`) match JSON. |
| **Fig. 3(b)** Bulk vs. Centerline Peak `T` | **`[P1 - MAJOR]`** + **`[P2 - MINOR]`** | Crimson `535.0 K` line (`:686, zorder=4`) slices straight through `"530.0"`, `"532.5"`, `"530.1"`, `"530.9"` bar labels; `Co-Curr. Base` `535.9 K` > `535 K` is black (`:698`) while `536.5 K` is crimson (`:700`). Parity `[PASS]` (`507.1/508.0, 530.0/532.5, 535.9/536.5, 553.4/554.4, 530.1/530.9 K`). |
| **Fig. 3(c)** Shell Bed-Lifting Audit | **`[PASS]`** | Clean labels (`0.89`, `1.02`, `2.37`) matching JSON (`0.8903`, `1.0151`, `2.3703`). |
| **Fig. 4(a)** 2D Pareto Front | **`[PASS]`** + **`[P2 - MINOR]`** | No collisions; seed-42 front `7.75%..30.30%`, `3.52..19.81 mol/s`, Knee `29.84%, 18.25 mol/s` commensurate with CMR (`30.69%`) & OTP (`31.51%`); legend vs. callout swaps `(Y, Bz)` vs. `(Bz, Y)` order. |
| **Fig. 4(b)** 3D Objective Space | **`[P2 - MINOR]`** | Unclipped/readable (`490.85–533.23 K`), but Knee star is green (`:924`) vs. vermilion (`:874`) and unlabeled. |
| **Fig. 5(a)–(c)** `T_exo,0`, `F_endo,0`, `eta_exo` | **`[PASS]`** | Clean layout, exact parity with `T_exo_sweep`, `F_endo_sweep`, `eta_sweep`. |
| **Fig. 5(d)** Shell `h_w,shell` (±30%) | **`[P2 - MINOR]`** | Blue dashed `30.69%` line passes behind `loc="center left"` legend (`:1076`); labels (`30.08%, 29.84%, 29.52%`; `533.1, 530.1, 528.4 K`) match JSON & Table 7. |

- **Legacy / Preview Issues:** Mapped to `P1-19` (`figures/fig1..fig4` Nov 15 300-DPI PNGs & `preview_server.mjs:11-66, 882` mismatches).

---

### 3.9 Agent 9 — Software Architecture, Tests & Repo Hygiene Audit (`software-hygiene`, Seq `#15`)
- **Verdict:** `3 [P0 - BLOCKER]`, `9 [P1 - MAJOR]`, `4 [P2 - MINOR]`, `1 [PASS]`.
- **Verification Command Outputs:**
  - `MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1 python -m pytest tests/ -v -p no:cacheprovider`: **15 passed in 177.52s** (`T1–T15`).
  - `python check_manuscript_consistency.py`: exit `0` (`100% numerical match with simulation_results.json`).
  - In-memory `build_manuscript.py` render == `TCR_Methanol_Cyclohexane_Manuscript.md` (`True`).
  - `tcr/requirements.txt` vs. AST imports (`[PASS]`): covers all 7 third-party imports (`matplotlib` 3.11.2, `mpl_toolkits`, `numpy` 2.5.4, `pymoo` 0.6.2, `pytest` 9.2.0, `scipy` 1.18.1, `yaml`/`pyyaml` 6.0.3).
- **Findings:** Mapped to `P0-11` (`build_ai_dossier.py` off-by-one & wrong kinetics/hardcodes), `P0-12` (copyrighted `khademi2009.pdf`/`_extracted.txt`), `P0-02` (`k_er=2.20`), `P1-02` (dead `cfg.use_dynamic_thiele`), `P1-13` (hardcoded `0.640`/`7.022`/`1077.0`), `P1-19` (stale `fig1..4`, root PNG duplicates, `preview_server.mjs`), `P1-20` (test coverage gaps across `use_dynamic_thiele=False`, `T3/T7/T11/T12/T14`, and 7 untested modules), `P1-21` (missing `LICENSE`, `.gitignore`, internal audit/course/legacy artifacts), `P2-05`, `P2-06`, and `P2-09`.

---

### 3.10 Agent 10 — Harsh Associate Editor & Reviewer #2 Audit (`reviewer-two`, Seq `#16`)
- **Verdict:** `11 [P0 - BLOCKER]`, `6 [P1 - MAJOR]`, `1 [P2 - MINOR]` -> **MAJOR FIX NEEDED (Reject-and-Resubmit / Major Revision Required before IJHE or CEP-PI Submission)**.
- **Top 5 Hardest Reviewer #2 Criticisms & Pre-Emption Ratings:**
  1. **Criticism 1 — Missing Flowsheet Context (No Syngas Recycle Loop, No HEN/Pinch Integration, Heuristic Separation & VLE Slip) [Pre-emption: Weak 3/10]:** Reviewers will reject once-through `+48.38 MW_th` comparisons rejecting `29.55 MW_cw` at `520 K` while consuming `24.13 MW_th` fresh preheat, using a single `2.0 MJ/kg_C6` multiplier, and ignoring `~16%` C6 VLE slip in the `308.15 K, 1.23 bar` flash. `L338` and `L326` only mention caveats qualitatively without FEHE pinch bounds, VLE slip loss, or `1.5–2.5 MJ/kg` sensitivity.
  2. **Criticism 2 — 1D Pseudo-Homogeneous Validity & Solver/Correlation Inconsistencies [Pre-emption: Poor 2/10]:** Calling `T_cl - T_mean` from wall flux a *"validation of 1D pseudo-homogeneous modeling"* ignores 2D radial–axial coupling, interphase $\Delta T_{\text{solid-gas}}$, thermal entry length (`q_v,rxn = 2.81` vs. `q_v,wall = 0.651 MW/m^3`), constant `eta = 0.35`, and direct code contradictions (`k_er=2.20` in `solvers.py:51`, `Pe_hr=9.0` in `transport.py:191`, constant `Kg_exo` vs. Wassiljewa claim on `L74`).
  3. **Criticism 3 — Unoptimized Counter-Current TCR & Narrow Decision Space [Pre-emption: Moderate-Weak 4/10]:** Concluding TCRs cannot compete thermally while optimizing only co-current TCR (`L257`) and leaving counter-current at a `553.4 K` runaway baseline (`L227`) invites criticism—especially since `optimize_both_modes` exists (`tcr/optimize.py:559`) and `R_lift = 2.37` uses uniform `eps = 0.40` without annular wall-channeling sensitivity.
  4. **Criticism 4 — Misstated PR-EOS Mechanism & Incomplete Real-Gas Audit [Pre-emption: Weak 3/10]:** Real-gas fugacities are disabled in primary runs (`use_real_gas_eos: false`), absent from kinetic numerator/denominator (`tcr/kinetics.py:189-220`), evaluated at `k_ij = 0`, and reported at only one CMR point (`+0.13 pp`)—omitting `TCR_knee` (`-0.087 pp`) and `500/518 K` (`-0.165 pp`).
  5. **Criticism 5 — Benchmark Forensics vs. Khademi (2009) Heterogeneous DGM & Zero Experimental/Plant Validation [Pre-emption: Moderate 5/10]:** Forensic proof of Khademi Table 1 (`63k` vs. `113k`; `9.64e6` vs. `9.64e11`), Table 4 (`+3190/T` vs. `-24,704/T`), and Eq. (28) (`+3.57 pp` recycle offset) is airtight, but mislabeling Khademi's published model as `eta = 1.0` (`L179-180`) instead of a 1D heterogeneous Dusty Gas Model (`Appendix A`) gives R2 an easy factual rebuttal.
- **Elsevier Submission Checklist (IJHE / CEP-PI):**

| Elsevier Requirement | Current Status | Severity |
| :--- | :--- | :---: |
| Real Authors, Affiliations, Addresses, ORCIDs, Corresponding Email | Placeholder `"Process Systems Engineering & Reaction Engineering Research Group"` (`L3`) | `[P0]` |
| Single-Paragraph Abstract ($\le 250$ words) | 677 words with 5-item numbered list (`L8-17`) | `[P0]` |
| Highlights (3–5 bullets, $\le 85$ chars incl. spaces each) | Missing | `[P0]` |
| Graphical Abstract (mandatory CEP-PI, recommended IJHE) | Missing | `[P0]` |
| CRediT Authorship Contribution Statement | Missing | `[P0]` |
| Declaration of Competing Interest | Missing | `[P0]` |
| Data & Code Availability Statement (with DOI/link) | Missing | `[P0]` |
| Funding / Acknowledgements | Missing | `[P0]` |
| Nomenclature Section (Latin, Greek, subscripts/superscripts, units) | Missing | `[P0]` |
| Sequential Numbered & Captioned Tables (`Tables 1–9`) | 9 tables; Sec. 2.1 unnumbered; Tables 1–4, 8 uncaptioned | `[P0]` |
| Numbered Equations `(1)–(N)` | 0 numbered equations across ~19 display equations (`L68-153`) | `[P0]` |
| Publication Figures (No raw `mermaid`; vector PDF/600 DPI PNG) | Raw ```` ```mermaid ```` block (`L126-146`); bare root `.png` refs | `[P0]` |
| Consistent Numbered References `[1]–[N]` & Verified Metadata | Mixed `(Author, Year)` & unreferenced `[6,7,12,13,14]`; Ref `[8]` Dixon 1997 error | `[P1]` |
| Clean Academic Prose (No internal code/audit jargon) | `"Path A"`, `use_dynamic_thiele = False`, `ho_factor`, `SSOT`, etc. | `[P1]` |

---

## 4. Prioritized Pre-Submission Action Plan

### Phase 1 — Physics, Solver, & Code Fixes (`P0-01`..`P0-05`, `P1-01`..`P1-12`, `P1-20`)
1. **Unify radial dispersion & wall heat transfer (`tcr/solvers.py`, `tcr/transport.py`, `tcr/metrics.py`):**
   - Remove hardcoded `k_er = 2.20` from `tcr/solvers.py:51,420,567,848` and `tcr/metrics.py:110`; wire dynamic `calc_ker` into `calc_tube_kinetics_radial_quadrature` and `sol.T_centerline_arr`.
   - Reconcile `Pe_hr` (`9.0` vs. `8*(2-(1-2*dp/D)^2) = 11.9432`), tube-side `Kg_exo` (implement Wassiljewa or correct `L74`), `q_v(z)` definition, Li & Finlayson `Pr^(1/3)` / Dixon Biot-dependent `R_radial`, shell `h_o` citation/justification, and Eisfeld–Schnitzlein `A_w, B_w`.
   - Resolve `DELTA_S_R_298['ch']` (`355.774` vs. NIST `362.96 J/(mol·K)`), wire `cfg.use_dynamic_thiele` into all solvers, and unify `Deff` defaults in `tcr/kinetics.py`.
2. **Resolve PR-EOS kinetic implementation (`tcr/kinetics.py:189-233` vs. `L95-97, L267`):**
   - Either implement $f_i = \phi_i p_i$ in all VBF terms or update `L95-97, L267` to reflect ideal partial pressures with $K_\phi$-corrected $K_{\text{eq}}$ and $Z$-corrected $\Delta P$; also evaluate `TCR_knee` (`-0.087 pp`) and `500/518 K` (`-0.165 pp`) with $\phi_i, K_\phi$ tables.
3. **Fix optimization bounds, convergence, & battery-limit attribution (`tcr/optimize.py`, `run_all.py`, `tcr/metrics.py`):**
   - Expand `optimize_cmr` bounds to `535.0 K` under `T_centerline_max <= 535.0 K`; increase counter-current `sol_fast` Picard budget and enforce `info['converged']` in `_evaluate`; run `optimize_both_modes` (or scope conclusions to co-current).
   - Fix `run_all.py:287` (`res_co_base` instead of `knee_results` for baseline TCR feed preheat); unify SA-213 T22 Lamé hoop stress and verify ASME Sec. II Part D Table 1A allowable stress (`~118–123 MPa`); add FEHE/pinch recovery bounds, Raoult C6 VLE flash slip, full co-feed adiabatic PSA work, and `1.5–2.5 MJ/kg` extractive reboiler + condenser CW sensitivity.
4. **Strengthen test suite (`tests/`):** Parameterize tests at `use_dynamic_thiele=False`, strengthen `T3/T7/T11/T12/T14`, and add coverage for PR-EOS, Wassiljewa, `calc_ker`, `metrics`, `optimize`, `benchmark`, `io`, and `plots`.

### Phase 2 — SSOT Re-Run (`run_all.py` & `build_manuscript.py`)
1. Run full `run_all.py` pipeline to regenerate `simulation_results.json`, `simulation_summary.md`, and all 5 canonical `figures/*.png` + `figures/*.pdf`.
2. Fix `tcr/io.py:export_simulation_summary` to label `Gross (Eq. 28)` vs. `Net CO_x` yield, `T_centerline_max`, `bed_lifting_ratio`, and battery-limit duties cleanly.
3. Fix `tcr/plots.py:268, 686, 407, 698, 924, 1076` (Fig. 1(a) legend collision, Fig. 3(b) `535 K` line `zorder`/label overlap and `535.9 K` bar color, Fig. 2(a)/5(d) grazes, Fig. 4(a)/(b) label/star consistency).
4. Compute `C` (`0.3398`), shell resistance shares, and all manuscript tables dynamically in `build_manuscript.py`, then regenerate `TCR_Methanol_Cyclohexane_Manuscript.md` and pass `check_manuscript_consistency.py` (with tighter checks beyond substring `"33"`).

### Phase 3 — Manuscript & Figures Polish (`P0-06`..`P0-10`, `P1-13`..`P1-17`, `P2-07`)
1. Replace placeholder author block (`L3`), condense Abstract to $\le 250$ words in one paragraph (`L8-17`), and add Highlights ($\le 85$ chars/bullet), Graphical Abstract, Nomenclature, CRediT, Competing Interest, Data/Code Availability, and Funding.
2. Convert ```` ```mermaid ```` (`L126-146`) to vector PDF + 600 DPI PNG (`Figure 1`), renumber Figures `1–6`, number all equations `(1)–(N)`, number and caption all 9 tables (`Tables 1–9`), and disambiguate Khademi table references (correcting `L179-180` to 1D heterogeneous DGM).
3. Purge `"Path A"` and raw Python identifiers; replace 15 non-ASCII en-dashes inside `$...$` with `--` or `\text{--}`; fix Ref `[8]` to Dixon (1996), add Wassiljewa/Mason–Saxena/Van Heerden, cite Ref `[12]` Deb et al. (2002), fix Refs `[7, 11, 15]` metadata, and unify numbered `[1]–[N]` style.

### Phase 4 — Elsevier Submission Package & Repo Hygiene (`P0-11`, `P0-12`, `P1-19`, `P1-21`, `P2-09`)
1. Export clean `elsarticle` LaTeX `.tex`/PDF (and/or submission DOCX) referencing `figures/*.pdf`.
2. Remove copyrighted `khademi2009.pdf` and `khademi2009_extracted.txt` from git (`git rm` + history rewrite before public release).
3. Remove/archive internal audit/course/legacy artifacts (`OPEN_ISSUES.md`, `FINAL_AUDIT.md`, `SWARM_REDTEAM_AUDIT.md`, `REVIEW_LOG.md`, `MODELING_AND_FORMULATION_CRITIQUE.md`, `ORIGINAL_REQUEST.md`, `AI_COMPLETE_PROJECT_DOSSIER.md`, `build_ai_dossier.py`, `baseline/`, `legacy/`, `figures/fig1..4`, root duplicate PNGs, broken `preview_server.mjs`), clean `.agents/`/`scratch/`/`run.log`/caches, add `LICENSE` + expanded `.gitignore` + root `requirements.txt`/`pyproject.toml`, and update `README.md`.
