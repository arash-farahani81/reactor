# A Critical Re-Assessment and Thermodynamic Ceiling Analysis of Thermally Coupled Methanol–Cyclohexane Reactors

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

A rigorous multiphysics simulation, forensic benchmarking, and multi-objective optimization framework evaluating a **Thermally Coupled Shell-and-Tube Reactor (TCR)** that pairs:

- **Tube Side (Exothermic):** Pressurized methanol synthesis ($\text{CO}/\text{CO}_2$ hydrogenation + RWGS over commercial $\text{Cu/ZnO/Al}_2\text{O}_3$, $P_0 = 76.98\text{ bar}$, $L = 7.022\text{ m}$, $N_{\text{tubes}} = 2962$, locked equal-throughput syngas feed $F_{\text{exo},0} = 0.640\text{ mol/s}$ per tube, baseline $\eta_{\text{exo}} = 0.35$).
- **Shell Side (Endothermic):** Cyclohexane dehydrogenation ($\text{C}_6\text{H}_{12} \rightleftharpoons \text{C}_6\text{H}_6 + 3\text{H}_2$ over $\text{Pt/Al}_2\text{O}_3$, $5\text{ mol}\%$ $\text{H}_2$ production co-feed, pressurized shell inlet to guarantee positive discharge pressure).

All numerical outputs are generated dynamically from `config.yaml` via `run_all.py` into `simulation_results.json`, then compiled automatically into `TCR_Methanol_Cyclohexane_Manuscript.md` and `simulation_summary.md` with zero hardcoded simulation results and automated numerical, citation, and LaTeX consistency verification.

---

## 1. Core Scientific Contributions

1. **Khademi et al. (2009) Forensic Benchmark Reconciliation:**
   - Reproduces the literature benchmark using exact Table 7/8 shell geometry ($D_{\text{shell}} = 0.060\text{ m}$, $A_{\text{shell}} = 1.44199 \times 10^{-3}\text{ m}^2$, $\varepsilon_{\text{shell}} = 0.39$) and authentic 3-reaction Graaf et al. (1988) kinetics via exact 3-to-2 stoichiometric projection ($r_{\text{meoh}} = r_1 + r_3$, $r_{\text{rwgs}} = r_2 - r_1$).
   - Documents two typographical errors in Khademi et al. Table 1 (CO hydrogenation $E_a$ misprinted as $63{,}000$ vs. $113{,}000\text{ J/mol}$; RWGS pre-exponential misprinted as $9.64 \times 10^6$ vs. $9.64 \times 10^{11}$) and the Table 4 cyclohexane equilibrium typo ($B = +3190\text{ K}$ vs. NIST-anchored Kirchhoff van 't Hoff thermodynamics, $-\Delta H_r^\circ / R \approx -24{,}704\text{ K}$).
   - Reports both **gross Eq. (28) methanol yield** (which includes the $+3.57\text{ percentage-point}$ recycle methanol offset) and **net $\text{CO}_x$ methanol yield**, explaining the cold-shell-inlet ($423.0\text{ K}$) sensible-heating and tube over-cooling mechanism.
2. **Optimal Temperature Profile (OTP) Thermodynamic Yield Ceiling:**
   - Computes the theoretical upper bound on single-pass methanol yield via a 5-node L-BFGS-B Optimal Temperature Profile (bounded by $T_{\max} = 535.0\text{ K}$) alongside the best isothermal tube benchmark at both $\eta_{\text{exo}} = 0.35$ and $\eta_{\text{exo}} = 1.00$.
   - Demonstrates that a fairly optimized conventional boiling-water methanol reactor (CMR) at identical throughput already operates close to the theoretical OTP ceiling, refuting yield-driven claims of TCR superiority.
3. **First-Law Battery-Limit Energy & FEHE Pinch Accounting:**
   - Strictly separates First-Law thermodynamic energy qualities—**external heating & steam-credit duties ($\text{MW}_{\text{th}}$)**, **cooling-water rejection ($\text{MW}_{\text{cw}}$)**, and **electrical shaft work ($\text{MW}_e$)**—and never sums across distinct energy grades.
   - Evaluates CMR medium-pressure steam recovery and feed–effluent heat-exchanger (FEHE, $\Delta T_{\min} = 15\text{ K}$) pinch integration against TCR cyclohexane vaporization/preheating, benzene–cyclohexane extractive distillation reboiler range ($1.5\text{–}2.5\text{ MJ/kg}_{\text{C}_6}$), flash vapor–liquid equilibrium slip, and 3-stage adiabatic hydrogen PSA compression work.
4. **Unified Dynamic Bauer–Schlünder Conduction, Centerline Safety & Shell Hydraulics:**
   - Couples dynamic Bauer–Schlünder radial conductivity $k_{er}(z)$ ($Pe_{hr} = 11.9432$ in tube), Li & Finlayson (1977) / Dixon (1996) Biot-dependent wall heat transfer, Wassiljewa–Mason–Saxena shell mixture conductivity, and Ergun / Eisfeld–Schnitzlein (2001) pressure drop.
   - Audits tube mechanical integrity (ASME SA-213 T22 Lamé hoop stress vs. $S_{\text{allow}} = 123.0\text{ MPa}$) and upward-flow shell bed-lifting ratio ($\Delta P_{\text{shell}} / P_{\text{bed}}$ vs. $0.85$ hold-down threshold, including annular wall-channeling sensitivity at $\varepsilon_{\text{shell}} = 0.45$).
5. **Dual Real-Gas Peng–Robinson EOS Audit:**
   - Evaluates both the optimized CMR and the NSGA-II TCR knee across Ideal Gas, PR-EOS equilibrium/compressibility ($K_\phi + Z$), and PR-EOS full-fugacity ($f_i = \phi_i p_i$, $k_{ij} = 0.0$) formulations.

---

## 2. Quick Start & Reproduction Commands

Ensure Python 3.10+ is installed, then install dependencies and run the pipeline:

```bash
# 1. Install Python scientific dependencies
pip install -r tcr/requirements.txt

# 2. Run the full numerical pipeline (CMR, TCR co/counter-current, NSGA-II,
#    Khademi benchmark, OTP ceiling, PR-EOS audit, sensitivity sweeps, and figures)
MPLBACKEND=Agg python run_all.py

# 3. Compile the manuscript from simulation_results.json and manuscript_template.md
python build_manuscript.py

# 4. Run automated numerical, citation bijection, Elsevier formatting, and LaTeX checks
python check_manuscript_consistency.py

# 5. Execute the full automated physics & regression verification suite
MPLBACKEND=Agg pytest tests/ -q
```

---

## 3. Repository Architecture

```text
.
├── LICENSE                                # MIT License
├── README.md                              # Repository guide & reproduction workflow
├── config.yaml                            # Physical, kinetic, transport & solver configuration
├── run_all.py                             # Master simulation pipeline -> simulation_results.json
├── build_manuscript.py                    # Template-driven manuscript compiler + LaTeX syntax gate
├── check_manuscript_consistency.py        # Automated numerical, citation & formatting consistency checker
├── manuscript_template.md                 # Dynamic manuscript template ({{ ... }} tags)
├── TCR_Methanol_Cyclohexane_Manuscript.md # Compiled manuscript
├── simulation_results.json                # Master numerical dataset backing all reported values
├── simulation_summary.md                  # Auto-generated executive performance summary
├── tcr/                                   # Core modular multiphysics package
│   ├── requirements.txt                   # Python scientific dependency manifest
│   ├── config.py                          # Typed configuration dataclasses & YAML loader
│   ├── thermo.py                          # Cp(T), Hi(T), NIST-anchored Kirchhoff Kp(T), PR-EOS
│   ├── geometry.py                        # Tube and annular unit-cell flow geometry
│   ├── transport.py                       # Wassiljewa shell k_g, Bauer-Schluender k_er, Dixon/Ergun
│   ├── kinetics.py                        # Production VBF (1996), authentic Graaf (1988), Itoh (1987)
│   ├── solvers.py                         # Stiff Radau IIA IVP, Picard BVP & solve_bvp cross-check
│   ├── metrics.py                         # Mass/enthalpy closures, steam credit, Lame stress & lifting
│   ├── optimize.py                        # Equal-throughput CMR optimization & TCR NSGA-II
│   ├── benchmark.py                       # Khademi (2009) forensic audit, OTP ceiling & PR-EOS audit
│   ├── plots.py                           # Publication-quality figures (Figures 1-6 inside figures/)
│   └── io.py                              # JSON serialization, summary & process thermal duties
├── tests/                                 # Automated physics & suite verification
│   ├── test_physics.py                    # Conservation, Kirchhoff consistency, PR-EOS, transport, ASME
│   └── test_full_suite.py                 # Determinism, no-hardcode, figures & manuscript gates
└── figures/                               # Canonical 600 DPI PNG and vector PDF figures (Figures 1-6)
```

---

## 4. License

This project is released under the [MIT License](LICENSE).
