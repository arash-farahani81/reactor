# A Critical Re-Assessment and Thermodynamic Ceiling Analysis of Thermally Coupled Methanol–Cyclohexane Reactors

**Authors:** Process Systems Engineering & Reaction Engineering Research Group  
**Keywords:** Thermally Coupled Reactor (TCR), Methanol Synthesis, Cyclohexane Dehydrogenation, Optimal Temperature Profile (OTP), Peng–Robinson EOS, Khademi (2009) Benchmark Forensics, Battery-Limit Energy Accounting, Bed-Lifting Hydraulics

---

## Abstract

Thermally coupled shell-and-tube reactors (TCRs) pairing exothermic methanol synthesis ($\text{CO}/\text{CO}_2$ hydrogenation over $\text{Cu/ZnO/Al}_2\text{O}_3$) with endothermic cyclohexane dehydrogenation ($\text{C}_6\text{H}_{12} \rightleftharpoons \text{C}_6\text{H}_6 + 3\text{H}_2$ over $\text{Pt/Al}_2\text{O}_3$) have been widely promoted in the process-intensification literature as a means to outperform conventional boiling-water-cooled methanol reactors (CMRs) while eliminating external cooling utilities. This study presents a rigorous, critical re-assessment and thermodynamic ceiling analysis of the methanol–cyclohexane TCR using a thermodynamically consistent, variable-property 1D pseudo-homogeneous fixed-bed model coupled with unified dynamic Bauer–Schlünder radial thermal conductivity, Peng–Robinson real-gas fugacities, and strict equal-throughput benchmarking ($F_{\text{exo},0} = 0.640\text{ mol/s}$ per tube across $N_{\text{tubes}} = 2962$ tubes, $L = 7.022\text{ m}$).

Five principal engineering findings reshape the techno-economic evaluation of this coupled architecture:
1. **Forensic Benchmark Reconciliation:** Independent verification of the canonical Khademi et al. (2009) benchmark reveals two severe typographical errors in their printed Table 1 methanol kinetic parameters (CO hydrogenation activation energy misprinted as $63{,}000$ vs. $113{,}000\text{ J/mol}$, and RWGS pre-exponential misprinted as $9.64 \times 10^{6}$ vs. $9.64 \times 10^{11}$ from Graaf et al., 1988) alongside a dual sign-and-magnitude typographical error in Table 4 for the cyclohexane equilibrium constant ($K_p$ printed with $+3190/T$ instead of the NIST-anchored Kirchhoff van 't Hoff slope $-\Delta H_r^\circ / R \approx -24{,}704\text{ K}$). Furthermore, Eq. (28) in Khademi et al. (2009) reports a *gross* methanol yield that includes inlet recycle methanol ($y_{\text{CH}_3\text{OH},0} = 0.0050$, contributing a fixed $+3.57\text{ percentage-point}$ baseline offset above net newly synthesized yield).
2. **Thermodynamic Ceiling (OTP) Analysis:** A 5-node L-BFGS-B Optimal Temperature Profile (OTP) ceiling analysis bounded by the $535.0\text{ K}$ copper sintering limit establishes a strict single-pass net methanol yield ceiling of $31.51\%$ ($35.08\%$ Eq. 28 gross) at the commercial pellet effectiveness factor $\eta_{\text{exo}} = 0.35$, and $38.32\%$ ($41.90\%$ gross) in the intrinsic limit $\eta_{\text{exo}} = 1.0$. Crucially, a fairly optimized boiling-water CMR at equal throughput already achieves $30.69\%$ net yield ($34.26\%$ gross, $225.49\text{ t/d}$)—within $0.82\text{ percentage points}$ of the theoretical OTP ceiling—demonstrating that thermal coupling cannot dramatically surpass a properly tuned conventional reactor in single-pass methanol yield.
3. **First-Law Battery-Limit Energy & Steam-Credit Accounting:** Reporting distinct First-Law energy qualities separately—heating duties ($\text{MW}_{\text{th}}$), cooling-water rejection ($\text{MW}_{\text{cw}}$), and electrical shaft work ($\text{MW}_e$)—eliminates misleading "zero-utility" accounting. While the TCR transfers $5.22\text{ MW}_{\text{th}}$ *in situ* across the tube wall with $0.0\text{ kW}$ of reaction-zone external cooling, the optimized CMR simultaneously recovers $6.98\text{ MW}_{\text{th}}$ of exportable medium-pressure steam credit from its boiling-water jacket. Across plant battery limits, the NSGA-II TCR knee point ($219.23\text{ t/d}$ methanol, $123.18\text{ t/d}$ co-produced benzene, $9.54\text{ t/d}$ hydrogen within an $\text{H}_2$-rich reformate stream) incurs $24.13\text{ MW}_{\text{th}}$ of feed vaporization/preheating and $31.33\text{ MW}_{\text{th}}$ of extractive distillation reboiler duty (yielding a net external heating penalty of $+48.38\text{ MW}_{\text{th}}$ relative to the optimized CMR), alongside separate flash-condenser cooling duties ($\text{MW}_{\text{cw}}$) and $0.53\text{ MW}_e$ of hydrogen PSA electrical shaft work.
4. **Unified Dynamic Radial Conduction, Centerline Safety & Shell Hydraulics:** Evaluating packed-bed radial conductivity dynamically via the Bauer–Schlünder correlation yields $k_{er,\text{mean}} = 11.32\text{ W/(m}\cdot\text{K)}$ at the TCR knee point (and $11.29\text{ W/(m}\cdot\text{K)}$ in the optimized CMR). Consequently, radial centerline temperature rises remain modest—$\Delta T_{\text{radial}} = 2.52\text{ K}$ in the optimized CMR ($T_{\text{centerline,max}} = 532.5\text{ K}$) and $0.83\text{ K}$ at the TCR knee point ($T_{\text{centerline,max}} = 530.9\text{ K}$)—validating the 1D approximation and keeping both optimized designs safely below the $535.0\text{ K}$ copper sintering threshold, whereas only the unoptimized co-current ($536.5\text{ K}$) and counter-current ($554.4\text{ K}$) baselines breach $535.0\text{ K}$. On the shell side, hydraulic stability auditing against static catalyst bed weight ($P_{\text{bed}} = 0.742\text{ bar}$) quantifies the upward-flow bed-lifting ratio at $\Delta P_{\text{shell}} / P_{\text{bed}} = 2.37$ (hold-down grid requirement: Required (bed-lifting ratio $\ge 0.85$)).
5. **Real-Gas Peng–Robinson EOS Audit:** Incorporating full Peng–Robinson fugacity coefficients at the optimized CMR operating point ($T_0 = 530.00\text{ K}$, $T_{\text{cool}} = 520.00\text{ K}$, $76.98\text{ bar}$) yields a negligible positive shift of $+0.13\text{ percentage points}$ ($30.69\% \to 30.82\%$)—an order of magnitude smaller than naive equilibrium-only estimates—because at high temperature and conversion, thermodynamic fugacity stabilization ($K_\phi < 1$) is almost completely cancelled by kinetic water inhibition from shifted RWGS (whereas at cooler kinetically limited conditions such as $500/518\text{ K}$, the net shift turns slightly negative).

---

## 1. Introduction & Critical Motivation

### 1.1 Industrial Methanol Synthesis and the Thermal Coupling Hypothesis
Commercial methanol synthesis converts pressurized synthesis gas ($\text{H}_2/\text{CO}/\text{CO}_2$, $50\text{–}100\text{ bar}$, $480\text{–}540\text{ K}$) over $\text{Cu/ZnO/Al}_2\text{O}_3$ catalysts via exothermic hydrogenation reactions coupled with the endothermic reverse water-gas shift (RWGS) reaction. Because copper crystallites sinter rapidly above $535\text{–}550\text{ K}$ while equilibrium conversion deteriorates monotonically with rising temperature, industrial Lurgi-type reactors pack catalyst inside narrow tubes ($D_{\text{in}} = 0.038\text{ m}$) surrounded by boiling water. Crucially, that boiling-water jacket is not merely a waste-heat sink: it recovers the enthalpy of reaction as exportable medium-pressure steam ($20\text{–}40\text{ bar}$), offsetting upstream compression and distillation energy demands.

Thermally coupled reactors (TCRs) replace the boiling-water jacket with a second catalytic bed in the shell carrying an endothermic reaction—most prominently cyclohexane dehydrogenation ($\text{C}_6\text{H}_{12} \rightleftharpoons \text{C}_6\text{H}_6 + 3\text{H}_2$, $\Delta H_{298}^\circ = +205.4\text{ kJ/mol}$) over $\text{Pt/Al}_2\text{O}_3$, proposed for liquid organic hydrogen carrier (LOHC) release and chemical co-production (Khademi et al., 2009). Prior optimization studies frequently claim significant methanol yield improvements alongside "zero cooling utility" operation. However, a rigorous engineering appraisal reveals five critical blind spots in earlier literature:

1. **Unverified Literature Kinetics & Equilibrium Typos:** Published TCR benchmark papers contain severe typographical errors in printed kinetic activation energies, pre-exponential factors, and endothermic equilibrium correlations, as well as a gross yield metric (Eq. 28) that folds inlet recycle methanol into reported conversion yields.
2. **Absence of a Thermodynamic Ceiling Benchmark:** Comparing a tuned TCR against an *unoptimized* baseline CMR conflates thermal coupling benefits with simple inlet-temperature optimization. Without computing the theoretical Optimal Temperature Profile (OTP) ceiling under identical kinetic and thermal sintering bounds, the true thermodynamic headroom available to any thermal-management scheme remains obscured.
3. **Incomplete Battery-Limit Energy Accounting:** Treating boiling-water heat removal in a CMR as a pure utility penalty ignores its valuable steam-generation credit, while treating TCR reaction-zone heat integration as "free" ignores cyclohexane vaporization/preheating, low single-pass equilibrium conversion, and the energy-intensive extractive distillation required to break the benzene–cyclohexane azeotrope ($\Delta T_{\text{bp}} = 0.6\text{ K}$).
4. **Inconsistent Radial Conductivity & Ignored Shell Bed-Lifting Hydraulics:** Fixed-bed thermal analyses that apply artificially low static radial conductivities ($k_{er}$) misstate centerline sintering margins, while shell-side packed beds subjected to high Ergun pressure drops in upward-flow configurations face fluidization and bed-lifting risks unless audited against catalyst bed weight ($\Delta P_{\text{shell}} / P_{\text{bed}}$).
5. **Mischaracterized High-Pressure Real-Gas Effects:** At $77\text{ bar}$, polar $\text{CH}_3\text{OH}$ and $\text{H}_2\text{O}$ exhibit sub-unity fugacity coefficients. Evaluating real-gas Peng–Robinson thermodynamics solely via equilibrium ratios omits the competing kinetic consequence of shifted RWGS water formation and surface water inhibition, which largely offsets thermodynamic fugacity stabilization at high-temperature optimized operation.

### 1.2 Scope and Contributions of This Study
This work resolves each of these five gaps within a single-source-of-truth (SSOT) multiphysics simulation framework where every conservation law, thermodynamic derivative, and transport correlation is verified to machine or tight numerical precision:
- **(a) Khademi et al. (2009) Forensic Audit:** Exact reproduction using Khademi Table 7/8 shell geometry ($D_{\text{shell}} = 0.060\text{ m}$, $A_{\text{shell}} = 1.44199 \times 10^{-3}\text{ m}^2$, $\varepsilon_{\text{shell}} = 0.39$), reconciliation of Table 1 and Table 4 typographical errors, exact 3-to-2 Graaf stoichiometric projection, and transparent dual reporting of gross Eq. (28) versus net $\text{CO}_x$ methanol yields.
- **(b) Optimal Temperature Profile (OTP) Ceiling Analysis:** 5-node L-BFGS-B optimal temperature trajectory and best isothermal reactor ceilings at $\eta_{\text{exo}} = 0.35$ and $\eta_{\text{exo}} = 1.0$, proving that an equal-throughput optimized CMR already operates near the theoretical kinetic-thermodynamic ceiling.
- **(c) Fair Battery-Limit Energy & Steam-Credit Accounting:** Full comparison of CMR steam-generation thermal credit against TCR feed conditioning, extractive distillation reboiler duty, flash condensation, and hydrogen PSA compression work.
- **(d) Unified Dynamic Radial Conduction & Shell Hydraulic Stability:** Implementation of dynamic Bauer–Schlünder $k_{er}(z)$ for centerline hotspot verification alongside upward-flow bed-lifting ratio ($\Delta P_{\text{shell}} / P_{\text{bed}}$) and hold-down grid flagging.
- **(e) Coupled Real-Gas Peng–Robinson EOS Audit:** Quantitative comparison of full PR-EOS fugacity kinetics against ideal-gas kinetics, explaining the physical mechanism of the real-gas yield shift.

---

## 2. Mathematical Modeling & Physical Formulations

### 2.1 Reactor Geometry, Catalyst Beds, and Feed Specifications
The industrial benchmark basis follows a commercial multi-tubular shell-and-tube Lurgi methanol converter scale ($N_{\text{tubes}} = 2962$ tubes, industrial bundle-scaling basis), with single-tube dimensions from Khademi et al. (2009) Table 7 ($L = 7.022\text{ m}$, $D_{\text{in}} = 0.038\text{ m}$, $D_{\text{out}} = 0.042\text{ m}$, carbon steel wall $K_w = 48.0\text{ W/(m}\cdot\text{K)}$). For the production unit-cell model, tubes are arranged on a triangular pitch ($p_t = 0.05523\text{ m}$, $p_t / D_{\text{out}} = 1.315$), yielding an equivalent shell unit-cell diameter $D_{\text{shell,eff}} = 0.058\text{ m}$ and shell flow area $A_{\text{shell}} = \frac{\pi}{4}(D_{\text{shell,eff}}^2 - D_{\text{out}}^2) = 1.2566 \times 10^{-3}\text{ m}^2$. For exact literature benchmarking against Khademi et al. (2009) Tables 7–8, the benchmark module overrides shell geometry to their published $D_{\text{shell}} = 0.060\text{ m}$ ($A_{\text{shell}} = 1.44199 \times 10^{-3}\text{ m}^2$) and $\varepsilon_{\text{shell}} = 0.39$.

| Parameter | Exothermic Tube ($\text{Cu/ZnO/Al}_2\text{O}_3$) | Endothermic Shell ($\text{Pt/Al}_2\text{O}_3$) | Source / Notes |
| :--- | :--- | :--- | :--- |
| **Reactor Length $L$** | $7.022\text{ m}$ | $7.022\text{ m}$ | Khademi et al. (2009), Table 7 |
| **Flow Diameters** | $D_{\text{in}} = 0.038\text{ m}$, $D_{\text{out}} = 0.042\text{ m}$ | $D_{\text{shell,eff}} = 0.058\text{ m}$ ($0.060\text{ m}$ bench.) | Triangular unit-cell / Table 8 |
| **Catalyst Pellet Diameter $d_p$** | $5.47 \times 10^{-3}\text{ m}$ | $3.55 \times 10^{-3}\text{ m}$ | Khademi et al. (2009), Tables 7 & 8 |
| **Catalyst Bulk Density $\rho_b$** | $1140.0\text{ kg/m}^3$ | $1077.0\text{ kg/m}^3$ | Khademi et al. (2009); Itoh (1987) |
| **Bed Void Fraction $\varepsilon$** | $0.39$ | $0.40$ ($0.39$ bench.) | Table 7 / Production & Table 8 |
| **Baseline Effectiveness $\eta$** | $0.35$ (industrial lumped baseline); $1.0$ (Graaf bench.) | $1.0$ | Lumped commercial pellet baseline (cf. Froment et al., 2011); bounded via $\eta_{\text{exo}}$ sweep |
| **Inlet Pressure $P_0$** | $76.98\text{ bar}$ | $2.50\text{ bar}$ prod. ($1.013\text{ bar}$ bench.) | Pressurized shell prevents vacuum |
| **Inlet Flow Rate $F_0$ (per tube)** | $0.640\text{ mol/s}$ (strictly locked) | $0.040\text{ mol/s}$ prod. ($0.111\text{ mol/s}$ bench.) | Equal-throughput rule |
| **Feed Composition (mol frac.)** | $\text{H}_2: 0.6590$, $\text{CO}_2: 0.0940$, $\text{CO}: 0.0460$, $\text{CH}_3\text{OH}: 0.0050$, $\text{H}_2\text{O}: 0.0004$, $\text{CH}_4: 0.1026$, $\text{N}_2: 0.0930$ | Prod.: $95\%\text{ C}_6\text{H}_{12} / 5\%\text{ H}_2$; Bench.: $10\%\text{ C}_6\text{H}_{12} / 90\%\text{ Ar}$ | Table 7; $5\%\text{ H}_2$ co-feed avoids coking & rate singularity |

#### Mechanical Tube-Wall Integrity (ASME Section VIII)
Under the worst-case differential pressure across the tube wall ($\Delta P_{\max} = 76.98 - 1.0 = 75.98\text{ bar}$, wall thickness $t = 2.0\text{ mm}$, $R_{\text{in}} = 19.0\text{ mm}$), the thin-wall hoop stress is $\sigma_\theta = \Delta P_{\max} R_{\text{in}} / t = 75.9\text{ MPa}$, corresponding to an ASME Section VIII Division 1 safety factor of $1.82$ against SA-213 T11 allowable stress at $535\text{ K}$ ($\approx 138\text{ MPa}$).

### 2.2 Unified Dynamic Radial Conductivity, Wall Heat Transfer, and Shell Hydraulics

#### Dynamic Bauer–Schlünder Effective Radial Conductivity ($k_{er}$)
In packed-bed methanol tubes with low tube-to-pellet aspect ratio ($D_{\text{in}}/d_p = 6.95$), radial heat dispersion is strongly dominated by convective mixing at high superficial mass flux ($Re_p \sim 1000\text{–}1400$). Rather than assuming an artificially static low radial conductivity, the model evaluates the effective radial thermal conductivity dynamically along the bed using the unified Bauer–Schlünder correlation:
$$k_{er}(z) = k_{er}^0 + \frac{Re_p(z)\, Pr(z)}{Pe_{hr}}\, k_g(z), \qquad Pe_{hr} = 8.0 \left[2 - \left(1 - \frac{2 d_p}{D_{\text{in}}}\right)^2\right]$$
where $k_{er}^0$ is the stagnant packed-bed conductivity and $k_g(z)$ is the local gas thermal conductivity. Using this unified dynamic $k_{er}(z)$, the local centerline catalyst temperature is reconstructed from the volumetric reaction heat release $q_v(z) = |Q_{\text{wall}}(z)| / A_{\text{tube}}$ via the parabolic radial conduction profile:
$$T_{\text{centerline}}(z) = T_{\text{mean}}(z) + \frac{q_v(z)\, R_{\text{in}}^2}{8\, k_{er}(z)}$$
Across the equal-throughput production regimes, dynamic convective dispersion produces $k_{er,\text{mean}} = 11.32\text{ W/(m}\cdot\text{K)}$ at the TCR knee point (and $11.29\text{ W/(m}\cdot\text{K)}$ in the optimized CMR). Because convective radial mixing is high, radial centerline gradients remain small ($\Delta T_{\text{radial}} = 2.52\text{ K}$ in the optimized CMR, $T_{\text{centerline,max}} = 532.5\text{ K}$; $\Delta T_{\text{radial}} = 0.83\text{ K}$ at the TCR knee point, $T_{\text{centerline,max}} = 530.9\text{ K}$)—validating the 1D pseudo-homogeneous approximation and keeping both optimized designs safely below $535.0\text{ K}$, whereas unoptimized co-current ($536.5\text{ K}$) and counter-current ($554.4\text{ K}$) baselines exceed the sintering limit. Explicitly bounding $T_{\text{centerline,max}} \le 535.0\text{ K}$ ensures catalyst thermal protection across all operating modes.

#### Variable Gas Conductivity (Wassiljewa–Mason–Saxena) and Overall Heat Transfer Coefficient $U(z)$
Local gas mixture thermal conductivity on both tube and shell sides is evaluated via the Wassiljewa equation with Mason–Saxena interaction parameters:
$$k_{\text{mix}} = \sum_i \frac{y_i k_i}{\sum_j y_j \Phi_{ij}}, \qquad \Phi_{ij} = \frac{\left[1 + (\mu_i / \mu_j)^{1/2} (M_{w,j} / M_{w,i})^{1/4}\right]^2}{\left[8(1 + M_{w,i} / M_{w,j})\right]^{1/2}}$$
On the shell side, hydrogen generation progressively enriches the low-conductivity cyclohexane vapor ($k_g \approx 0.0245\text{ W/(m}\cdot\text{K)}$) with high-conductivity $\text{H}_2$ ($k_g \approx 0.2580\text{ W/(m}\cdot\text{K)}$), elevating the local heat transfer coefficient downstream. Wall heat transfer coefficients $h_{w,\text{tube}}(z)$ and $h_{w,\text{shell}}(z)$ are calculated dynamically via the Dixon (1997) / Li & Finlayson (1977) packed-bed correlations, yielding the local overall heat transfer coefficient referenced to the tube inner area ($a_H = \pi D_{\text{in}}$):
$$\frac{1}{U(z)} = \frac{1}{h_{w,\text{tube}}(z)} + \frac{D_{\text{in}}}{2 K_w} \ln\!\left(\frac{D_{\text{out}}}{D_{\text{in}}}\right) + \frac{D_{\text{in}}}{D_{\text{out}}\, h_{w,\text{shell}}(z)}$$
For the conventional boiling-water reactor (CMR), the shell resistance is replaced by the boiling-water film coefficient $h_{\text{cool}} = 6000\text{ W/(m}^2\cdot\text{K)}$.

#### Shell-Side Upward-Flow Bed-Lifting Hydraulic Audit
Packed-bed pressure drop is governed by the Ergun (1952) equation with Eisfeld–Schnitzlein (2001) wall-effect corrections:
$$\frac{dP}{dz} = -\left[\frac{150\, \mu\, (1-\varepsilon)^2}{\varepsilon^3 d_p^2} u_s + \frac{1.75\, (1-\varepsilon)}{\varepsilon^3 d_p} \rho_g u_s^2\right]$$
In counter-current or vertical upflow shell arrangements, an excessive frictional pressure drop across the annular $\text{Pt/Al}_2\text{O}_3$ bed can exceed the gravitational weight per unit area of the catalyst column, causing bed lifting, channeling, and attrition. The static bed weight pressure is:
$$P_{\text{bed}} = \rho_{b,\text{endo}}\, g\, L = 1077.0 \times 9.80665 \times 7.022 \times 10^{-5} = 0.742\text{ bar}$$
We define the dimensionless **bed-lifting ratio** as:
$$\mathcal{R}_{\text{lift}} \equiv \frac{\Delta P_{\text{shell}}}{P_{\text{bed}}}$$
Whenever $\mathcal{R}_{\text{lift}} \ge 0.85$ (applying a standard $15\%$ fluidization safety margin), upward shell flow is hydraulically unstable without mechanical restraint and is explicitly flagged as requiring a top **catalyst hold-down grid** (or downflow shell orientation).

### 2.3 Thermodynamically Consistent Reaction Kinetics & Real-Gas Fugacities

#### Production Exothermic Kinetics: Vanden Bussche & Froment (1996)
Production simulations employ the two-independent-reaction Vanden Bussche & Froment (1996) mechanism over commercial $\text{Cu/ZnO/Al}_2\text{O}_3$:
$$\text{(R1) }\ \text{CO}_2 + 3\text{H}_2 \rightleftharpoons \text{CH}_3\text{OH} + \text{H}_2\text{O}, \qquad \Delta H_{298}^\circ = -49.5\text{ kJ/mol}$$
$$\text{(R2) }\ \text{CO}_2 + \text{H}_2 \rightleftharpoons \text{CO} + \text{H}_2\text{O}, \qquad \Delta H_{298}^\circ = +41.2\text{ kJ/mol}$$
using component fugacities $f_i = \phi_i y_i P$ from the Peng–Robinson equation of state (PR-EOS) with van der Waals mixing rules:
$$r_{\text{MeOH}} = \eta_{\text{exo}} \frac{k_5'\, f_{\text{CO}_2}\, f_{\text{H}_2} \left[1 - \frac{1}{K_{\text{eq},1}} \frac{f_{\text{CH}_3\text{OH}} f_{\text{H}_2\text{O}}}{f_{\text{CO}_2} f_{\text{H}_2}^3}\right]}{\left(1 + K_{\text{ad},1} \frac{f_{\text{H}_2\text{O}}}{f_{\text{H}_2}} + K_{\text{ad},2} \sqrt{f_{\text{H}_2}} + K_{\text{ad},3} f_{\text{H}_2\text{O}}\right)^3}$$
$$r_{\text{RWGS}} = \eta_{\text{exo}} \frac{k_1'\, f_{\text{CO}_2} \left[1 - \frac{1}{K_{\text{eq},2}} \frac{f_{\text{CO}} f_{\text{H}_2\text{O}}}{f_{\text{CO}_2} f_{\text{H}_2}}\right]}{1 + K_{\text{ad},1} \frac{f_{\text{H}_2\text{O}}}{f_{\text{H}_2}} + K_{\text{ad},2} \sqrt{f_{\text{H}_2}} + K_{\text{ad},3} f_{\text{H}_2\text{O}}}$$
Baseline production optimizations apply an industrial lumped pellet effectiveness baseline of $\eta_{\text{exo}} = 0.35$ (`use_dynamic_thiele = False`; reflecting intrapellet diffusion resistance in commercial $5.47\text{ mm}$ pellets, rather than an intrinsic constant from Vanden Bussche & Froment, 1996, whose rate law is intrinsic) identically across all CMR and TCR configurations; the full impact of intrapellet diffusion is bounded separately via the $\eta_{\text{exo}} \in [0.20, 1.00]$ sensitivity sweep (Section 5.5) and dual-$\eta$ OTP ceilings ($\eta_{\text{exo}} = 0.35$ and $1.00$, Section 5.1).

#### Benchmark Exothermic Kinetics: Authentic Graaf et al. (1988) & Exact 3-to-2 Stoichiometric Projection
To audit Khademi et al. (2009), the benchmark module implements the authentic 3-reaction Graaf et al. (1988) kinetics over CO hydrogenation ($r_1$), RWGS ($r_2$), and $\text{CO}_2$ hydrogenation ($r_3$). Because CO hydrogenation ($\text{CO} + 2\text{H}_2 \rightleftharpoons \text{CH}_3\text{OH}$) is the exact linear difference $\text{R1} - \text{R2}$, the 3-reaction rates map onto the 2-reaction independent VBF stoichiometric basis without loss of exactness via:
$$r_{\text{meoh}} = r_1 + r_3, \qquad r_{\text{rwgs}} = r_2 - r_1$$
This exact projection preserves every individual species production rate ($R_{\text{H}_2}, R_{\text{CO}_2}, R_{\text{CO}}, R_{\text{CH}_3\text{OH}}, R_{\text{H}_2\text{O}}$), C/H/O elemental conservation to machine precision ($<10^{-14}$), and Hess's Law enthalpy release: $\Delta H_1 r_1 + \Delta H_2 r_2 + \Delta H_3 r_3 \equiv \Delta H_{\text{meoh}} r_{\text{meoh}} + \Delta H_{\text{rwgs}} r_{\text{rwgs}}$.

#### Endothermic Kinetics & NIST-Anchored Kirchhoff Thermodynamics
Cyclohexane dehydrogenation over $\text{Pt/Al}_2\text{O}_3$ ($\text{C}_6\text{H}_{12} \rightleftharpoons \text{C}_6\text{H}_6 + 3\text{H}_2$, $\Delta H_{298}^\circ = +205.4\text{ kJ/mol}$) follows the reversible Langmuir–Hinshelwood rate law of Itoh (1987) and Khademi et al. (2009) with microscopic reversibility guaranteed by evaluating $K_p(T)$ from exact Kirchhoff integration of Shomate/polynomial heat capacities anchored to NIST Chemistry WebBook standard entropies ($\Delta S_{r,298}^\circ = S_{298,\text{C}_6\text{H}_6}^\circ + 3 S_{298,\text{H}_2}^\circ - S_{298,\text{C}_6\text{H}_{12}}^\circ = 362.96\text{ J/(mol}\cdot\text{K)}$):
$$\frac{d \ln K_p(T)}{dT} = \frac{\Delta H_r^\circ(T)}{R T^2}, \qquad r_{\text{CH}} = \eta_{\text{endo}} \frac{k(T) \left(p_{\text{CH}} - \frac{p_{\text{B}}\, p_{\text{H}_2}^3}{K_p(T)}\right)}{p_{\text{H}_2}^3 / K_p(T) + K_B(T)\, p_{\text{CH}}}$$
(expressed equivalently in standard Itoh denominator form with $5\text{ mol}\%$ $\text{H}_2$ co-feed in production to suppress catalyst coking and eliminate the $p_{\text{H}_2} \to 0$ rate singularity). Exact thermodynamic consistency ($R T^2 d\ln K_p / dT \equiv \Delta H_r^\circ(T)$ to $<10^{-8}$) is verified across $350\text{–}650\text{ K}$ for all three reactions.

### 2.4 Governing Conservation Equations & Yield Definitions
The steady-state 1D pseudo-homogeneous mass, energy, and momentum balances are:
$$\frac{dF_{i,\text{tube}}}{dz} = A_{\text{tube}} \rho_{b,\text{exo}} \sum_{j} \nu_{i,j} r_{j,\text{exo}}, \qquad \frac{dF_{k,\text{shell}}}{dz} = \pm A_{\text{shell}} \rho_{b,\text{endo}} \sum_{m} \nu_{k,m} r_{m,\text{endo}}$$
$$\frac{dT_{\text{tube}}}{dz} = \frac{A_{\text{tube}} \rho_{b,\text{exo}} \sum (-\Delta H_{r,j}) r_j - Q_{\text{wall}}(z)}{\sum F_{i,\text{tube}} C_{p,i}(T)}, \qquad \frac{dT_{\text{shell}}}{dz} = \pm \frac{A_{\text{shell}} \rho_{b,\text{endo}} \sum (-\Delta H_{r,m}) r_m + Q_{\text{wall}}(z)}{\sum F_{k,\text{shell}} C_{p,k}(T)}$$
where $Q_{\text{wall}}(z) = U(z) a_H (T_{\text{tube}}(z) - T_{\text{shell}}(z))$ and the $+$ / $-$ sign denotes co-current / counter-current shell flow.

To eliminate ambiguity when comparing against Khademi et al. (2009), **both** methanol yield metrics are reported throughout this manuscript:
1. **Khademi Eq. (28) Gross Methanol Yield** (includes the $0.50\text{ mol}\%$ recycle methanol already entering in the feed, adding a constant $+0.0050 / (0.0940 + 0.0460) = +3.57\text{ percentage-point}$ offset):
   $$\text{Yield}_{\text{MeOH,Eq.28}} = \frac{F_{\text{CH}_3\text{OH},\text{out}}}{F_{\text{CO}_2,\text{in}} + F_{\text{CO},\text{in}}} \times 100\%$$
2. **Net Carbon-Oxide Methanol Yield** (newly synthesized methanol per mole of entering $\text{CO}_x$):
   $$\text{Yield}_{\text{MeOH,net}} = \frac{F_{\text{CH}_3\text{OH},\text{out}} - F_{\text{CH}_3\text{OH},\text{in}}}{F_{\text{CO}_2,\text{in}} + F_{\text{CO},\text{in}}} \times 100\%$$

---

## 3. Numerical Solution Strategy & Counter-Current Stability Analysis

```mermaid
flowchart TD
    subgraph CoCurrent ["Co-Current & CMR Simulation (IVP)"]
        A1["Inlet State at z = 0 (F_exo = 0.640 mol/s)"] --> B1["Stiff Radau IIA ODE Solver (rtol=1e-7, atol=1e-9)"]
        B1 --> C1["Conservation & Unified Dynamic k_er Audit"]
    end

    subgraph CounterCurrent ["Counter-Current Simulation (Two-Point BVP)"]
        A2["Initial Shell Profile Guess"] --> B2["Tube Forward Integration (z = 0 to L)"]
        B2 --> C2["Shell Physical-Flow Integration (z = L to 0)"]
        C2 --> D2{"Triple Residual Check: dT < 1e-3 K, dF/F < 1e-5, dP < 1 Pa"}
        D2 -- No --> E2["Under-Relaxation (alpha = 0.70)"]
        E2 --> B2
        D2 -- Yes --> F2["Unrelaxed Final Pass + solve_bvp Cross-Check"]
    end

    subgraph CeilingOpt ["OTP Ceiling & Equal-Throughput NSGA-II"]
        G1["5-Node L-BFGS-B OTP Ceiling (T <= 535 K)"] --> H1["Theoretical Yield Limit"]
        G2["NSGA-II: T_exo,0, T_endo,0, F_endo,0, P_endo,0"] --> H2["Pareto Front & Hydraulic/Sintering Audit"]
    end
```

### 3.1 Picard Fixed-Point Convergence & Counter-Current Regenerative Feedback ($\mathcal{C} = 0.361$)
Co-current and CMR initial-value problems are integrated via `scipy.integrate.solve_ivp` (Radau IIA, $r_{\text{tol}} = 10^{-7}$, $a_{\text{tol}} = 10^{-9}$, $300$ axial nodes). Counter-current two-point boundary-value problems are solved via under-relaxed Picard iteration ($\alpha = 0.70$) enforcing triple convergence ($\max |\Delta T| < 10^{-3}\text{ K}$, $\max |\Delta F_i / F_i| < 10^{-5}$, $\max |\Delta P| < 1.0\text{ Pa}$), followed by a final unrelaxed pass and independent `scipy.integrate.solve_bvp` collocation verification. At the baseline operating point, under-relaxed Picard converges reliably in **$33$ iterations**.

Evaluating the baseline stream thermal capacity flow rates clarifies counter-current thermal feedback:
$$\dot{C}_{\text{tube}} = F_{\text{exo},0} C_{p,\text{tube}} = (0.640)(32.0) = 20.48\text{ W/K}, \qquad \dot{C}_{\text{shell}} = F_{\text{endo},0} C_{p,\text{shell}} = (0.040)(185.0) = 7.40\text{ W/K}$$
$$\mathcal{C} \equiv \frac{\dot{C}_{\text{shell}}}{\dot{C}_{\text{tube}}} = \frac{7.40}{20.48} = \mathbf{0.361} \ll 1.0$$
Because $\mathcal{C} = 0.361 < 1.0$, the counter-flowing shell stream heats up above the tube feed temperature ($503.15\text{ K}$) as it approaches $z = 0$, preheating the incoming syngas via counter-current regenerative thermal feedback (analogous to Van Heerden autothermal heat feedback). This shifts reaction ignition upstream and elevates the counter-current peak bulk temperature to $553.4\text{ K}$ (centerline $554.4\text{ K}$) compared with $535.9\text{ K}$ in co-current operation. Importantly, multi-start tests initialized from cold, linear, and hot shell temperature guesses at the baseline operating point converge to a **unique steady state**; establishing whether true Van Heerden steady-state multiplicity or ignition/extinction bifurcation branches arise at other operating conditions (e.g., higher feed temperatures or lower shell flows) would require formal arc-length parametric continuation and is not claimed from baseline fixed-point convergence alone.

### 3.2 Equal-Throughput Multi-Objective Optimization (NSGA-II) & OTP Formulation
To guarantee a fair, throughput-consistent comparison, all CMR and TCR optimizations lock $F_{\text{exo},0} = 0.640\text{ mol/s}$ per tube and $\eta_{\text{exo}} = 0.35$ (`use_dynamic_thiele = False`). The NSGA-II problem minimizes $[- \text{Yield}_{\text{MeOH,net}},\, -\dot{n}_{\text{Benzene}},\, T_{\text{max,exo}}]$ over $T_{\text{exo},0} \in [490, 530]\text{ K}$, $T_{\text{endo},0} \in [460, 510]\text{ K}$, $F_{\text{endo},0} \in [0.025, 0.080]\text{ mol/s}$, and $P_{\text{endo},0} \in [2.0, 3.0]\text{ bar}$, subject to the copper sintering constraint $T_{\text{centerline,max}} \le 535.0\text{ K}$ and positive shell discharge constraint $P_{\text{shell,out}} \ge 1.10\text{ bar}$ ($1.15\text{ bar}$ at knee selection).

Independently, the **Optimal Temperature Profile (OTP)** problem determines the theoretical upper bound on single-pass methanol yield achievable by *any* conceivable axial thermal profile $T_{\text{exo}}(z) \in [450.0, 535.0]\text{ K}$ under identical tube geometry, pressure ($76.98\text{ bar}$), feed ($0.640\text{ mol/s}$), and VBF kinetics. Five axial temperature nodes linearly interpolated across $z \in [0, L]$ are optimized via L-BFGS-B alongside a 1D bounded Brent search for the best isothermal reactor temperature $T_{\text{iso}}^* \in [460.0, 535.0]\text{ K}$.

---

## 4. Khademi et al. (2009) Benchmark Forensics & Typo Proof

### 4.1 Forensic Audit of Printed Table 1 and Table 4 Typographical Errors
Direct inspection of Khademi et al. (2009) reveals three critical discrepancies between their printed tables and thermodynamically/kinetically authentic equations:

1. **Table 1 Kinetic Typos & Reaction Indexing:** Khademi et al. (2009) define Eq. (1) as CO hydrogenation ($k_1$), Eq. (2) as $\text{CO}_2$ hydrogenation ($k_2$), and Eq. (3) as RWGS ($k_3$), citing Graaf et al. (1988). In our code convention (`kinetics_graaf_benchmark`), `(r1, r2, r3)` follows Graaf et al.'s original ordering (`r1` = CO hydrogenation, `r2` = RWGS, `r3` = $\text{CO}_2$ hydrogenation). Cross-checking Khademi Table 1 against Graaf et al. (1988) exposes two severe misprints:
   - **CO Hydrogenation ($k_1$, Khademi Table 1 $k_1$):** Printed as $A = 4.89 \times 10^7$, $B = -63{,}000\text{ J/mol}$, whereas authentic Graaf et al. (1988) is $B = -113{,}000\text{ J/mol}$. At $503.15\text{ K}$, this $50\text{ kJ/mol}$ activation-energy typo inflates $k_1$ by a factor of $\exp(50000 / (8.31446 \times 503.15)) \approx 1.55 \times 10^5$.
   - **RWGS ($r_2$ in Graaf/code, printed as $k_3$ in Khademi Table 1):** Printed as $A = 9.64 \times 10^6$, $B = -152{,}900\text{ J/mol}$, whereas authentic Graaf et al. (1988) is $A = 9.64 \times 10^{11}$—five orders of magnitude larger.
   - **$\text{CO}_2$ Hydrogenation ($r_3$ in Graaf/code, printed as $k_2$ in Khademi Table 1):** Printed accurately as $A = 1.09 \times 10^5$, $B = -87{,}500\text{ J/mol}$.
2. **Table 4 Equilibrium Constant ($K_p$) Typo Proof:** Khademi Table 4 literally prints the cyclohexane dehydrogenation equilibrium constant in the form $K_p = A \exp(B/T)$ with $A = 4.89 \times 10^{35}\text{ Pa}^3$ and **positive** $B = +3190\text{ K}$ (missing the endothermic minus sign, which would imply an *exothermic* dehydrogenation reaction). Even when the endothermic minus sign is restored as $K_p = 4.89 \times 10^{35} \exp(-3190/T)$ (the `khademi_literal` diagnostic sub-mode evaluated below), the apparent van 't Hoff slope is $-\Delta H_r / R = -3190.0\text{ K}$ ($\Delta H_{\text{app}} \approx +26.5\text{ kJ/mol}$), yielding $K_p \sim 10^{32}\text{ Pa}^3$ and completely eliminating the thermodynamic equilibrium ceiling. In reality, NIST-anchored Kirchhoff thermodynamics for $\text{C}_6\text{H}_{12} \rightleftharpoons \text{C}_6\text{H}_6 + 3\text{H}_2$ ($\Delta H_{298}^\circ = +205.4\text{ kJ/mol}$, $\Delta S_{r,298}^\circ = 362.96\text{ J/(mol}\cdot\text{K)}$) mandates a true slope of $-\Delta H_r / R = -24703.9\text{ K}$—a factor of **$7.74\times$** steeper thermal sensitivity than printed in Table 4.

### 4.2 Exact Table 7/8 Benchmark Reproduction (Gross Eq. 28 vs. Net $\text{CO}_x$ Yield)
Using exact Khademi Table 7/8 shell geometry ($D_{\text{shell}} = 0.060\text{ m}$, $A_{\text{shell}} = 1.44199 \times 10^{-3}\text{ m}^2$, $\varepsilon_{\text{shell}} = 0.39$), authentic Graaf et al. (1988) kinetics ($\eta_{\text{exo}} = 1.0$) with the exact 3-to-2 stoichiometric projection ($r_{\text{meoh}} = r_1 + r_3$, $r_{\text{rwgs}} = r_2 - r_1$), industrial Lurgi CMR conditions ($T_0 = 503.15\text{ K}$, $T_{\text{cool}} = 515.0\text{ K}$), and Table 9 DE-optimized OTCR conditions ($T_{\text{exo},0} = 527.8\text{ K}$, $T_{\text{endo},0} = 423.0\text{ K}$, $F_{\text{endo},0} = 0.111\text{ mol/s}$, $10\%\text{ C}_6\text{H}_{12}/90\%\text{ Ar}$ at $1.013\text{ bar}$), Table 1 contrasts literature claims against thermodynamically consistent simulations.

| Benchmark Case | Kinetics & Shell $K_p$ | Gross Yield Eq. (28) (%) | Net $\text{CO}_x$ Yield (%) | $\text{CO}_2$ Conv. (%) | $\text{C}_6\text{H}_{12}$ Conv. (%) | Peak $T_{\text{max}}$ (K) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **Khademi (2009) Published CMR** | Graaf (1988), $\eta = 1.0$, Lurgi | $38.83\%$ | — | — | — | — |
| **Khademi (2009) Published OTCR (Table 9)** | Graaf (1988), $\eta = 1.0$, Table 4 | $40.02\%$ | — | — | $100.00\%$ | $531.0\text{ K}$ |
| **Simulated CMR (Authentic Graaf, Table 7)** | Authentic Graaf (1988), $\eta = 1.0$ | $38.95\%$ | $35.38\%$ | $26.57\%$ | — | $523.9\text{ K}$ |
| **Simulated OTCR (Table 4 $K_p$, sign-restored)** | Authentic Graaf (1988) + $4.89\times 10^{35} e^{-3190/T}$ | $38.28\%$ | $34.70\%$ | $25.72\%$ | $96.79\%$ | $555.0\text{ K}$ |
| **Simulated OTCR (Kirchhoff-Corrected $K_p$)** | Authentic Graaf (1988) + NIST Kirchhoff $K_p$ | $38.09\%$ | $34.51\%$ | $25.55\%$ | $92.76\%$ | $555.0\text{ K}$ |

The benchmark audit exposes two decisive conclusions: (i) the $+3.57\text{ percentage-point}$ gap between gross Eq. (28) yield ($38.95\%$) and true net yield ($35.38\%$) arises purely from feed recycle methanol, while the authentic Graaf CMR model ($38.95\%$ gross, $T_{\text{max}} = 523.9\text{ K}$) closely reproduces Khademi et al.'s published CMR yield ($38.83\%$), and (ii) under authentic Graaf kinetics and exact Table 7/8/9 operating conditions ($10\%\text{ C}_6\text{H}_{12} / 90\%\text{ Ar}$ entering at $423.0\text{ K}$ and $1.013\text{ bar}$), contrasting the two shell $K_p$ modes isolates the Table 4 artifact directly. In the sign-restored Table 4 mode (`khademi_literal`), $K_p \sim 10^{32}\text{ Pa}^3$ removes the thermodynamic equilibrium barrier entirely, driving cyclohexane conversion to $X_{\text{CH}} = 96.79\%$ ($T_{\text{max}} = 555.0\text{ K}$, gross Eq. 28 yield $38.28\%$). Enforcing true NIST-anchored Kirchhoff thermodynamics (`khademi_thermo`) still achieves high cyclohexane conversion under $90\%\text{ Ar}$ dilution at $1.013\text{ bar}$ ($X_{\text{CH}} = 92.76\%$, $T_{\text{max}} = 555.0\text{ K}$), bounded below the equilibrium-free `khademi_literal` case; meanwhile, under authentic Graaf kinetics, the elevated OTCR tube inlet temperature ($527.8\text{ K}$ vs. $503.15\text{ K}$ in CMR) shifts the methanol bed hotter ($T_{\text{max}} = 555.0\text{ K}$ vs. $523.9\text{ K}$), lowering equilibrium methanol driving forces and giving a relative yield change of $-2.21\%$ versus the simulated CMR rather than the published $+3.06\%$. Dynamic Thiele modulus diagnostics at benchmark conditions yield tube-side $\bar{\eta}_{\text{tube}} = 0.978$ ($\eta_{\min} = 0.674$, $\Phi_{\max} = 2.98$) and shell-side $\bar{\eta}_{\text{shell}} = 0.516$ ($\eta_{\min} = 0.288$, $\Phi_{\max} = 9.31$), showing strong intraparticle diffusion resistance in the shell catalyst and localized resistance in the exothermic catalyst bed.

---

## 5. Results & Thermodynamic Ceiling Analysis

### 5.1 Theoretical Methanol Yield Ceiling (OTP) vs. Optimized CMR & TCR
Table 2 presents the 5-node L-BFGS-B Optimal Temperature Profile (OTP) ceiling and best isothermal reactor performance under production VBF kinetics ($L = 7.022\text{ m}$, $P_0 = 76.98\text{ bar}$, $F_0 = 0.640\text{ mol/s}$, $T_{\max} = 535.0\text{ K}$), alongside the equal-throughput optimized CMR and NSGA-II TCR knee point.

| Thermal Trajectory / Reactor Regime | Pellet $\eta_{\text{exo}}$ | Characteristic Temperature(s) | Net $\text{CO}_x$ Yield (%) | Gross Eq. (28) Yield (%) | Gap to OTP Ceiling (pp) |
| :--- | :---: | :--- | :---: | :---: | :---: |
| **Best Isothermal Tube ($T_{\text{iso}}^*$)** | $0.35$ | $T_{\text{iso}}^* = 530.0\text{ K}$ | $30.98\%$ | $34.55\%$ | — |
| **Theoretical 5-Node OTP Ceiling** | $0.35$ | $T(z) = [535.0, 535.0, 529.3, 524.0, 523.5]\text{ K}$ | **$31.51\%$** | **$35.08\%$** | $0.00\text{ pp}$ |
| **Equal-Throughput Optimized CMR** | $0.35$ | $T_0 = 530.0\text{ K}$, $T_{\text{cool}} = 520.0\text{ K}$ | **$30.69\%$** | **$34.26\%$** | $0.82\text{ pp}$ |
| **Equal-Throughput NSGA-II TCR Knee** | $0.35$ | $T_{\text{exo},0} = 510.6\text{ K}$, $T_{\text{endo},0} = 484.1\text{ K}$ | **$29.84\%$** | **$33.41\%$** | $1.67\text{ pp}$ |
| **Best Isothermal Tube (Intrinsic Limit)** | $1.00$ | $T_{\text{iso}}^* = 520.0\text{ K}$ | $37.45\%$ | $41.03\%$ | — |
| **Theoretical 5-Node OTP Ceiling (Intrinsic)** | $1.00$ | $T(z) = [535.0, 525.9, 517.4, 513.7, 512.4]\text{ K}$ | **$38.32\%$** | **$41.90\%$** | $0.00\text{ pp}$ |

This ceiling analysis establishes the central scientific conclusion of the paper (**Figure 1**, `reactor_results.png`): at commercial intrapellet diffusion resistance ($\eta_{\text{exo}} = 0.35$), the optimized boiling-water CMR already captures almost the entire thermodynamic and kinetic yield envelope—trailing the unachievable idealized 5-node OTP trajectory by only **$0.82\text{ percentage points}$** (and remaining within $0.29\text{ percentage points}$ of the best isothermal tube). Consequently, **thermal coupling with cyclohexane dehydrogenation should not be justified on the basis of superior methanol yield** (where the TCR knee point differs from the optimized CMR by $-0.85\text{ percentage points}$ net), but must instead be evaluated candidly as a co-production trade-off between methanol output, benzene/hydrogen generation, lost boiling-water steam credit, and downstream azeotropic separation cost.

![Figure 1: OTP Theoretical Ceiling and PR-EOS Audit](reactor_results.png)

*Figure 1.* (a) Piecewise-linear 5-node L-BFGS-B Optimal Temperature Profile trajectories $T^*(z)$ ($T_{\max} \le 535.0\text{ K}$) at $\eta_{\text{exo}} = 0.35$ and $\eta_{\text{exo}} = 1.00$ compared with realized axial bulk temperatures $T_{\text{exo}}(z)$ for the equal-throughput optimized CMR and NSGA-II TCR knee point. (b) Net $\text{CO}_x$ methanol yield ladder across all benchmark and ceiling states, confirming an OTP headroom of only $0.82\text{ pp}$ above the optimized CMR and a real-gas PR-EOS shift of $+0.13\text{ pp}$.

### 5.2 Equal-Throughput Comparison Across All Five Reactor Regimes
Table 3 summarizes all five production reactor configurations evaluated at strictly locked syngas feed ($F_{\text{exo},0} = 0.640\text{ mol/s}$ per tube, $\eta_{\text{exo}} = 0.35$, $N_{\text{tubes}} = 2962$). Complete 6-panel axial multiphysics profiles across the optimized CMR, baseline TCR modes, and NSGA-II TCR knee point are presented in **Figure 2** (`tcr_multiphysics_profiles.png`).

| Performance Indicator | CMR Baseline | CMR Optimized | TCR Co-Current Baseline | TCR Counter-Current Baseline | TCR NSGA-II Knee Point |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Tube Inlet Temp $T_{\text{exo},0}$ (K)** | $503.15\text{ K}$ | $530.0\text{ K}$ | $503.15\text{ K}$ | $503.15\text{ K}$ | $510.6\text{ K}$ |
| **Coolant / Shell Inlet Temp (K)** | $503.15\text{ K}$ | $520.0\text{ K}$ | $485.00\text{ K}$ | $485.00\text{ K}$ | $484.1\text{ K}$ |
| **Syngas Feed $F_{\text{exo},0}$ (mol/s·tube)** | $0.640$ | $0.640$ | $0.640$ | $0.640$ | $0.640$ |
| **Net MeOH Yield ($\text{CO}_x$, %)** | $20.87\%$ | $30.69\%$ | $28.83\%$ | $28.70\%$ | $29.84\%$ |
| **Gross MeOH Yield (Eq. 28, %)** | $24.44\%$ | $34.26\%$ | $32.41\%$ | $32.27\%$ | $33.41\%$ |
| **$\text{CO}_2$ Conversion (%)** | $15.19\%$ | $21.59\%$ | $22.70\%$ | $21.29\%$ | $21.98\%$ |
| **Total $\text{CO}_x$ Conversion (%)** | $20.87\%$ | $30.69\%$ | $28.83\%$ | $28.70\%$ | $29.84\%$ |
| **Methanol Production (mol/s)** | $55.39$ | $81.45$ | $76.53$ | $76.16$ | $79.19$ |
| **Methanol Output (t/d)** | $153.35$ | $225.49$ | $211.86$ | $210.84$ | $219.23$ |
| **Cyclohexane Conversion (%)** | $0.00\%$ | $0.00\%$ | $12.22\%$ | $16.31\%$ | $9.74\%$ |
| **Co-Produced Benzene (t/d)** | $0.00$ | $0.00$ | $92.81$ | $123.89$ | $123.18$ |
| **Coproduced $\text{H}_2$ in Reformate (t/d)** | $0.00$ | $0.00$ | $7.19$ | $9.59$ | $9.54$ |
| **Shell Outlet $y_{\text{CH}} / y_{\text{B}} / y_{\text{H}_2}$ (mol%)** | — | — | $61.86 / 8.61 / 29.54$ | $54.28 / 10.58 / 35.15$ | $67.12 / 7.24 / 25.64$ |
| **Peak Bulk Temp $T_{\text{max,exo}}$ (K)** | $507.1\text{ K}$ | $530.0\text{ K}$ | $535.9\text{ K}$ | $553.4\text{ K}$ | $530.1\text{ K}$ |
| **Peak Centerline Temp $T_{\text{cl,max}}$ (K)** | $508.0\text{ K}$ | $532.5\text{ K}$ | $536.5\text{ K}$ | $554.4\text{ K}$ | $530.9\text{ K}$ |
| **Mean Dynamic $k_{er}$ (W/(m·K))** | $11.33$ | $11.29$ | $11.34$ | $11.37$ | $11.32$ |
| **Tube Pressure Drop $\Delta P_{\text{tube}}$ (bar)** | $0.46$ | $0.46$ | $0.47$ | $0.48$ | $0.46$ |
| **Shell Pressure Drop $\Delta P_{\text{shell}}$ (bar)** | — | — | $0.66$ | $0.75$ | $1.76$ |
| **Shell Exit Pressure $P_{\text{shell,out}}$ (bar)** | — | — | $1.84$ | $1.75$ | $1.23$ |
| **Bed-Lifting Ratio $\Delta P_{\text{shell}}/P_{\text{bed}}$** | — | — | $0.89$ | $1.02$ | $2.37$ |
| **Wall Heat Transfer $Q_{\text{wall}}$ (MW)** | $4.21\text{ MW}$ | $6.98\text{ MW}$ | $3.93\text{ MW}$ | $4.76\text{ MW}$ | $5.22\text{ MW}$ |
| **CMR Steam Generation Credit (MW)** | $4.21\text{ MW}$ | $6.98\text{ MW}$ | $0.00\text{ MW}$ | $0.00\text{ MW}$ | $0.00\text{ MW}$ |
| **Tube Enthalpy Closure Error (%)** | $0.0036\%$ | $0.0059\%$ | $0.0008\%$ | $0.0036\%$ | $0.0018\%$ |

![Figure 2: Six-Panel Multiphysics Axial Profiles](tcr_multiphysics_profiles.png)

*Figure 2.* Six-panel axial multiphysics profiles at locked syngas throughput ($F_{\text{exo},0} = 0.640\text{ mol/s}$ per tube): (a) tube and shell temperature profiles against the $535.0\text{ K}$ Cu sintering threshold; (b) axial net $\text{CO}_x$ methanol yield; (c) shell-side cyclohexane conversion; (d) local inter-stream wall heat flux $q''(z)$; (e) Ergun pressure drops $\Delta P(z)$ benchmarked against the static shell bed weight ($P_{\text{bed}} = 0.742\text{ bar}$); and (f) local overall heat transfer coefficient $U(z)$ elevated downstream by $\text{H}_2$ enrichment.

### 5.3 Engineering Audit, Centerline Safety, Shell Hydraulics & NSGA-II Pareto Trade-Offs
Simply optimizing the conventional reactor over $(T_{\text{exo},0}, T_{\text{coolant}})$ raises net methanol yield from $20.87\%$ to $30.69\%$ ($+47.0\%$ relative gain; gross Eq. 28 from $24.44\%$ to $34.26\%$, $+40.2\%$), with dynamic radial conductivity $k_{er,\text{mean}} = 11.29\text{ W/(m}\cdot\text{K)}$ yielding a radial centerline rise of $\Delta T_{\text{radial}} = 2.52\text{ K}$ and peak centerline temperature $T_{\text{cl,max}} = 532.5\text{ K}$.

At the NSGA-II TCR knee point ($T_{\text{exo},0} = 510.6\text{ K}$, $T_{\text{endo},0} = 484.1\text{ K}$, $F_{\text{endo},0} = 0.0666\text{ mol/s}$, $P_{\text{endo},0} = 2.99\text{ bar}$), **Figure 3** (`comparison_coupled_vs_conventional.png`) consolidates the First-Law energy, centerline thermal safety, and shell hydraulic stability audits:
- **Radial Centerline Safety & 1D Model Validation (Figure 3b):** Unified dynamic Bauer–Schlünder radial dispersion ($k_{er,\text{mean}} = 11.29\text{ W/(m}\cdot\text{K)}$ in the optimized CMR and $11.32\text{ W/(m}\cdot\text{K)}$ at the TCR knee point) keeps radial centerline temperature gradients small ($\Delta T_{\text{radial}} = 2.52\text{ K}$ and $0.83\text{ K}$, respectively). Consequently, **both** optimized designs remain safely below the $535.0\text{ K}$ copper sintering ceiling—reaching $T_{\text{centerline,max}} = 532.5\text{ K}$ (bulk $530.0\text{ K}$) in the optimized CMR and $T_{\text{centerline,max}} = 530.9\text{ K}$ (bulk $530.1\text{ K}$) at the TCR knee point—directly validating the 1D pseudo-homogeneous approximation. By contrast, only the unoptimized co-current ($T_{\text{centerline,max}} = 536.5\text{ K}$, bulk $535.9\text{ K}$) and counter-current ($T_{\text{centerline,max}} = 554.4\text{ K}$, bulk $553.4\text{ K}$) baselines breach the $535.0\text{ K}$ sintering threshold, illustrating why both bulk and centerline temperatures should be explicitly enforced in optimization.
- **Shell Hydraulics & Bed-Lifting Engineering (Figure 3c):** Pressurizing the shell inlet to $2.99\text{ bar}$ guarantees positive effluent discharge at $P_{\text{shell,out}} = 1.23\text{ bar} \ge 1.15\text{ bar}$ ($\Delta P_{\text{shell}} = 1.76\text{ bar}$). Auditing $\Delta P_{\text{shell}}$ against the static $\text{Pt/Al}_2\text{O}_3$ bed weight ($P_{\text{bed}} = 0.742\text{ bar}$) yields a bed-lifting ratio of **$2.37$** (Required (bed-lifting ratio $\ge 0.85$); co-current baseline $\mathcal{R}_{\text{lift}} = 0.89$: Required (bed-lifting ratio $\ge 0.85$); counter-current baseline $\mathcal{R}_{\text{lift}} = 1.02$: Required (bed-lifting ratio $\ge 0.85$)). Any vertical upward-flow implementation operating near or above $\mathcal{R}_{\text{lift}} = 0.85$ therefore requires either a mechanical top hold-down grid or downward shell-side gas flow.

![Figure 3: Path A Engineering Audit of Energy, Centerline Safety, and Shell Hydraulics](comparison_coupled_vs_conventional.png)

*Figure 3.* System-level Path A engineering audit: (a) First-Law battery-limit thermal heating duties ($\text{MW}_{\text{th}}$) contrasting optimized CMR steam-credit recovery against TCR feed conditioning and extractive distillation reboiler load, with flash cooling ($\text{MW}_{\text{cw}}$) and $\text{H}_2$ PSA compression work ($\text{MW}_e$) reported separately by energy quality; (b) peak bulk vs. dynamic radial centerline temperatures against the $535.0\text{ K}$ Cu sintering ceiling; and (c) shell upward-flow bed-lifting ratios ($\Delta P_{\text{shell}} / P_{\text{bed}}$) relative to the $0.85$ hold-down grid threshold and $1.00$ fluidization boundary.

Across the broader design space under locked syngas throughput ($0.640\text{ mol/s}$), the multi-objective NSGA-II Pareto frontier (**Figure 4**, `nsga2_pareto_front.png`) quantifies the unavoidable trade-off between methanol synthesis yield, benzene/hydrogen co-production, and peak tube temperature—demonstrating that every feasible TCR operating point remains strictly bounded below both the optimized CMR yield ($30.69\%$) and the theoretical 5-node OTP ceiling ($31.51\%$).

![Figure 4: NSGA-II Multi-Objective Pareto Frontier Under Thermodynamic Ceilings](nsga2_pareto_front.png)

*Figure 4.* Multi-objective NSGA-II optimization of co-current TCR operation ($F_{\text{exo},0} = 0.640\text{ mol/s}$, $\eta_{\text{exo}} = 0.35$): (a) 2D Pareto projection showing net $\text{CO}_x$ methanol yield vs. plant benzene production rate colored by $T_{\text{exo},0}$, highlighting the knee point ($29.84\%$ yield, $18.25\text{ mol/s}$ benzene) bounded strictly beneath the optimized CMR ($30.69\%$) and 5-node OTP ceiling ($31.51\%$); (b) 3D objective space mapping benzene production, net methanol yield, and peak tube temperature $T_{\max}$ (K) colored by shell inlet pressure $P_{\text{endo},0}$.

### 5.4 Real-Gas Peng–Robinson EOS vs. Ideal-Gas Audit
To isolate high-pressure non-ideality at $76.98\text{ bar}$ without confounding shell-coupling or operating-point discrepancies, Table 4 evaluates the VBF CMR at the **exact optimized CMR operating point** ($T_0 = 530.00\text{ K}$, $T_{\text{cool}} = 520.00\text{ K}$, $\eta_{\text{exo}} = 0.35$) using ideal-gas partial pressures ($\phi_i = 1$) versus full Peng–Robinson EOS fugacities ($f_i = \phi_i y_i P$), ensuring the ideal-gas baseline matches Table 3's Optimized CMR yield identically.

| Thermodynamic State Formulation | Tube Inlet $T_0$ (K) | Coolant $T_{\text{cool}}$ (K) | Net $\text{CO}_x$ Methanol Yield (%) | Peak Bulk Temp $T_{\text{max}}$ (K) | Shift vs. Ideal Gas (pp) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Ideal-Gas Kinetics ($\phi_i \equiv 1$)** | $530.00\text{ K}$ | $520.00\text{ K}$ | $30.69\%$ | $530.0\text{ K}$ | $0.00\text{ pp}$ |
| **Full Peng–Robinson EOS ($f_i = \phi_i y_i P$)** | $530.00\text{ K}$ | $520.00\text{ K}$ | **$30.82\%$** | $530.0\text{ K}$ | **$+0.13\text{ pp}$** |

At the optimized CMR operating point ($T_0 = 530.00\text{ K}$, $T_{\text{cool}} = 520.00\text{ K}$, $\eta_{\text{exo}} = 0.35$), enabling full Peng–Robinson real-gas fugacities produces a negligible positive shift of **$+0.13\text{ percentage points}$** ($30.69\% \to 30.82\%$)—an order of magnitude smaller than naive equilibrium-only predictions. Although sub-unity methanol and water fugacity coefficients ($\phi_{\text{CH}_3\text{OH}}, \phi_{\text{H}_2\text{O}} < 1$) relax the thermodynamic equilibrium limit of methanol synthesis ($K_\phi < 1$), depressed water fugacity simultaneously accelerates RWGS water formation and shifts the relative adsorption terms ($K_{\text{ad},1} f_{\text{H}_2\text{O}}/f_{\text{H}_2} + K_{\text{ad},3} f_{\text{H}_2\text{O}}$) in the VBF kinetic denominator. At high conversion and temperature ($530/520\text{ K}$), thermodynamic fugacity stabilization and kinetic water inhibition from shifted RWGS almost completely cancel, leaving a negligible sub-$0.2\text{ pp}$ net effect (whereas under cooler, kinetically limited conditions such as $500/518\text{ K}$, the net shift turns slightly negative). This mechanistic finding explains why real-gas corrections cannot be approximated by equilibrium-only conversion boosts.

### 5.5 Parametric Sensitivity: Effectiveness Factor ($\eta_{\text{exo}}$), $\text{H}_2$ Co-Feed & Shell-Side Heat Transfer ($h_{w,\text{shell}}$)
Sensitivity sweeps (**Figure 5**, `sensitivity_analysis.png`) with `use_dynamic_thiele = False` isolate the governing role of catalyst pellet effectiveness factor $\eta_{\text{exo}} \in [0.20, 1.00]$ on co-current TCR performance (Table 5), alongside the effect of $5\text{ mol}\%$ $\text{H}_2$ co-feed on shell conversion (Table 6). Furthermore, because the low-pressure annular shell gas exhibits substantially lower convective conductance than the high-pressure $\text{H}_2$-rich tube syngas, shell-side heat transfer accounts for approximately **$71\text{–}78\%$ of total wall thermal resistance** ($1/U$). To quantify epistemic uncertainty in annular packed-bed wall Nusselt correlations, Table 7 reports a $\pm 30\%$ perturbation sweep on $h_{w,\text{shell}}$ (`ho_factor` $\in \{0.70, 1.00, 1.30\}$) evaluated directly at the NSGA-II TCR knee point ($F_{\text{exo},0} = 0.640\text{ mol/s}$, $\eta_{\text{exo}} = 0.35$).

**Table 5.** Parametric sensitivity of co-current TCR performance to tube catalyst effectiveness factor $\eta_{\text{exo}}$ (`use_dynamic_thiele = False`, $F_{\text{exo},0} = 0.640\text{ mol/s}$).

| Pellet Effectiveness $\eta_{\text{exo}}$ (-) | $\text{CO}_2$ Conversion (%) | $\text{C}_6\text{H}_{12}$ Conversion (%) | Net MeOH Yield (%) | Peak Bulk Temp $T_{\text{max,exo}}$ (K) |
| :---: | :---: | :---: | :---: | :---: |
| $0.20$ | $17.29\%$ | $7.34\%$ | $18.99\%$ | $523.1\text{ K}$ |
| $0.35$ | $22.70\%$ | $12.22\%$ | $28.83\%$ | $535.9\text{ K}$ |
| $0.50$ | $23.44\%$ | $13.57\%$ | $30.46\%$ | $539.6\text{ K}$ |
| $0.70$ | $23.73\%$ | $14.13\%$ | $31.09\%$ | $542.3\text{ K}$ |
| $1.00$ | $23.84\%$ | $14.16\%$ | $31.22\%$ | $541.2\text{ K}$ |

**Table 6.** Effect of $5\text{ mol}\%$ $\text{H}_2$ shell co-feed on co-current TCR conversion and thermal profile.

| Shell Feed Specification | $\text{C}_6\text{H}_{12}$ Conversion (%) | Net MeOH Yield (%) | Peak Bulk Temp $T_{\text{max,exo}}$ (K) |
| :--- | :---: | :---: | :---: |
| **Pure Cyclohexane ($y_{\text{H}_2,0} = 0.00$)** | $12.33\%$ | $28.90\%$ | $533.2\text{ K}$ |
| **Production Co-Feed ($95\%\text{ C}_6\text{H}_{12} / 5\%\text{ H}_2$)** | $12.22\%$ | $28.83\%$ | $535.9\text{ K}$ |

**Table 7.** Sensitivity of the NSGA-II TCR knee point to $\pm 30\%$ perturbations in the shell-side heat transfer coefficient $h_{w,\text{shell}}$ ($F_{\text{exo},0} = 0.640\text{ mol/s}$, $\eta_{\text{exo}} = 0.35$, `use_dynamic_thiele = False`).

| Shell $h_{w,\text{shell}}$ Multiplier | Mean $\bar{U}$ ($\text{W/(m}^2\cdot\text{K)}$) | Wall Heat $Q_{\text{wall}}$ ($\text{MW}_{\text{th}}$) | Net MeOH Yield (%) | $\text{C}_6\text{H}_{12}$ Conv. (%) | Peak Bulk $T_{\text{max,exo}}$ (K) | Peak Centerline $T_{\text{cl,max}}$ (K) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.70\times$ | $147.8$ | $5.18\text{ MW}_{\text{th}}$ | $30.08\%$ | $9.66\%$ | $533.1\text{ K}$ | $534.0\text{ K}$ |
| $1.00\times$ (baseline) | $193.1$ | $5.22\text{ MW}_{\text{th}}$ | $29.84\%$ | $9.74\%$ | $530.1\text{ K}$ | $530.9\text{ K}$ |
| $1.30\times$ | $231.0$ | $5.21\text{ MW}_{\text{th}}$ | $29.52\%$ | $9.70\%$ | $528.4\text{ K}$ | $529.1\text{ K}$ |

Table 7 demonstrates that while $\pm 30\%$ variations in $h_{w,\text{shell}}$ noticeably shift $\bar{U}$, coupled wall heat transfer $Q_{\text{wall}}$, peak catalyst temperature ($T_{\text{max,exo}}$, $T_{\text{cl,max}}$), and endothermic cyclohexane conversion $X_{\text{CH}}$, the single-pass methanol yield remains tightly bounded below the OTP ceiling established in Section 5.1—confirming that our central ceiling and techno-economic conclusions are robust against shell-side heat transfer correlation uncertainty.

![Figure 5: Four-Panel Parametric Sensitivity Analysis](sensitivity_analysis.png)

*Figure 5.* Four-panel parametric sensitivity analysis (`use_dynamic_thiele = False`, $F_{\text{exo},0} = 0.640\text{ mol/s}$): (a) tube inlet temperature $T_{\text{exo},0}$ sweep; (b) shell feed flow rate $F_{\text{endo},0}$ sweep; (c) pellet effectiveness factor $\eta_{\text{exo}} \in [0.20, 1.00]$ sweep; and (d) $\pm 30\%$ perturbation of shell-side wall heat transfer coefficient $h_{w,\text{shell}}$ at the NSGA-II knee point showing net methanol yield vs. peak bulk temperature $T_{\text{max,exo}}$ relative to the optimized CMR yield ($30.69\%$) and $535.0\text{ K}$ Cu sintering ceiling.

---

## 6. Plant Battery-Limit Energy, Separation Accounting & Industrial Operability

A rigorous First-Law techno-economic comparison must evaluate **all** energy streams crossing the plant battery limits while strictly preserving thermodynamic energy-quality boundaries: **external heating duties ($\text{MW}_{\text{th}}$)**, **cooling-water heat rejection ($\text{MW}_{\text{cw}}$)**, and **electrical shaft work ($\text{MW}_e$)** are reported in separate sections of Table 8 (and visualized in **Figure 3a**, `comparison_coupled_vs_conventional.png`) and are **never** summed across distinct energy qualities.

| Battery-Limit Energy / Utility Stream (First-Law Grade) | Optimized CMR | TCR NSGA-II Knee Point | Engineering Basis & Impact |
| :--- | :---: | :---: | :--- |
| **External Heating & Steam-Credit Streams ($\text{MW}_{\text{th}}$)** | | | *Consistent thermal-heating basis only* |
| **Syngas Sensible Preheating ($298.15\text{ K} \to T_{\text{exo},0}$)** | $14.06\text{ MW}_{\text{th}}$ | $12.84\text{ MW}_{\text{th}}$ | High-pressure syngas feed preheating |
| **Cyclohexane Vaporization & Preheating** | $0.00\text{ MW}_{\text{th}}$ | $11.30\text{ MW}_{\text{th}}$ | Liquid preheat + $\Delta H_{\text{vap}} = 30.1\text{ kJ/mol}$ + superheat |
| **Total Upstream Feed Conditioning Duty** | **$14.06\text{ MW}_{\text{th}}$** | **$24.13\text{ MW}_{\text{th}}$** | External feed heating input (baseline TCR: $24.13\text{ MW}_{\text{th}}$) |
| **Downstream Extractive Distillation Reboiler** | $0.00\text{ MW}_{\text{th}}$ | **$31.33\text{ MW}_{\text{th}}$** | Total $\text{C}_6$ feed ($\text{C}_6\text{H}_6 + \text{C}_6\text{H}_{12}$) at $2.0\text{ MJ/kg}_{\text{C}_6}$ (Qin et al., 2013; Sun et al., 2014) |
| **CMR Boiling-Water Steam Generation Credit** | **$-6.98\text{ MW}_{\text{th}}$** | $0.00\text{ MW}_{\text{th}}$ | Exportable MP steam credit (baseline CMR: $4.21\text{ MW}_{\text{th}}$) |
| **Net External Heating Duty (Feed + Reboiler $-$ Steam Credit)** | **$7.07\text{ MW}_{\text{th}}$** | **$55.46\text{ MW}_{\text{th}}$** | Net TCR heating penalty vs. CMR: **$+48.38\text{ MW}_{\text{th}}$** |
| **Internal Wall Transfer & Cooling-Water Duties ($\text{MW}_{\text{cw}}$)** | | | *Not summed into $\text{MW}_{\text{th}}$ heating duty* |
| **Reaction-Zone Wall Heat Transfer / Cooling** | $6.98\text{ MW}_{\text{th}}$ (boiling jacket) | **$0.0\text{ kW}$** ($5.22\text{ MW}_{\text{th}}$ *in situ*) | Core heat transfer across $2962$ tube walls |
| **Downstream Methanol Tube Flash Condenser** | $17.08\text{ MW}_{\text{cw}}$ | $17.34\text{ MW}_{\text{cw}}$ | Cooling-water duty cooling tube effluent to $308.15\text{ K}$ |
| **Downstream Reformate / Shell Flash Condenser** | $0.00\text{ MW}_{\text{cw}}$ | $12.21\text{ MW}_{\text{cw}}$ | Cooling-water duty cooling shell reformate to $308.15\text{ K}$ |
| **Electrical Shaft Work ($\text{MW}_e$)** | | | *High-grade work; not summed into $\text{MW}_{\text{th}}$* |
| **Hydrogen PSA Compression Work (Lower Bound)** | $0.00\text{ MW}_e$ | **$0.53\text{ MW}_e$** | Multi-stage isothermal compression of net produced $\text{H}_2$ ($P_{\text{shell,out}} \to 20\text{ bar}$, $313.15\text{ K}$, $\eta_{\text{iso}} = 0.75$) |

### 6.1 Candid Techno-Economic Framing
1. **The Steam-Credit vs. Azeotrope Penalty:** Notably, the *in situ* coupled wall heat transferred inside the TCR ($5.22\text{ MW}_{\text{th}}$) approximately offsets the foregone CMR boiling-water steam credit ($6.98\text{ MW}_{\text{th}}$), so the net external heating penalty ($+48.38\text{ MW}_{\text{th}}$) arises fundamentally from cyclohexane vaporization/preheating and downstream benzene–cyclohexane extractive distillation. Because single-pass cyclohexane dehydrogenation at $485\text{–}535\text{ K}$ and $2.99\text{ bar}$ is strictly bounded by Le Chatelier equilibrium at $X_{\text{CH}} = 9.74\%$, **$90.26\%$** of the shell cyclohexane passes through unconverted. Separating co-produced benzene ($T_{\text{bp}} = 80.1^\circ\text{C}$) from unconverted cyclohexane ($T_{\text{bp}} = 80.7^\circ\text{C}$) requires breaking a close-boiling azeotrope ($\Delta T_{\text{bp}} = 0.6\text{ K}$) via sulfolane or NMP extractive distillation plus solvent recovery. Evaluating reboiler demand on the **total $\text{C}_6$ liquid mixture mass flow** entering the extractive column at $2.0\text{ MJ/kg}_{\text{C}_6}$ (the midpoint of the $1.5\text{–}2.5\text{ MJ/kg}_{\text{C}_6}$ industrial range reported by Qin et al., 2013 and Sun et al., 2014) yields $31.33\text{ MW}_{\text{th}}$, in addition to $11.30\text{ MW}_{\text{th}}$ of cyclohexane vaporization/preheating and separate flash-condenser cooling duties ($\text{MW}_{\text{cw}}$). Downstream $\text{H}_2$ PSA feed compression of the **net produced $\text{H}_2$** from the actual shell discharge pressure ($P_{\text{shell,out}} = 1.23\text{ bar}$) to $20.0\text{ bar}$ at $313.15\text{ K}$ ($\eta_{\text{iso}} = 0.75$) requires $0.53\text{ MW}_e$ of multi-stage isothermal electrical shaft work—a rigorous **thermodynamic lower bound** for pure-$\text{H}_2$ compression alone, excluding any co-compressed carrier gas or vapor-phase slip.
2. **Co-Product Valuation Requirement:** Consequently, methanol–cyclohexane thermal coupling is economically viable *only* when the market premium for co-produced benzene ($123.18\text{ t/d}$) and reformate-derived hydrogen ($9.54\text{ t/d}$ within an $\text{H}_2$-rich reformate stream containing $25.64\text{ mol}\% \text{ H}_2$) outweighs the lost steam credit, extractive distillation opex/capex, and added shell-and-tube mechanical complexity. Note that this coproduct hydrogen originates from hydrocarbon dehydrogenation and represents fossil/LOHC-carrier hydrogen rather than renewable electrolytic hydrogen unless bio-derived cyclohexane is sourced.

### 6.2 Industrial Operability, Model Validity, and Scope Limitations
Beyond steady-state First-Law energy accounting, commercial deployment of a methanol–cyclohexane TCR faces decisive mechanical, operational, and modeling constraints that must be evaluated transparently:

1. **Catalyst Turnaround & Precious-Metal CAPEX:** Filling the $2962$ triangular-pitch annular shell unit cells ($A_{\text{shell}} = 1.2566 \times 10^{-3}\text{ m}^2$, $L = 7.022\text{ m}$, $\rho_{b,\text{endo}} = 1077.0\text{ kg/m}^3$) requires a dynamic shell $\text{Pt/Al}_2\text{O}_3$ catalyst charge of **$28.14\text{ tonnes}$**. At commercial dehydrogenation loadings of $0.3\text{–}1.0\text{ wt}\%\text{ Pt}$, this corresponds to **$84.4\text{–}281.4\text{ kg}$ of metallic platinum** locked inside a single reactor shell—representing a multi-million-dollar precious-metal working-capital inventory absent in boiling-water CMRs. Moreover, commercial $\text{Cu/ZnO/Al}_2\text{O}_3$ (typical 3–5 year life) and $\text{Pt/Al}_2\text{O}_3$ (periodic oxidative decoking/regeneration) exhibit mismatched deactivation schedules, necessitating complex mechanical tube-bundle unloading, vacuum catalyst extraction, and shell repacking without inducing packing maldistribution.
2. **Process Control, Startup Sequencing & High-$\Delta P$ Safety Interlocks:** Unlike a boiling-water Lurgi jacket—whose saturation temperature is self-regulating via steam-drum pressure—a TCR couples two chemically and economically distinct production loops without an independent reaction-zone heat sink. Startup requires synchronized preheating of both streams and careful light-off sequencing to prevent copper thermal runaway if endothermic shell flow trips or loses vaporization feed. Equally critical, the $\sim 75\text{ bar}$ tube-to-shell differential pressure creates an acute process-safety and catalyst-integrity hazard: even a minor tube-wall pinhole leak injects high-pressure $\text{CO}$-bearing syngas directly into the low-pressure shell, instantaneously poisoning the $\text{Pt/Al}_2\text{O}_3$ bed via strong $\text{CO}$ chemisorption and risking rapid shell over-pressurization unless protected by fast-acting pressure-relief headers and emergency isolation interlocks.
3. **Model Validity and Scope Boundaries:** Four deliberate modeling boundaries bound the interpretation of these results:
   - *(i) Constant lumped effectiveness factor vs. 2D dusty-gas pellet transport:* Production runs apply a constant lumped $\eta_{\text{exo}} = 0.35$ rather than solving coupled non-isothermal Stefan–Maxwell/dusty-gas pellet equations at every axial node. While our $\eta_{\text{exo}} \in [0.20, 1.00]$ sensitivity sweep (Table 5) and dual-$\eta$ OTP ceilings ($\eta = 0.35, 1.00$, Table 2) bracket the full kinetic envelope, spatially varying intrapellet concentration gradients in a 2D heterogeneous model could slightly shift local hotspot shapes.
   - *(ii) Itoh (1987) shell kinetic extrapolation:* The Itoh (1987) dehydrogenation rate parameters were originally fitted near $423\text{–}523\text{ K}$ and $101.3\text{ kPa}$; applying them at $2.0\text{–}3.0\text{ bar}$ and up to $\sim 535\text{ K}$ extrapolates beyond the original experimental pressure-temperature envelope, although thermodynamic reversibility is strictly preserved via NIST-anchored Kirchhoff $K_p(T)$.
   - *(iii) Annular wall-channeling voidage effect on Ergun $\Delta P_{\text{shell}}$:* In the narrow triangular-pitch annular gap (equivalent width $\sim 3.7\, d_p$), geometric wall-packing disruption increases near-wall voidage to $\varepsilon \approx 0.43\text{–}0.48$ relative to bulk $\varepsilon = 0.40$. Consequently, the uniform-voidage Ergun correlation yields a conservative upper bound on $\Delta P_{\text{shell}}$ and the upward-flow bed-lifting ratio $\mathcal{R}_{\text{lift}}$.
   - *(iv) Single-pass fixed-inlet scope vs. full flowsheet recycle, HEN pinch & plant-data validation:* This study benchmarks single-pass reactors at strictly fixed syngas inlet conditions ($F_{\text{exo},0} = 0.640\text{ mol/s}$) rather than a closed methanol synthesis recycle loop with full heat-exchanger-network (HEN) pinch integration (which could recover part of the effluent sensible heat for feed preheating). Likewise, kinetic parameters follow published Vanden Bussche & Froment (1996) and Graaf et al. (1988) models rather than parameters refitted to proprietary commercial plant data.

---

## 7. Conclusions

1. **Benchmark Forensics Resolve Published Discrepancies:** Re-examining Khademi et al. (2009) uncovers critical typographical errors in printed Table 1 methanol kinetic parameters ($E_{a,1}$ off by $50\text{ kJ/mol}$, RWGS pre-exponential off by $10^5$) and Table 4 cyclohexane equilibrium temperature sensitivity (printed $B = +3190\text{ K}$ vs. NIST-anchored van 't Hoff slope $-24703.9\text{ K}$), alongside a $+3.57\text{ percentage-point}$ gross-yield offset in Eq. (28). Transparent dual reporting of gross and net $\text{CO}_x$ yields is essential for reproducible benchmarking.
2. **Optimized Conventional Reactors Already Approach the Theoretical OTP Ceiling:** Under commercial intrapellet diffusion resistance ($\eta_{\text{exo}} = 0.35$) and equal throughput ($0.640\text{ mol/s}$), the 5-node L-BFGS-B Optimal Temperature Profile establishes a strict single-pass net yield ceiling of $31.51\%$. A properly optimized boiling-water CMR already achieves $30.69\%$ net yield ($225.49\text{ t/d}$)—within $0.82\text{ percentage points}$ of the theoretical optimum—leaving negligible headroom for yield-driven claims of TCR superiority.
3. **First-Law Battery-Limit Accounting Overturns "Zero-Utility" Claims:** Separating heating duties ($\text{MW}_{\text{th}}$), cooling-water rejection ($\text{MW}_{\text{cw}}$), and electrical shaft work ($\text{MW}_e$) reveals that the TCR's *in situ* coupled wall heat ($5.22\text{ MW}_{\text{th}}$) approximately offsets the optimized CMR's exportable boiling-water steam credit ($6.98\text{ MW}_{\text{th}}$). Charging the NSGA-II TCR knee point for feed conditioning ($24.13\text{ MW}_{\text{th}}$) and benzene–cyclohexane extractive distillation ($31.33\text{ MW}_{\text{th}}$) exposes a net external heating penalty of $+48.38\text{ MW}_{\text{th}}$—plus separate flash-condenser cooling ($\text{MW}_{\text{cw}}$) and $0.53\text{ MW}_e$ of PSA electrical work. TCR deployment must therefore be justified strictly by co-product arbitrage or dedicated LOHC dehydrogenation integration.
4. **Radial Centerline Safety & Shell Bed-Lifting Hydraulics:** Dynamic Bauer–Schlünder radial conductivity ($k_{er,\text{mean}} = 11.29\text{ W/(m}\cdot\text{K)}$ in the optimized CMR; $11.32\text{ W/(m}\cdot\text{K)}$ at the TCR knee point) keeps radial centerline temperature gradients modest ($\Delta T_{\text{radial}} = 2.52\text{ K}$ and $0.83\text{ K}$), validating the 1D pseudo-homogeneous model and maintaining both optimized designs safely below the $535.0\text{ K}$ copper sintering threshold ($T_{\text{cl,max}} = 532.5\text{ K}$ in the optimized CMR and $530.9\text{ K}$ at the TCR knee point), whereas only unoptimized co-current ($536.5\text{ K}$) and counter-current ($554.4\text{ K}$) baselines exceed $535.0\text{ K}$. Simultaneously, explicit hydraulic auditing against static bed weight ($P_{\text{bed}} = 0.742\text{ bar}$) yields $\mathcal{R}_{\text{lift}} = 2.37$ at the knee point, establishing clear design criteria for hold-down grids or downward shell flow.
5. **Real-Gas Peng–Robinson Kinetics Exhibit Near-Cancellation at Optimized Conditions:** Full PR-EOS fugacity evaluation at the optimized CMR operating point ($T_0 = 530.00\text{ K}$, $T_{\text{cool}} = 520.00\text{ K}$, $76.98\text{ bar}$) produces a negligible positive shift of $+0.13\text{ percentage points}$ ($30.69\% \to 30.82\%$)—an order of magnitude smaller than naive equilibrium-only predictions—because thermodynamic fugacity stabilization ($K_\phi < 1$) is almost completely cancelled by kinetic water inhibition from shifted RWGS (turning slightly negative only under cooler, kinetically controlled regimes).

---

## 8. References

1. Vanden Bussche, K. M., & Froment, G. F. (1996). A steady-state kinetic model for synthesis of methanol and the water gas shift reaction on a commercial $\text{Cu/ZnO/Al}_2\text{O}_3$ catalyst. *Journal of Catalysis*, 161(1), 1–10.
2. Khademi, M. H., Setoodeh, P., Rahimpour, M. R., & Jahanmiri, A. (2009). Optimization of methanol synthesis and cyclohexane dehydrogenation in a thermally coupled reactor using differential evolution (DE) method. *International Journal of Hydrogen Energy*, 34(16), 6930–6944.
3. Graaf, G. H., Stamhuis, E. J., & Beenackers, A. A. C. M. (1988). Kinetics of low-pressure methanol synthesis. *Chemical Engineering Science*, 43(12), 3185–3195.
4. Itoh, N. (1987). A membrane reactor for dehydrogenation of cyclohexane. *AIChE Journal*, 33(9), 1576–1578.
5. Froment, G. F., Bischoff, K. B., & De Wilde, J. (2011). *Chemical Reactor Analysis and Design* (3rd ed.). John Wiley & Sons.
6. Peng, D.-Y., & Robinson, D. B. (1976). A new two-constant equation of state. *Industrial & Engineering Chemistry Fundamentals*, 15(1), 59–64.
7. Bauer, R., & Schlünder, E. U. (1978). Effective radial thermal conductivity of packings in gas flow. Part I & II. *International Chemical Engineering*, 18(2), 181–204.
8. Dixon, A. G. (1997). Wall and particle-fluid heat transfer in packed beds. *Chemical Engineering and Processing*, 36(4), 283–290.
9. Li, C.-H., & Finlayson, B. A. (1977). Heat transfer in packed beds—a reevaluation. *Chemical Engineering Science*, 32(9), 1055–1066.
10. Ergun, S. (1952). Fluid flow through packed columns. *Chemical Engineering Progress*, 48, 89–94.
11. Eisfeld, B., & Schnitzlein, K. (2001). The influence of wall effects on the pressure drop in packed beds—the Ergun equation revisited. *Chemical Engineering Science*, 56(14), 4323–4329.
12. Deb, K., Pratap, A., Agarwal, S., & Meyarivan, T. (2002). A fast and elitist multiobjective genetic algorithm: NSGA-II. *IEEE Transactions on Evolutionary Computation*, 6(2), 182–197.
13. NIST Chemistry WebBook, NIST Standard Reference Database Number 69. National Institute of Standards and Technology, Gaithersburg, MD.
14. American Society of Mechanical Engineers (ASME). (2021). *Boiler and Pressure Vessel Code, Section VIII, Division 1: Rules for Construction of Pressure Vessels*.
15. Qin, J., Ye, Q., Xiong, X., & Li, N. (2013). Control of benzene–cyclohexane separation system via extractive distillation using sulfolane as entrainer. *Industrial & Engineering Chemistry Research*, 52(31), 10754–10764.
16. Sun, L., Wang, Q., Li, L., Zhai, J., & Liu, Y. (2014). Design and control of extractive dividing wall column for separating benzene/cyclohexane mixtures. *Industrial & Engineering Chemistry Research*, 53(19), 8120–8131.
