# A Critical Re-Assessment and Thermodynamic Ceiling Analysis of Thermally Coupled Methanol–Cyclohexane Reactors

**Arash Farahani**$^{a,*}$

$^a$ [Department of Chemical Engineering, University, City, Country]  
$^*$Corresponding author: [email@domain.com] | ORCID: [0000-0000-0000-0000]

**Keywords:** Thermally Coupled Reactor (TCR), Methanol Synthesis, Cyclohexane Dehydrogenation, Optimal Temperature Profile (OTP), Peng–Robinson EOS, Battery-Limit Energy Accounting, Bed-Lifting Hydraulics

---

## Highlights

- Khademi et al. Table 1/4 typos and +3.57 pp gross-yield offset are reconciled.
- Optimized conventional reactor ({{ conventional_optimized.yield_net_COx }}%) nears OTP ceiling ({{ otp.eta035.otp_net }}% net).
- Pinched TCR needs {{ ble.tcr_pinched_net_heating_MW }} MW heat, {{ ble.psa_3stage_adiabatic_full_cofeed_MW }} MW PSA work, and {{ knee_pt_min_kg }}-{{ knee_pt_max_kg }} kg Pt.
- Upward shell flow exceeds 0.85 lifting limit ({{ tcr_nsga2_optimum.bed_lifting_ratio }} bulk, {{ wc.bed_lifting_ratio_045_fixed_rho_b }}-{{ wc.bed_lifting_ratio_045_fixed_rho_p }} wall).

---

## Abstract

Thermally coupled shell-and-tube reactors (TCRs) pairing exothermic methanol synthesis with endothermic cyclohexane dehydrogenation are evaluated against conventional boiling-water methanol reactors (CMRs) using a variable-property 1D pseudo-homogeneous fixed-bed model with dynamic Bauer–Schlünder radial conductivity and locked equal-throughput syngas feed ($0.640\text{ mol/s}$ per tube across $2962$ tubes, $\eta_{\text{exo}} = 0.35$). Forensic reconciliation of the Khademi et al. [2] benchmark resolves two Table 1 kinetic misprints and a Table 4 equilibrium exponent error ($+3190\text{ K}$ vs. NIST-anchored $-24{,}704\text{ K}$), reproducing their CMR yield (${{ benchmark.simulation_cmr.yield_eq28 }}\%$ gross) while exposing a $+3.57\text{ percentage-point}$ ($\text{pp}$) recycle-methanol offset in their Eq. (28) gross-yield metric. A 5-node Optimal Temperature Profile (OTP) bounded at $535.0\text{ K}$ establishes a strict single-pass net $\text{CO}_x$ yield ceiling of ${{ otp.eta035.otp_net }}\%$, whereas an equal-throughput optimized CMR already achieves ${{ conventional_optimized.yield_net_COx }}\%$ (${{ cmr_opt_vs_otp_eta035_gap_pp }}\text{ pp}$ headroom) and the NSGA-II TCR knee achieves ${{ tcr_nsga2_optimum.yield_net_COx }}\%$. Dual Peng–Robinson EOS audits confirm identical relative parity across equilibrium/compressibility-only and full-fugacity formulations. Accounting for feed–effluent pinch integration ($\Delta T_{\min} = 15\text{ K}$), the optimized CMR is a net heat exporter (${{ ble.cmr_pinched_net_heating_MW }}\text{ MW}_{\text{th}}$), whereas the TCR knee incurs ${{ ble.tcr_pinched_net_heating_MW }}\text{ MW}_{\text{th}}$ external heating, ${{ ble.psa_3stage_adiabatic_full_cofeed_MW }}\text{ MW}_e$ adiabatic PSA compression, and ${{ knee_pt_min_kg }}\text{--}{{ knee_pt_max_kg }}\text{ kg}$ Pt inventory. Furthermore, upward shell flow exhibits bed-lifting ratios of ${{ tcr_nsga2_optimum.bed_lifting_ratio }}$ (bulk) and ${{ wc.bed_lifting_ratio_045_fixed_rho_b }}\text{--}{{ wc.bed_lifting_ratio_045_fixed_rho_p }}$ (wall-channeled), exceeding the $0.85$ hold-down threshold.

---

## Nomenclature

### Latin Symbols
| Symbol | Description | SI / Reported Unit |
| :--- | :--- | :--- |
| $A_{\text{shell}}$ | Annular shell cross-sectional flow area per tube | $\text{m}^2$ |
| $A_{\text{tube}}$ | Inner tube cross-sectional flow area | $\text{m}^2$ |
| $A_w$ | Eisfeld–Schnitzlein viscous wall correction factor | — |
| $a_H$ | Heat transfer perimeter per unit reactor length ($\pi D_{\text{in}}$) | $\text{m}$ |
| $Bi$ | Biot number for radial wall heat transfer ($h_w D / (2 k_{er})$) | — |
| $B_w$ | Eisfeld–Schnitzlein inertial wall correction factor | — |
| $\mathcal{C}$ | Shell-to-tube stream thermal capacity flow ratio ($\dot{C}_{\text{shell}} / \dot{C}_{\text{tube}}$) | — |
| $C_{p,i}$ | Molar heat capacity of species $i$ | $\text{J}/(\text{mol}\cdot\text{K})$ |
| $\dot{C}$ | Stream thermal capacity flow rate ($F C_p$) | $\text{W}/\text{K}$ |
| $D_{h,\text{shell}}$ | Shell-side hydraulic diameter | $\text{m}$ |
| $D_{\text{in}}, D_{\text{out}}$ | Inner and outer catalyst tube diameters | $\text{m}$ |
| $D_{\text{shell,eff}}$ | Equivalent shell unit-cell diameter | $\text{m}$ |
| $d_p$ | Catalyst pellet diameter | $\text{m}$ |
| $F_i$ | Molar flow rate of species $i$ per tube | $\text{mol}/\text{s}$ |
| $f_i$ | Component fugacity of species $i$ | $\text{bar}$ |
| $g$ | Standard gravitational acceleration ($9.80665$) | $\text{m}/\text{s}^2$ |
| $h_{\text{cool}}$ | Boiling-water jacket film heat transfer coefficient | $\text{W}/(\text{m}^2\cdot\text{K})$ |
| $h_{i,\text{eff}}, h_{o,\text{eff}}$ | Effective tube-side and shell-side heat transfer coefficients | $\text{W}/(\text{m}^2\cdot\text{K})$ |
| $h_w$ | Wall film heat transfer coefficient | $\text{W}/(\text{m}^2\cdot\text{K})$ |
| $k_{er}, k_{er}^0$ | Effective and stagnant packed-bed radial thermal conductivities | $\text{W}/(\text{m}\cdot\text{K})$ |
| $k_g, k_{\text{mix}}$ | Gas-phase mixture thermal conductivity | $\text{W}/(\text{m}\cdot\text{K})$ |
| $k_{ij}$ | Peng–Robinson binary interaction parameter | — |
| $K_{\text{ad},m}$ | Adsorption equilibrium constant for surface species $m$ | $\text{bar}^{-n}$ |
| $K_{\text{eq}}, K_p$ | Thermodynamic equilibrium constants | $\text{bar}^{\Delta\nu}$ or $\text{Pa}^3$ |
| $K_w$ | Tube-wall thermal conductivity | $\text{W}/(\text{m}\cdot\text{K})$ |
| $K_\phi$ | Equilibrium fugacity coefficient quotient | — |
| $L$ | Catalytic reactor length | $\text{m}$ |
| $M_{w,i}$ | Molecular weight of species $i$ | $\text{kg}/\text{mol}$ |
| $N_{\text{tubes}}$ | Number of parallel tubes in commercial converter bundle | — |
| $Nu_w$ | Wall Nusselt number ($h_w d_p / k_g$) | — |
| $\dot{n}$ | Plant-scale molar production rate | $\text{mol}/\text{s}$ |
| $P$ | Static pressure | $\text{Pa}$ or $\text{bar}$ |
| $P_{\text{bed}}$ | Static catalyst bed weight pressure ($\rho_{b,\text{endo}} g L$) | $\text{bar}$ |
| $Pe_{hr}$ | Radial heat Peclet number for packed-bed dispersion | — |
| $Pr$ | Gas Prandtl number ($C_p \mu / k_g$) | — |
| $p_i$ | Partial pressure of species $i$ ($y_i P$) | $\text{bar}$ or $\text{Pa}$ |
| $p_t$ | Triangular tube bundle pitch | $\text{m}$ |
| $Q_{\text{wall}}$ | Integrated inter-stream wall heat duty | $\text{MW}_{\text{th}}$ |
| $q''$ | Local radial wall heat flux ($U (T_{\text{tube}} - T_{\text{shell}})$) | $\text{W}/\text{m}^2$ |
| $q_v$ | Local volumetric radial heat flux ($|Q_{\text{wall}}(z)| / A_{\text{tube}}$) | $\text{W}/\text{m}^3$ |
| $R$ | Universal gas constant ($8.31446$) | $\text{J}/(\text{mol}\cdot\text{K})$ |
| $R_{\text{in}}$ | Inner tube radius ($D_{\text{in}}/2$) | $\text{m}$ |
| $Re_p$ | Particle Reynolds number ($\rho_g u_s d_p / \mu$) | — |
| $\mathcal{R}_{\text{lift}}$ | Dimensionless upward-flow bed-lifting ratio ($\Delta P_{\text{shell}} / P_{\text{bed}}$) | — |
| $r_j$ | Reaction rate per unit catalyst mass for reaction $j$ | $\text{mol}/(\text{kg}_{\text{cat}}\cdot\text{s})$ |
| $S_{\text{allow}}$ | ASME allowable stress at design temperature | $\text{MPa}$ |
| $S_{298}^\circ$ | Standard molar entropy at $298.15\text{ K}$ | $\text{J}/(\text{mol}\cdot\text{K})$ |
| $T$ | Absolute temperature | $\text{K}$ |
| $T_{\text{cl}}$ | Radial centerline catalyst temperature | $\text{K}$ |
| $U$ | Overall heat transfer coefficient based on inner tube area | $\text{W}/(\text{m}^2\cdot\text{K})$ |
| $u_s$ | Superficial gas velocity | $\text{m}/\text{s}$ |
| $y_i$ | Gas-phase mole fraction of species $i$ | — |
| $Z$ | Peng–Robinson mixture compressibility factor | — |
| $z$ | Axial coordinate along reactor length | $\text{m}$ |

### Greek Symbols
| Symbol | Description | SI / Reported Unit |
| :--- | :--- | :--- |
| $\alpha$ | Picard fixed-point under-relaxation factor | — |
| $\Delta H_r^\circ$ | Standard enthalpy of reaction | $\text{J}/\text{mol}$ or $\text{kJ}/\text{mol}$ |
| $\Delta H_{\text{vap}}$ | Enthalpy of vaporization | $\text{kJ}/\text{mol}$ |
| $\Delta P$ | Packed-bed pressure drop | $\text{bar}$ |
| $\Delta S_{r,298}^\circ$ | Standard entropy of reaction at $298.15\text{ K}$ | $\text{J}/(\text{mol}\cdot\text{K})$ |
| $\Delta T_{\min}$ | Minimum pinch temperature approach | $\text{K}$ |
| $\Delta T_{\text{radial}}$ | Centerline-to-bulk radial temperature rise ($T_{\text{cl}} - T_{\text{mean}}$) | $\text{K}$ |
| $\varepsilon$ | Packed-bed void fraction | — |
| $\eta_{\text{exo}}, \eta_{\text{endo}}$ | Exothermic and endothermic pellet effectiveness factors | — |
| $\eta_{\text{isen}}, \eta_{\text{iso}}$ | Adiabatic isentropic and isothermal compressor efficiencies | — |
| $\gamma$ | Ideal-gas heat capacity ratio ($C_p / C_v$) | — |
| $\mu_i$ | Dynamic viscosity of species $i$ | $\text{Pa}\cdot\text{s}$ |
| $\nu_{i,j}$ | Stoichiometric coefficient of species $i$ in reaction $j$ | — |
| $\rho_b, \rho_p$ | Catalyst bed bulk density and pellet density | $\text{kg}/\text{m}^3$ |
| $\rho_g$ | Gas mixture mass density | $\text{kg}/\text{m}^3$ |
| $\sigma_\theta$ | Inner tube-wall circumferential Lamé hoop stress | $\text{MPa}$ |
| $\Phi$ | Generalized Thiele modulus | — |
| $\Phi_{ij}$ | Mason–Saxena binary thermal-conductivity interaction parameter | — |
| $\phi_i$ | Peng–Robinson fugacity coefficient of species $i$ | — |

### Subscripts, Superscripts, and Abbreviations
- **Subscripts/Superscripts:** $0$ (inlet), $\text{B}$ (benzene), $\text{bed}$ (catalyst bed), $\text{CH}$ (cyclohexane), $\text{cl}$ (centerline), $\text{cool}$ (coolant), $\text{cw}$ (cooling water), $e$ (electrical work), $\text{eff}$ (effective), $\text{endo}$ (endothermic shell), $\text{eq}$ (equilibrium), $\text{exo}$ (exothermic tube), $g$ (gas phase), $\text{in}$ (inner/inlet), $\text{iso}$ (isothermal), $\max$ (maximum), $\text{MeOH}$ (methanol), $\min$ (minimum), $\text{net}$ (net carbon-oxide basis), $\text{out}$ (outer/outlet), $p$ (pellet), $r$ (reaction), $\text{RWGS}$ (reverse water-gas shift), $s$ (superficial), $\text{shell}$ (annular shell), $\text{th}$ (thermal heating grade), $\text{tube}$ (inner tube), $w$ (wall).
- **Abbreviations:** ASME (American Society of Mechanical Engineers), BVP (Boundary-Value Problem), CMR (Conventional Methanol Reactor), DGM (Dusty Gas Model), EOS (Equation of State), FEHE (Feed–Effluent Heat Exchanger), HEN (Heat Exchanger Network), LHHW (Langmuir–Hinshelwood–Hougen–Watson), LOHC (Liquid Organic Hydrogen Carrier), MP (Medium Pressure), NIST (National Institute of Standards and Technology), NMP ($N$-Methyl-2-pyrrolidone), NSGA-II (Nondominated Sorting Genetic Algorithm II), ODE (Ordinary Differential Equation), OTCR (Optimized Thermally Coupled Reactor), OTP (Optimal Temperature Profile), PR (Peng–Robinson), PSA (Pressure Swing Adsorption), RWGS (Reverse Water-Gas Shift), TCR (Thermally Coupled Reactor), VBF (Vanden Bussche and Froment), VLE (Vapor–Liquid Equilibrium).

---

## 1. Introduction & Critical Motivation

### 1.1 Industrial Methanol Synthesis and the Thermal Coupling Hypothesis
Commercial methanol synthesis converts pressurized synthesis gas ($\text{H}_2/\text{CO}/\text{CO}_2$, $50\text{--}100\text{ bar}$, $480\text{--}540\text{ K}$) over $\text{Cu/ZnO/Al}_2\text{O}_3$ catalysts via exothermic hydrogenation reactions coupled with the endothermic reverse water-gas shift (RWGS) reaction [1,3]. Because copper crystallites sinter rapidly above $535\text{--}550\text{ K}$ while equilibrium conversion deteriorates monotonically with rising temperature, industrial Lurgi-type reactors pack catalyst inside narrow tubes ($D_{\text{in}} = 0.038\text{ m}$) surrounded by boiling water [2,5]. Crucially, that boiling-water jacket is not merely a waste-heat sink: it recovers the enthalpy of reaction as exportable medium-pressure steam ($20\text{--}40\text{ bar}$), offsetting upstream compression and distillation energy demands.

Thermally coupled reactors (TCRs) replace the boiling-water jacket with a second catalytic bed in the shell carrying an endothermic reaction—most prominently cyclohexane dehydrogenation ($\text{C}_6\text{H}_{12} \rightleftharpoons \text{C}_6\text{H}_6 + 3\text{H}_2$, $\Delta H_{298}^\circ = +206.07\text{ kJ/mol}$ [13]) over $\text{Pt/Al}_2\text{O}_3$, proposed for liquid organic hydrogen carrier (LOHC) release and chemical co-production [2,4]. Prior optimization studies frequently claim significant methanol yield improvements alongside "zero cooling utility" operation [2]. However, a rigorous engineering appraisal reveals five critical blind spots in earlier literature:

1. **Unverified Literature Kinetics & Equilibrium Typos:** Published TCR benchmark papers [2] contain severe typographical errors in printed kinetic activation energies, pre-exponential factors, and endothermic equilibrium correlations, as well as a gross yield metric that folds inlet recycle methanol into reported conversion yields.
2. **Absence of a Thermodynamic Ceiling Benchmark:** Comparing a tuned TCR against an *unoptimized* baseline CMR conflates thermal coupling benefits with simple inlet-temperature optimization. Without computing the theoretical Optimal Temperature Profile (OTP) ceiling under identical kinetic and thermal sintering bounds, the true thermodynamic headroom available to any thermal-management scheme remains obscured.
3. **Incomplete Battery-Limit Energy Accounting:** Treating boiling-water heat removal in a CMR as a pure utility penalty ignores its valuable steam-generation credit, while treating TCR reaction-zone heat integration as "free" ignores cyclohexane vaporization/preheating, low single-pass equilibrium conversion, and the energy-intensive extractive distillation required to break the benzene–cyclohexane azeotrope ($\Delta T_{\text{bp}} = 0.6\text{ K}$) [15,16].
4. **Inconsistent Radial Conductivity & Ignored Shell Bed-Lifting Hydraulics:** Fixed-bed thermal analyses that apply artificially low static radial conductivities ($k_{er}$) misstate centerline sintering margins [7,8], while shell-side packed beds subjected to high Ergun pressure drops [10,11] in upward-flow configurations face fluidization and bed-lifting risks unless audited against catalyst bed weight ($\Delta P_{\text{shell}} / P_{\text{bed}}$).
5. **Mischaracterized High-Pressure Real-Gas Effects:** At $77\text{ bar}$, polar $\text{CH}_3\text{OH}$ and $\text{H}_2\text{O}$ exhibit sub-unity fugacity coefficients under the Peng–Robinson equation of state [6]. Evaluating real-gas thermodynamics solely via equilibrium ratios omits the competing kinetic substitution into Langmuir–Hinshelwood adsorption denominators, which must be audited across both CMR and TCR regimes.

### 1.2 Scope and Contributions of This Study
This work resolves each of these five gaps within a unified multiphysics simulation framework with verified mass/enthalpy conservation and thermodynamic derivatives:
- **(a) Khademi et al. [2] Forensic Audit:** Exact reproduction using the published shell geometry ($D_{\text{shell}} = 0.060\text{ m}$, $A_{\text{shell}} = 1.44199 \times 10^{-3}\text{ m}^2$, $\varepsilon_{\text{shell}} = 0.39$), reconciliation of printed kinetic and equilibrium typographical errors, exact 3-to-2 Graaf et al. [3] stoichiometric projection, and transparent dual reporting of gross versus net $\text{CO}_x$ methanol yields.
- **(b) Optimal Temperature Profile (OTP) Ceiling Analysis:** 5-node L-BFGS-B optimal temperature trajectory and best isothermal reactor ceilings at $\eta_{\text{exo}} = 0.35$ and $\eta_{\text{exo}} = 1.0$, proving that an equal-throughput optimized CMR already operates near the theoretical kinetic-thermodynamic ceiling.
- **(c) Fair Battery-Limit Energy & Steam-Credit Accounting:** Full comparison of CMR steam-generation thermal credit against TCR feed conditioning, extractive distillation reboiler duty [15,16], feed–effluent heat-exchanger (FEHE) pinch recovery, flash vapor–liquid equilibrium (VLE) slip, cooling duties, and hydrogen pressure swing adsorption (PSA) compression work.
- **(d) Unified Dynamic Radial Conduction & Shell Hydraulic Stability:** Implementation of dynamic Bauer–Schlünder $k_{er}(z)$ [7] and Dixon Biot-dependent radial resistance [8] for centerline hotspot verification alongside upward-flow bed-lifting ratios ($\Delta P_{\text{shell}} / P_{\text{bed}}$) and wall-channeling sensitivity checks.
- **(e) Dual Real-Gas Peng–Robinson EOS Audit:** Quantitative comparison of ideal-gas kinetics, equilibrium/compressibility ($K_\phi + Z$), and full-fugacity ($f_i = \phi_i p_i$) formulations [6] across both the optimized CMR and the NSGA-II TCR knee point.

---

## 2. Mathematical Modeling & Physical Formulations

### 2.1 Reactor Geometry, Catalyst Beds, and Feed Specifications
The industrial benchmark basis follows a commercial multi-tubular shell-and-tube Lurgi methanol converter scale ($N_{\text{tubes}} = 2962$ tubes, industrial bundle-scaling basis), with single-tube dimensions from Khademi et al. [2], Table 7 ($L = 7.022\text{ m}$, $D_{\text{in}} = 0.038\text{ m}$, $D_{\text{out}} = 0.042\text{ m}$, ASME SA-213 T22 [$2.25\text{Cr--}1\text{Mo}$ alloy steel] [14] tube wall with benchmark $K_w = 48.0\text{ W/(m}\cdot\text{K)}$ [2]). For the production unit-cell model, tubes are arranged on a triangular pitch ($p_t = 0.05523\text{ m}$, $p_t / D_{\text{out}} = 1.315$), yielding an equivalent shell unit-cell diameter $D_{\text{shell,eff}} = 0.058\text{ m}$ and shell flow area $A_{\text{shell}} = \frac{\pi}{4}(D_{\text{shell,eff}}^2 - D_{\text{out}}^2) = 1.2566 \times 10^{-3}\text{ m}^2$. For exact literature benchmarking against Khademi et al. [2], Tables 7–8, the benchmark configuration overrides shell geometry to their published $D_{\text{shell}} = 0.060\text{ m}$ ($A_{\text{shell}} = 1.44199 \times 10^{-3}\text{ m}^2$) and $\varepsilon_{\text{shell}} = 0.39$. **Table 1** summarizes all geometric, catalyst-bed, and feed parameters.

**Table 1.** Reactor geometry, catalyst bed properties, and inlet feed specifications for production and benchmark simulations.

| Parameter | Exothermic Tube ($\text{Cu/ZnO/Al}_2\text{O}_3$) | Endothermic Shell ($\text{Pt/Al}_2\text{O}_3$) | Source / Notes |
| :--- | :--- | :--- | :--- |
| **Reactor Length $L$** | $7.022\text{ m}$ | $7.022\text{ m}$ | Khademi et al. [2], Table 7 |
| **Flow Diameters** | $D_{\text{in}} = 0.038\text{ m}$, $D_{\text{out}} = 0.042\text{ m}$ | $D_{\text{shell,eff}} = 0.058\text{ m}$ ($0.060\text{ m}$ bench.) | Triangular unit-cell / [2], Table 8 |
| **Catalyst Pellet Diameter $d_p$** | $5.47 \times 10^{-3}\text{ m}$ | $3.55 \times 10^{-3}\text{ m}$ | Khademi et al. [2], Tables 7–8 |
| **Catalyst Bulk Density $\rho_b$** | $1140.0\text{ kg/m}^3$ | $1077.0\text{ kg/m}^3$ | Khademi et al. [2]; Itoh [4] |
| **Bed Void Fraction $\varepsilon$** | $0.39$ | $0.40$ ($0.39$ bench.) | [2], Tables 7–8; Prod. unit cell |
| **Baseline Effectiveness $\eta$** | $0.35$ (commercial lumped); $1.0$ (Graaf bench.) | $1.0$ | Commercial pellet baseline [5]; swept $\eta_{\text{exo}}$ |
| **Inlet Pressure $P_0$** | $76.98\text{ bar}$ | $2.50\text{ bar}$ prod. ($1.013\text{ bar}$ bench.) | Pressurized shell avoids vacuum |
| **Inlet Flow Rate $F_0$ (per tube)** | $0.640\text{ mol/s}$ (strictly locked) | $0.040\text{ mol/s}$ prod. ($0.111\text{ mol/s}$ bench.) | Equal-throughput basis |
| **Feed Composition (mol frac.)** | $\text{H}_2: 0.6590$, $\text{CO}_2: 0.0940$, $\text{CO}: 0.0460$, $\text{CH}_3\text{OH}: 0.0050$, $\text{H}_2\text{O}: 0.0004$, $\text{CH}_4: 0.1026$, $\text{N}_2: 0.0930$ | Prod.: $95\%\text{ C}_6\text{H}_{12} / 5\%\text{ H}_2$; Bench.: $10\%\text{ C}_6\text{H}_{12} / 90\%\text{ Ar}$ | [2], Table 7; $5\%\text{ H}_2$ co-feed suppresses coking [4] |

#### Mechanical Tube-Wall Integrity (ASME Section VIII / Section II Part D)
Using the thick-wall Lamé equation at the inner tube wall ($\Delta P_{\max} = P_{\text{tube},\max} - P_{\text{shell},\min}$, $D_{\text{in}} = 0.038\text{ m}$, $D_{\text{out}} = 0.042\text{ m}$, Lamé factor $(D_{\text{out}}^2 + D_{\text{in}}^2)/(D_{\text{out}}^2 - D_{\text{in}}^2) = 10.025$):
$$\sigma_\theta = \Delta P_{\max} \left(\frac{D_{\text{out}}^2 + D_{\text{in}}^2}{D_{\text{out}}^2 - D_{\text{in}}^2}\right) \tag{1}$$
At the NSGA-II TCR knee point, Eq. (1) gives $\sigma_\theta = {{ tcr_nsga2_optimum.hoop_stress_MPa }}\text{ MPa}$. Against the ASME BPVC Section II Part D Table 1A allowable stress [14] for ASME SA-213 T22 ($2.25\text{Cr--}1\text{Mo}$) at $533\text{ K}$ ($500^\circ\text{F}$, $S_{\text{allow}} = {{ tcr_nsga2_optimum.S_allow_MPa }}\text{ MPa}$ [$17.9\text{ ksi}$]), this corresponds to an allowable-stress design margin $S_{\text{allow}} / \sigma_\theta = {{ tcr_nsga2_optimum.asme_safety_factor }} \ge 1.0$ (distinct from material yield safety factor $S_y / \sigma_\theta$, as $S_{\text{allow}}$ already embeds ASME design factors).

### 2.2 Unified Dynamic Radial Conductivity, Wall Heat Transfer, and Shell Hydraulics

#### Dynamic Bauer–Schlünder Effective Radial Conductivity ($k_{er}$)
In packed-bed methanol tubes with low tube-to-pellet aspect ratio ($D_{\text{in}}/d_p = 6.95$), radial heat dispersion is strongly dominated by convective mixing at high superficial mass flux ($Re_p \sim 1000\text{--}1400$). Rather than assuming an artificially static low radial conductivity, the model evaluates the effective radial thermal conductivity dynamically along the bed using the unified Bauer–Schlünder correlation [7]:
$$k_{er}(z) = k_{er}^0 + \frac{Re_p(z)\, Pr(z)}{Pe_{hr}}\, k_g(z), \qquad Pe_{hr} = 8.0 \left[2 - \left(1 - \frac{2 d_p}{D}\right)^2\right] \tag{2}$$
Evaluating $Pe_{hr}$ dynamically from exact bed geometry via Eq. (2) gives $Pe_{hr} = 11.9432$ for the tube ($d_p = 5.47\text{ mm}$, $D_{\text{in}} = 38.0\text{ mm}$) and $Pe_{hr} = 10.7051$ for the shell ($d_p = 3.55\text{ mm}$, $D_{h,\text{shell}} = 38.08\text{ mm}$), where $k_{er}^0$ is the stagnant packed-bed conductivity and $k_g(z)$ is the local gas thermal conductivity. Using this unified dynamic $k_{er}(z)$, the local centerline catalyst temperature is reconstructed from the local radial wall heat flux $q_v(z) = |Q_{\text{wall}}(z)| / A_{\text{tube}}$ via the parabolic radial conduction profile:
$$T_{\text{centerline}}(z) = T_{\text{mean}}(z) + \frac{q_v(z)\, R_{\text{in}}^2}{8\, k_{er}(z)} \tag{3}$$
Across the equal-throughput production regimes, dynamic convective dispersion produces $k_{er,\text{mean}} = {{ tcr_nsga2_optimum.k_er_mean }}\text{ W/(m}\cdot\text{K)}$ at the TCR knee point and ${{ conventional_optimized.k_er_mean }}\text{ W/(m}\cdot\text{K)}$ in the optimized CMR. Because convective radial mixing is high, radial centerline gradients from Eq. (3) remain small ($\Delta T_{\text{radial}} = {{ cmr_opt_delta_T_radial_K }}\text{ K}$ in the optimized CMR, $T_{\text{centerline,max}} = {{ conventional_optimized.T_centerline_max }}\text{ K}$; $\Delta T_{\text{radial}} = {{ tcr_knee_delta_T_radial_K }}\text{ K}$ at the TCR knee point, $T_{\text{centerline,max}} = {{ tcr_nsga2_optimum.T_centerline_max }}\text{ K}$)—serving as an *a posteriori* radial-gradient check keeping both optimized designs safely within the $535.0\text{ K}$ limit, whereas the unoptimized counter-current baseline (${{ countercurrent_baseline.T_centerline_max }}\text{ K}$) breaches the sintering threshold (and the co-current baseline approaches it at ${{ cocurrent_baseline.T_centerline_max }}\text{ K}$). Explicitly bounding $T_{\text{centerline,max}} \le 535.0\text{ K}$ ensures catalyst thermal protection across all operating modes.

#### Shell-Side Wassiljewa–Mason–Saxena Conductivity and Overall Heat Transfer Coefficient $U(z)$
On the endothermic shell side, local gas mixture thermal conductivity $k_{g,\text{endo}}(T, \mathbf{y})$ is evaluated via the Wassiljewa [17] equation with Mason–Saxena [18] interaction parameters:
$$k_{\text{mix}} = \sum_i \frac{y_i k_i}{\sum_j y_j \Phi_{ij}}, \qquad \Phi_{ij} = \frac{\left[1 + (\mu_i / \mu_j)^{1/2} (M_{w,j} / M_{w,i})^{1/4}\right]^2}{\left[8(1 + M_{w,i} / M_{w,j})\right]^{1/2}} \tag{4}$$
whereas the high-pressure $\text{H}_2$-rich tube syngas uses constant effective mixture transport properties ($k_{g,\text{exo}} = 0.12\text{ W/(m}\cdot\text{K)}$, $\mu_{\text{exo}} = 1.8 \times 10^{-5}\text{ Pa}\cdot\text{s}$), and shell viscosity uses $\mu_{\text{endo}} = 1.2 \times 10^{-5}\text{ Pa}\cdot\text{s}$. On the shell side, Eq. (4) captures how hydrogen generation progressively enriches low-conductivity cyclohexane vapor ($k_g \approx 0.0245\text{ W/(m}\cdot\text{K)}$) with high-conductivity $\text{H}_2$ ($k_g \approx 0.2580\text{ W/(m}\cdot\text{K)}$), elevating the local heat transfer coefficient downstream. Wall film coefficients follow authentic Li and Finlayson [9] on the tube side ($Nu_{w,i} = 0.17 Re_p^{0.79}$) and annular $Nu_{w,o} = 0.20 Re_p^{0.75} Pr^{1/3}$ on the shell side, combined with Dixon [8] Biot-dependent 1D lumped radial bed conduction resistance ($Bi = h_w (D/2) / k_{er}$):
$$\frac{1}{h_{i,\text{eff}}} = \frac{d_{p,\text{exo}}}{Nu_{w,i}\, k_{g,\text{exo}}} + \frac{D_{\text{in}}}{6\,\frac{Bi_i + 4}{Bi_i + 3}\, k_{er,\text{exo}}}, \qquad \frac{1}{h_{o,\text{eff}}} = \frac{d_{p,\text{endo}}}{Nu_{w,o}\, k_{g,\text{endo}}} + \frac{D_{h,\text{shell}}}{6\,\frac{Bi_o + 4}{Bi_o + 3}\, k_{er,\text{endo}}} \tag{5}$$
Substituting Eq. (5) gives the local overall heat transfer coefficient referenced to the tube inner area ($a_H = \pi D_{\text{in}}$):
$$\frac{1}{U(z)} = \frac{1}{h_{i,\text{eff}}(z)} + \frac{D_{\text{in}}}{2 K_w} \ln\!\left(\frac{D_{\text{out}}}{D_{\text{in}}}\right) + \frac{D_{\text{in}}}{D_{\text{out}}\, h_{o,\text{eff}}(z)} \tag{6}$$
For the conventional boiling-water reactor (CMR), the shell resistance in Eq. (6) is replaced by the boiling-water film coefficient $h_{\text{cool}} = 6000\text{ W/(m}^2\cdot\text{K)}$.

#### Shell-Side Upward-Flow Bed-Lifting Hydraulic Audit
Packed-bed pressure drop is governed by the Ergun [10] equation with authentic Eisfeld and Schnitzlein [11] wall-effect corrections ($K_1 = 154$, $A_w = 1 + 2/[3(D_h/d_p)(1-\varepsilon)]$, $B_w = [1.15(d_p/D_h)^2 + 0.87]^2$):
$$\frac{dP}{dz} = -\left[\frac{154 A_w^2\, \mu\, (1-\varepsilon)^2}{\varepsilon^3 d_p^2} u_s + \frac{(A_w / B_w)\, (1-\varepsilon)}{\varepsilon^3 d_p} \rho_g u_s^2\right] \tag{7}$$
In counter-current or vertical upflow shell arrangements, excessive frictional pressure drop from Eq. (7) across the annular $\text{Pt/Al}_2\text{O}_3$ bed can exceed the gravitational weight per unit area of the catalyst column, causing bed lifting, channeling, and attrition. The static bed weight pressure is:
$$P_{\text{bed}} = \rho_{b,\text{endo}}\, g\, L = 1077.0 \times 9.80665 \times 7.022 \times 10^{-5} = {{ tcr_nsga2_optimum.bed_weight_bar }}\text{ bar} \tag{8}$$
We define the dimensionless **bed-lifting ratio** as:
$$\mathcal{R}_{\text{lift}} \equiv \frac{\Delta P_{\text{shell}}}{P_{\text{bed}}} \tag{9}$$
Whenever $\mathcal{R}_{\text{lift}} \ge 0.85$ (applying a standard $15\%$ fluidization safety margin), upward shell flow is hydraulically unstable without mechanical restraint and is flagged as requiring a top **catalyst hold-down grid** (or downflow shell orientation).

### 2.3 Thermodynamically Consistent Reaction Kinetics & Real-Gas Fugacities

#### Production Exothermic Kinetics: Vanden Bussche & Froment [1]
Production simulations employ the two-independent-reaction Vanden Bussche and Froment (VBF) [1] mechanism over commercial $\text{Cu/ZnO/Al}_2\text{O}_3$:
$$\text{(R1) }\ \text{CO}_2 + 3\text{H}_2 \rightleftharpoons \text{CH}_3\text{OH} + \text{H}_2\text{O}, \qquad \Delta H_{298}^\circ = -48.98\text{ kJ/mol} \tag{10}$$
$$\text{(R2) }\ \text{CO}_2 + \text{H}_2 \rightleftharpoons \text{CO} + \text{H}_2\text{O}, \qquad \Delta H_{298}^\circ = +41.16\text{ kJ/mol} \tag{11}$$
Primary production and optimization simulations evaluate VBF kinetics on ideal-gas partial pressures ($f_i = p_i = y_i P$, matching the original VBF parameterization [1]), while Section 5.4 audits both Peng–Robinson [6] ($k_{ij} = {{ eos.kij }}$) equilibrium/hydrodynamic ($K_\phi + Z$ only) and full-fugacity ($f_i = \phi_i p_i$) formulations:
$$r_{\text{MeOH}} = \eta_{\text{exo}} \frac{k_5'\, f_{\text{CO}_2}\, f_{\text{H}_2} \left[1 - \frac{1}{K_{\text{eq},1}} \frac{f_{\text{CH}_3\text{OH}} f_{\text{H}_2\text{O}}}{f_{\text{CO}_2} f_{\text{H}_2}^3}\right]}{\left(1 + K_{\text{ad},1} \frac{f_{\text{H}_2\text{O}}}{f_{\text{H}_2}} + K_{\text{ad},2} \sqrt{f_{\text{H}_2}} + K_{\text{ad},3} f_{\text{H}_2\text{O}}\right)^3} \tag{12}$$
$$r_{\text{RWGS}} = \eta_{\text{exo}} \frac{k_1'\, f_{\text{CO}_2} \left[1 - \frac{1}{K_{\text{eq},2}} \frac{f_{\text{CO}} f_{\text{H}_2\text{O}}}{f_{\text{CO}_2} f_{\text{H}_2}}\right]}{1 + K_{\text{ad},1} \frac{f_{\text{H}_2\text{O}}}{f_{\text{H}_2}} + K_{\text{ad},2} \sqrt{f_{\text{H}_2}} + K_{\text{ad},3} f_{\text{H}_2\text{O}}} \tag{13}$$
Baseline production optimizations apply a constant commercial pellet effectiveness factor of $\eta_{\text{exo}} = 0.35$ (reflecting intrapellet diffusion resistance in commercial $5.47\text{ mm}$ pellets [5], rather than an intrinsic constant from VBF [1]) identically across all CMR and TCR configurations; the full impact of intrapellet diffusion is bounded separately via the $\eta_{\text{exo}} \in [0.20, 1.00]$ sensitivity sweep (Section 5.5) and dual-$\eta$ OTP ceilings ($\eta_{\text{exo}} = 0.35$ and $1.00$, Section 5.1).

#### Benchmark Exothermic Kinetics: Authentic Graaf et al. [3] & Exact 3-to-2 Stoichiometric Projection
To audit Khademi et al. [2], the benchmark module implements authentic 3-reaction Graaf et al. [3] kinetics over CO hydrogenation ($r_1$), RWGS ($r_2$), and $\text{CO}_2$ hydrogenation ($r_3$). Because CO hydrogenation ($\text{CO} + 2\text{H}_2 \rightleftharpoons \text{CH}_3\text{OH}$) is the exact linear difference $\text{R1} - \text{R2}$ from Eqs. (10)–(11), the 3-reaction rates map onto the 2-reaction independent VBF stoichiometric basis without loss of exactness via:
$$r_{\text{meoh}} = r_1 + r_3, \qquad r_{\text{rwgs}} = r_2 - r_1 \tag{14}$$
Equation (14) preserves every individual species production rate ($R_{\text{H}_2}, R_{\text{CO}_2}, R_{\text{CO}}, R_{\text{CH}_3\text{OH}}, R_{\text{H}_2\text{O}}$), C/H/O elemental conservation ($<10^{-14}$), and Hess's Law enthalpy release: $\Delta H_1 r_1 + \Delta H_2 r_2 + \Delta H_3 r_3 \equiv \Delta H_{\text{meoh}} r_{\text{meoh}} + \Delta H_{\text{rwgs}} r_{\text{rwgs}}$.

#### Endothermic Kinetics & NIST-Anchored Kirchhoff Thermodynamics
Cyclohexane dehydrogenation over $\text{Pt/Al}_2\text{O}_3$ ($\text{C}_6\text{H}_{12} \rightleftharpoons \text{C}_6\text{H}_6 + 3\text{H}_2$, $\Delta H_{298}^\circ = +206.07\text{ kJ/mol}$) follows the reversible Langmuir–Hinshelwood rate law of Itoh [4] and Khademi et al. [2] with microscopic reversibility guaranteed by evaluating $K_p(T)$ from exact Kirchhoff integration of Shomate/polynomial heat capacities anchored to NIST Chemistry WebBook [13] standard entropies ($\Delta S_{r,298}^\circ = S_{298,\text{C}_6\text{H}_6}^\circ + 3 S_{298,\text{H}_2}^\circ - S_{298,\text{C}_6\text{H}_{12}}^\circ = 362.96\text{ J/(mol}\cdot\text{K)}$):
$$\frac{d \ln K_p(T)}{dT} = \frac{\Delta H_r^\circ(T)}{R T^2}, \qquad r_{\text{CH}} = \eta_{\text{endo}} \frac{k(T) \left(p_{\text{CH}} - \frac{p_{\text{B}}\, p_{\text{H}_2}^3}{K_p(T)}\right)}{p_{\text{H}_2}^3 / K_p(T) + K_B(T)\, p_{\text{CH}}} \tag{15}$$
expressed with $5\text{ mol}\%$ $\text{H}_2$ co-feed in production to suppress catalyst coking and eliminate the $p_{\text{H}_2} \to 0$ rate singularity. Exact thermodynamic consistency ($R T^2 d\ln K_p / dT \equiv \Delta H_r^\circ(T)$ to $<10^{-8}$) is verified across $350\text{--}650\text{ K}$ for all three reactions.

### 2.4 Governing Conservation Equations & Yield Definitions
The steady-state 1D pseudo-homogeneous mass and energy balances along the axial coordinate $z$ (paired with Eq. (7) for momentum) are:
$$\frac{dF_{i,\text{tube}}}{dz} = A_{\text{tube}} \rho_{b,\text{exo}} \sum_{j} \nu_{i,j} r_{j,\text{exo}}, \qquad \frac{dF_{k,\text{shell}}}{dz} = \pm A_{\text{shell}} \rho_{b,\text{endo}} \sum_{m} \nu_{k,m} r_{m,\text{endo}} \tag{16}$$
$$\frac{dT_{\text{tube}}}{dz} = \frac{A_{\text{tube}} \rho_{b,\text{exo}} \sum (-\Delta H_{r,j}) r_j - Q_{\text{wall}}(z)}{\sum F_{i,\text{tube}} C_{p,i}(T)}, \qquad \frac{dT_{\text{shell}}}{dz} = \pm \frac{A_{\text{shell}} \rho_{b,\text{endo}} \sum (-\Delta H_{r,m}) r_m + Q_{\text{wall}}(z)}{\sum F_{k,\text{shell}} C_{p,k}(T)} \tag{17}$$
where $Q_{\text{wall}}(z) = U(z) a_H (T_{\text{tube}}(z) - T_{\text{shell}}(z))$ and the $+$ / $-$ sign denotes co-current / counter-current shell flow.

To eliminate ambiguity when comparing against Khademi et al. [2], **both** methanol yield metrics are reported throughout this manuscript:
1. **Gross Methanol Yield (Eq. (28) of Khademi et al. [2])** (includes the $0.50\text{ mol}\%$ recycle methanol already entering in the feed, adding a constant $+0.0050 / (0.0940 + 0.0460) = +3.57\text{ pp}$ offset):
   $$\text{Yield}_{\text{MeOH,Eq.28}} = \frac{F_{\text{CH}_3\text{OH},\text{out}}}{F_{\text{CO}_2,\text{in}} + F_{\text{CO},\text{in}}} \times 100\% \tag{18}$$
2. **Net Carbon-Oxide Methanol Yield** (newly synthesized methanol per mole of entering $\text{CO}_x$):
   $$\text{Yield}_{\text{MeOH,net}} = \frac{F_{\text{CH}_3\text{OH},\text{out}} - F_{\text{CH}_3\text{OH},\text{in}}}{F_{\text{CO}_2,\text{in}} + F_{\text{CO},\text{in}}} \times 100\% \tag{19}$$

---

## 3. Numerical Solution Strategy & Counter-Current Stability Analysis

**Figure 1** illustrates the physical reactor geometries, stream configurations, heat-transfer coupling, and solver architecture contrasting the tube–shell TCR against the boiling-water CMR baseline.

![Figure 1: Coupled Reactor Schematic and Boiling-Water Baseline](figures/reactor_schematic.png)

*Figure 1.* Architectural comparison and numerical modeling boundaries: (a) Thermally coupled shell-and-tube reactor (TCR) pairing pressurized exothermic methanol synthesis with co-current or counter-current endothermic cyclohexane dehydrogenation across the ASME SA-213 T22 wall; (b) conventional boiling-water-cooled methanol reactor (CMR) recovering reaction enthalpy as exportable medium-pressure steam under identical syngas throughput ($F_{\text{exo},0} = 0.640\text{ mol/s}$) and $T_{\text{cl,max}} \le 535.0\text{ K}$ bounds.

### 3.1 Picard Fixed-Point Convergence & Counter-Current Regenerative Feedback ($\mathcal{C} = 0.340$)
Co-current and CMR initial-value problems (Eqs. (7), (16), and (17)) are integrated via Radau IIA ($r_{\text{tol}} = 10^{-7}$, $a_{\text{tol}} = 10^{-9}$, $300$ axial nodes). Counter-current two-point boundary-value problems are solved via under-relaxed Picard iteration ($\alpha = 0.70$) enforcing triple convergence ($\max |\Delta T| < 10^{-3}\text{ K}$, $\max |\Delta F_i / F_i| < 10^{-6}$, $\max |\Delta P| < 1.0\text{ Pa}$), followed by a final unrelaxed pass and independent `solve_bvp` collocation verification. At the baseline operating point, under-relaxed Picard converges reliably in **${{ countercurrent_baseline.picard_iterations }}$ iterations**.

Evaluating the baseline stream thermal capacity flow rates (from NIST heat-capacity polynomials [13] at inlet conditions) clarifies counter-current thermal feedback:
$$\dot{C}_{\text{tube}} = F_{\text{exo},0} C_{p,\text{tube}} = (0.640)(33.01) = 21.13\text{ W/K}, \qquad \dot{C}_{\text{shell}} = F_{\text{endo},0} C_{p,\text{shell}} = (0.040)(179.51) = 7.18\text{ W/K} \tag{20}$$
$$\mathcal{C} \equiv \frac{\dot{C}_{\text{shell}}}{\dot{C}_{\text{tube}}} = \frac{7.18}{21.13} = \mathbf{0.340} \ll 1.0 \tag{21}$$
Because $\mathcal{C} = 0.340 < 1.0$ in Eqs. (20)–(21), the counter-flowing shell stream heats up above the tube feed temperature ($503.15\text{ K}$) as it approaches $z = 0$, preheating the incoming syngas via counter-current regenerative thermal feedback analogous to Van Heerden autothermal heat feedback [19]. This shifts reaction ignition upstream and elevates the counter-current peak bulk temperature to ${{ countercurrent_baseline.T_max_exo }}\text{ K}$ (centerline ${{ countercurrent_baseline.T_centerline_max }}\text{ K}$) compared with ${{ cocurrent_baseline.T_max_exo }}\text{ K}$ in co-current operation. Multi-start tests initialized from cold, linear, and hot shell temperature guesses at the baseline operating point converge to a **unique steady state**; establishing whether true Van Heerden [19] multiplicity or ignition/extinction bifurcation branches arise at other operating conditions would require formal arc-length continuation and is not claimed from baseline convergence alone.

### 3.2 Equal-Throughput Multi-Objective Optimization (NSGA-II) & OTP Formulation
To guarantee a fair, throughput-consistent comparison, all CMR and TCR optimizations lock $F_{\text{exo},0} = 0.640\text{ mol/s}$ per tube and a constant pellet effectiveness factor $\eta_{\text{exo}} = 0.35$. For CMR optimization, both decision variables $(T_{\text{exo},0}, T_{\text{coolant}}) \in [490.0, 535.0]\text{ K}$ share the identical $535.0\text{ K}$ centerline sintering ceiling constraint ($T_{\text{centerline,max}} \le 535.0\text{ K}$) enforced in TCR. Multi-objective optimization of the co-current TCR employs the elitist Nondominated Sorting Genetic Algorithm II (NSGA-II) [12], minimizing $[- \text{Yield}_{\text{MeOH,net}},\, -\dot{n}_{\text{Benzene}},\, T_{\text{max,exo}}]$ over $T_{\text{exo},0} \in [490, 530]\text{ K}$, $T_{\text{endo},0} \in [460, 510]\text{ K}$, $F_{\text{endo},0} \in [0.025, 0.080]\text{ mol/s}$, and $P_{\text{endo},0} \in [2.0, 3.0]\text{ bar}$, subject to the copper sintering constraint $T_{\text{centerline,max}} \le 535.0\text{ K}$ and positive shell discharge constraint $P_{\text{shell,out}} \ge 1.10\text{ bar}$ ($1.15\text{ bar}$ at knee selection). Because NSGA-II targets the co-current configuration, global Pareto optimality is strictly scoped to single-pass co-current TCR operation.

Independently, the **Optimal Temperature Profile (OTP)** problem determines the theoretical upper bound on single-pass methanol yield achievable by *any* axial thermal profile $T_{\text{exo}}(z) \in [480.0, 535.0]\text{ K}$ under identical tube geometry, pressure ($76.98\text{ bar}$), feed ($0.640\text{ mol/s}$), and VBF kinetics [1]. Five axial temperature nodes linearly interpolated across $z \in [0, L]$ are optimized via L-BFGS-B alongside a 9-point uniform grid search ($495.0\text{--}535.0\text{ K}$) for the best isothermal reactor temperature $T_{\text{iso}}^*$.

---

## 4. Khademi et al. [2] Benchmark Forensics & Typo Proof

### 4.1 Forensic Audit of Printed Table 1 and Table 4 Typographical Errors
Direct inspection of Khademi et al. [2] reveals three critical discrepancies between their printed tables and thermodynamically/kinetically authentic equations:

1. **Kinetic Typos & Reaction Indexing (Khademi et al. [2], Table 1):** Khademi et al. [2] define Eq. (1) as CO hydrogenation ($k_1$), Eq. (2) as $\text{CO}_2$ hydrogenation ($k_2$), and Eq. (3) as RWGS ($k_3$), citing Graaf et al. [3]. Cross-checking their Table 1 against Graaf et al. [3] exposes two severe misprints:
   - **CO Hydrogenation ($k_1$ in [2], Table 1):** Printed as $A = 4.89 \times 10^7$, $B = -63{,}000\text{ J/mol}$, whereas authentic Graaf et al. [3] is $B = -113{,}000\text{ J/mol}$. At $503.15\text{ K}$, this $50\text{ kJ/mol}$ activation-energy typo inflates $k_1$ by $\exp(50000 / (8.31446 \times 503.15)) \approx 1.55 \times 10^5$.
   - **RWGS ($k_3$ in [2], Table 1; $r_2$ in Graaf et al. [3]):** Printed as $A = 9.64 \times 10^6$, $B = -152{,}900\text{ J/mol}$, whereas authentic Graaf et al. [3] is $A = 9.64 \times 10^{11}$—five orders of magnitude larger.
   - **$\text{CO}_2$ Hydrogenation ($k_2$ in [2], Table 1; $r_3$ in Graaf et al. [3]):** Printed accurately as $A = 1.09 \times 10^5$, $B = -87{,}500\text{ J/mol}$.
2. **Equilibrium Constant Typo Proof (Khademi et al. [2], Table 4):** Khademi et al. [2], Table 4 literally prints the cyclohexane dehydrogenation equilibrium constant in the form $K_p = A \exp(B/T)$ with $A = 4.89 \times 10^{35}\text{ Pa}^3$ and **positive** $B = +3190\text{ K}$ (missing the endothermic minus sign, which would imply an *exothermic* dehydrogenation reaction). Even when the endothermic minus sign is restored as $K_p = 4.89 \times 10^{35} \exp(-3190/T)$ (the sign-restored Table 4 sub-mode evaluated in Section 4.2), the apparent van 't Hoff slope is $-\Delta H_r / R = {{ benchmark.table4_typo.apparent_dH_over_R }}\text{ K}$ ($\Delta H_{\text{app}} \approx +26.5\text{ kJ/mol}$), yielding $K_p \sim 10^{32}\text{ Pa}^3$ and completely eliminating the thermodynamic equilibrium ceiling. In reality, NIST-anchored Kirchhoff thermodynamics [13] for $\text{C}_6\text{H}_{12} \rightleftharpoons \text{C}_6\text{H}_6 + 3\text{H}_2$ ($\Delta H_{298}^\circ = +206.07\text{ kJ/mol}$, $\Delta S_{r,298}^\circ = 362.96\text{ J/(mol}\cdot\text{K)}$) mandates a true slope of $-\Delta H_r / R = {{ benchmark.table4_typo.true_dH_over_R }}\text{ K}$—a factor of **${{ benchmark.table4_typo.ratio }}\times$** steeper thermal sensitivity than printed in Khademi et al. [2], Table 4.

### 4.2 Exact Benchmark Reproduction (Gross Eq. 28 vs. Net $\text{CO}_x$ Yield)
Using exact shell geometry from Khademi et al. [2], Tables 7–8 ($D_{\text{shell}} = 0.060\text{ m}$, $A_{\text{shell}} = 1.44199 \times 10^{-3}\text{ m}^2$, $\varepsilon_{\text{shell}} = 0.39$), authentic Graaf et al. [3] kinetics ($\eta_{\text{exo}} = 1.0$) with the exact 3-to-2 stoichiometric projection of Eq. (14), industrial Lurgi CMR conditions ($T_0 = 503.15\text{ K}$, $T_{\text{cool}} = 515.0\text{ K}$), and DE-optimized OTCR conditions from Khademi et al. [2], Table 9 ($T_{\text{exo},0} = 527.8\text{ K}$, $T_{\text{endo},0} = 423.0\text{ K}$, $F_{\text{endo},0} = 0.111\text{ mol/s}$, $10\%\text{ C}_6\text{H}_{12}/90\%\text{ Ar}$ at $1.013\text{ bar}$), **Table 2** contrasts published literature values against thermodynamically consistent simulations.

**Table 2.** Benchmark comparison against Khademi et al. [2] (1D heterogeneous Dusty Gas Model [DGM] published values vs. authentic Graaf [3] 1D pseudo-homogeneous simulations with sign-restored Table 4 vs. Kirchhoff-consistent NIST equilibrium).

| Benchmark Case | Model Basis & Shell $K_p$ | Gross Yield Eq. (18) (%) | Net $\text{CO}_x$ Yield (%) | $\text{CO}_2$ Conv. (%) | $\text{C}_6\text{H}_{12}$ Conv. (%) | Peak $T_{\text{max}}$ (K) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **Khademi et al. [2] Published CMR** | 1D heterogeneous DGM, Graaf [3], Lurgi | ${{ benchmark.khademi_published.cmr_yield }}\%$ | — | — | — | — |
| **Khademi et al. [2] Published OTCR** | 1D heterogeneous DGM, [2] Table 4 & Table 9 | ${{ benchmark.khademi_published.tcr_yield }}\%$ | — | — | ${{ benchmark.khademi_published.X_CH }}\%$ | ${{ benchmark.khademi_published.T_max }}\text{ K}$ |
| **Simulated CMR (Benchmark Geometry)** | Authentic Graaf [3], $\eta_{\text{exo}} = 1.0$ | ${{ benchmark.simulation_cmr.yield_eq28 }}\%$ | ${{ benchmark.simulation_cmr.yield_net }}\%$ | ${{ benchmark.simulation_cmr.X_CO2 }}\%$ | — | ${{ benchmark.simulation_cmr.T_max }}\text{ K}$ |
| **Simulated OTCR (Sign-Restored Table 4)** | Authentic Graaf [3] + $4.89\times 10^{35} e^{-3190/T}$ | ${{ benchmark.simulation_tcr_literal.yield_eq28 }}\%$ | ${{ benchmark.simulation_tcr_literal.yield_net }}\%$ | ${{ benchmark.simulation_tcr_literal.X_CO2 }}\%$ | ${{ benchmark.simulation_tcr_literal.X_CH }}\%$ | ${{ benchmark.simulation_tcr_literal.T_max }}\text{ K}$ |
| **Simulated OTCR (Kirchhoff-Consistent NIST)** | Authentic Graaf [3] + NIST Kirchhoff $K_p$ | ${{ benchmark.simulation_tcr_thermo.yield_eq28 }}\%$ | ${{ benchmark.simulation_tcr_thermo.yield_net }}\%$ | ${{ benchmark.simulation_tcr_thermo.X_CO2 }}\%$ | ${{ benchmark.simulation_tcr_thermo.X_CH }}\%$ | ${{ benchmark.simulation_tcr_thermo.T_max }}\text{ K}$ |

The benchmark audit in **Table 2** exposes two decisive conclusions: (i) the $+3.57\text{ pp}$ gap between gross Eq. (28) yield (${{ benchmark.simulation_cmr.yield_eq28 }}\%$) and true net yield (${{ benchmark.simulation_cmr.yield_net }}\%$) arises purely from feed recycle methanol, while the authentic Graaf CMR model (${{ benchmark.simulation_cmr.yield_eq28 }}\%$ gross, $T_{\text{max}} = {{ benchmark.simulation_cmr.T_max }}\text{ K}$) closely reproduces Khademi et al.'s published CMR yield (${{ benchmark.khademi_published.cmr_yield }}\%$), and (ii) under authentic Graaf [3] kinetics and exact operating conditions from Khademi et al. [2], Tables 7–9 ($10\%\text{ C}_6\text{H}_{12} / 90\%\text{ Ar}$ entering at $423.0\text{ K}$ and $1.013\text{ bar}$), contrasting the two shell $K_p$ modes isolates the Table 4 artifact directly. Matching Khademi et al.'s constant atmospheric shell specification ($P_{\text{shell}} = 101.325\text{ kPa}$, preventing unmitigated Ergun vacuum collapse at $1.013\text{ bar}$ and $0.111\text{ mol/s}$ with zero negative-pressure clamping), in the sign-restored Table 4 mode, $K_p \sim 10^{32}\text{ Pa}^3$ removes the thermodynamic equilibrium barrier entirely, driving cyclohexane conversion to $X_{\text{CH}} = {{ benchmark.simulation_tcr_literal.X_CH }}\%$ ($T_{\text{max}} = {{ benchmark.simulation_tcr_literal.T_max }}\text{ K}$, gross yield ${{ benchmark.simulation_tcr_literal.yield_eq28 }}\%$). Enforcing Kirchhoff-consistent NIST thermodynamics [13] still achieves high cyclohexane conversion under $90\%\text{ Ar}$ dilution at $1.013\text{ bar}$ ($X_{\text{CH}} = {{ benchmark.simulation_tcr_thermo.X_CH }}\%$, $T_{\text{max}} = {{ benchmark.simulation_tcr_thermo.T_max }}\text{ K}$), bounded below the sign-restored Table 4 case; meanwhile, under authentic Graaf kinetics, the elevated OTCR tube inlet temperature ($527.8\text{ K}$ vs. $503.15\text{ K}$ in CMR) shifts the methanol bed hotter ($T_{\text{max}} = {{ benchmark.simulation_tcr_thermo.T_max }}\text{ K}$ vs. ${{ benchmark.simulation_cmr.T_max }}\text{ K}$), lowering equilibrium methanol driving forces and giving a relative yield change of ${{ benchmark.simulation_tcr_thermo.rel_imp }}\%$ versus the simulated CMR rather than the published $+{{ benchmark.khademi_published.relative_improvement }}\%$. Dynamic Thiele modulus diagnostics at benchmark conditions yield tube-side $\bar{\eta}_{\text{tube}} = {{ benchmark.thiele.tube_eta_mean }}$ ($\eta_{\min} = {{ benchmark.thiele.tube_eta_min }}$, $\Phi_{\max} = {{ benchmark.thiele.tube_Phi_max }}$) and shell-side $\bar{\eta}_{\text{shell}} = {{ benchmark.thiele.shell_eta_mean }}$ ($\eta_{\min} = {{ benchmark.thiele.shell_eta_min}}$, $\Phi_{\max} = {{ benchmark.thiele.shell_Phi_max }}$), showing strong intraparticle diffusion resistance in the shell catalyst and localized resistance in the exothermic catalyst bed.

---

## 5. Results & Thermodynamic Ceiling Analysis

### 5.1 Theoretical Methanol Yield Ceiling (OTP) vs. Optimized CMR & TCR
**Table 3** presents the 5-node L-BFGS-B Optimal Temperature Profile (OTP) ceiling and best isothermal reactor performance under production VBF kinetics [1] ($L = 7.022\text{ m}$, $P_0 = 76.98\text{ bar}$, $F_0 = 0.640\text{ mol/s}$, $T_{\max} = 535.0\text{ K}$), alongside the equal-throughput optimized CMR and NSGA-II TCR knee point.

**Table 3.** Theoretical 5-node Optimal Temperature Profile (OTP) methanol yield ceilings and best isothermal tube benchmarks versus equal-throughput optimized CMR and NSGA-II TCR knee point ($F_{\text{exo},0} = 0.640\text{ mol/s}$).

| Thermal Trajectory / Reactor Regime | Pellet $\eta_{\text{exo}}$ | Characteristic Temperature(s) | Net $\text{CO}_x$ Yield (%) | Gross Eq. (18) Yield (%) | Gap to OTP Ceiling (pp) |
| :--- | :---: | :--- | :---: | :---: | :---: |
| **Best Isothermal Tube ($T_{\text{iso}}^*$)** | $0.35$ | $T_{\text{iso}}^* = {{ otp.eta035.best_T_iso }}\text{ K}$ | ${{ otp.eta035.best_iso_net }}\%$ | ${{ otp.eta035.best_iso_eq28 }}\%$ | — |
| **Theoretical 5-Node OTP Ceiling** | $0.35$ | $T(z) = [{{ otp.eta035.otp_nodes_str }}]\text{ K}$ | **${{ otp.eta035.otp_net }}\%$** | **${{ otp.eta035.otp_eq28 }}\%$** | $0.00\text{ pp}$ |
| **Equal-Throughput Optimized CMR** | $0.35$ | $T_0 = {{ conventional_optimized.T_exo_0 }}\text{ K}$, $T_{\text{cool}} = {{ conventional_optimized.T_coolant }}\text{ K}$ | **${{ conventional_optimized.yield_net_COx }}\%$** | **${{ conventional_optimized.yield_khademi_eq28 }}\%$** | ${{ cmr_opt_vs_otp_eta035_gap_pp }}\text{ pp}$ |
| **Equal-Throughput NSGA-II TCR Knee** | $0.35$ | $T_{\text{exo},0} = {{ tcr_nsga2_optimum.T_exo_0 }}\text{ K}$, $T_{\text{endo},0} = {{ tcr_nsga2_optimum.T_endo_0 }}\text{ K}$ | **${{ tcr_nsga2_optimum.yield_net_COx }}\%$** | **${{ tcr_nsga2_optimum.yield_khademi_eq28 }}\%$** | ${{ tcr_knee_vs_otp_eta035_gap_pp }}\text{ pp}$ |
| **Best Isothermal Tube (Intrinsic Limit)** | $1.00$ | $T_{\text{iso}}^* = {{ otp.eta100.best_T_iso }}\text{ K}$ | ${{ otp.eta100.best_iso_net }}\%$ | ${{ otp.eta100.best_iso_eq28 }}\%$ | — |
| **Theoretical 5-Node OTP Ceiling (Intrinsic)** | $1.00$ | $T(z) = [{{ otp.eta100.otp_nodes_str }}]\text{ K}$ | **${{ otp.eta100.otp_net }}\%$** | **${{ otp.eta100.otp_eq28 }}\%$** | $0.00\text{ pp}$ |

This ceiling analysis (**Table 3** and **Figure 2**) establishes the central scientific finding of the paper: at commercial intrapellet diffusion resistance ($\eta_{\text{exo}} = 0.35$), the optimized boiling-water CMR already captures almost the entire thermodynamic and kinetic yield envelope—trailing the idealized 5-node OTP trajectory by only **${{ cmr_opt_vs_otp_eta035_gap_pp }}\text{ pp}$** (and remaining within ${{ cmr_opt_vs_iso_eta035_gap_pp }}\text{ pp}$ of the best isothermal tube). Consequently, **thermal coupling with cyclohexane dehydrogenation should not be justified on the basis of superior methanol yield** (where the TCR knee point differs from the optimized CMR by ${{ tcr_vs_cmr_opt_yield_net_delta_pp }}\text{ pp}$ net), but must instead be evaluated candidly as a co-production trade-off between methanol output, benzene/hydrogen generation, lost boiling-water steam credit, and downstream azeotropic separation cost.

![Figure 2: OTP Theoretical Ceiling and PR-EOS Audit](figures/reactor_results.png)

*Figure 2.* (a) Piecewise-linear 5-node L-BFGS-B Optimal Temperature Profile trajectories $T^*(z)$ ($T_{\max} \le 535.0\text{ K}$) at $\eta_{\text{exo}} = 0.35$ and $\eta_{\text{exo}} = 1.00$ compared with realized axial bulk temperatures $T_{\text{exo}}(z)$ for the equal-throughput optimized CMR and NSGA-II TCR knee point. (b) Net $\text{CO}_x$ methanol yield ladder across all benchmark and ceiling states, confirming an OTP headroom of only ${{ cmr_opt_vs_otp_eta035_gap_pp }}\text{ pp}$ above the optimized CMR and a full-fugacity PR-EOS shift of ${{ eos.diff_pct_points }}\text{ pp}$.

### 5.2 Equal-Throughput Comparison Across All Five Reactor Regimes
**Table 4** summarizes all five production reactor configurations evaluated at strictly locked syngas feed ($F_{\text{exo},0} = 0.640\text{ mol/s}$ per tube, $\eta_{\text{exo}} = 0.35$, $N_{\text{tubes}} = 2962$). Complete 6-panel axial multiphysics profiles across the optimized CMR, baseline TCR modes, and NSGA-II TCR knee point are presented in **Figure 3**.

**Table 4.** Equal-throughput comparison across all five production reactor configurations ($F_{\text{exo},0} = 0.640\text{ mol/s}$ per tube, $\eta_{\text{exo}} = 0.35$, $N_{\text{tubes}} = 2962$).

| Performance Indicator | CMR Baseline | CMR Optimized | TCR Co-Current Baseline | TCR Counter-Current Baseline | TCR NSGA-II Knee Point |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Tube Inlet Temp $T_{\text{exo},0}$ (K)** | ${{ conventional_baseline.T_exo_0 }}\text{ K}$ | ${{ conventional_optimized.T_exo_0 }}\text{ K}$ | $503.15\text{ K}$ | $503.15\text{ K}$ | ${{ tcr_nsga2_optimum.T_exo_0 }}\text{ K}$ |
| **Coolant / Shell Inlet Temp (K)** | ${{ conventional_baseline.T_coolant }}\text{ K}$ | ${{ conventional_optimized.T_coolant }}\text{ K}$ | $485.00\text{ K}$ | $485.00\text{ K}$ | ${{ tcr_nsga2_optimum.T_endo_0 }}\text{ K}$ |
| **Syngas Feed $F_{\text{exo},0}$ (mol/s·tube)** | ${{ conventional_baseline.F_exo_0 }}$ | ${{ conventional_optimized.F_exo_0 }}$ | ${{ cocurrent_baseline.F_exo_0 }}$ | ${{ countercurrent_baseline.F_exo_0 }}$ | ${{ tcr_nsga2_optimum.F_exo_0 }}$ |
| **Net MeOH Yield ($\text{CO}_x$, %)** | ${{ conventional_baseline.yield_net_COx }}\%$ | ${{ conventional_optimized.yield_net_COx }}\%$ | ${{ cocurrent_baseline.yield_net_COx }}\%$ | ${{ countercurrent_baseline.yield_net_COx }}\%$ | ${{ tcr_nsga2_optimum.yield_net_COx }}\%$ |
| **Gross MeOH Yield (Eq. 18, %)** | ${{ conventional_baseline.yield_khademi_eq28 }}\%$ | ${{ conventional_optimized.yield_khademi_eq28 }}\%$ | ${{ cocurrent_baseline.yield_khademi_eq28 }}\%$ | ${{ countercurrent_baseline.yield_khademi_eq28 }}\%$ | ${{ tcr_nsga2_optimum.yield_khademi_eq28 }}\%$ |
| **$\text{CO}_2$ Conversion (%)** | ${{ conventional_baseline.X_CO2 }}\%$ | ${{ conventional_optimized.X_CO2 }}\%$ | ${{ cocurrent_baseline.X_CO2 }}\%$ | ${{ countercurrent_baseline.X_CO2 }}\%$ | ${{ tcr_nsga2_optimum.X_CO2 }}\%$ |
| **Total $\text{CO}_x$ Conversion (%)** | ${{ conventional_baseline.X_COx }}\%$ | ${{ conventional_optimized.X_COx }}\%$ | ${{ cocurrent_baseline.X_COx }}\%$ | ${{ countercurrent_baseline.X_COx }}\%$ | ${{ tcr_nsga2_optimum.X_COx }}\%$ |
| **Methanol Production (mol/s)** | ${{ conventional_baseline.MeOH_rate_net_plant }}$ | ${{ conventional_optimized.MeOH_rate_net_plant }}$ | ${{ cocurrent_baseline.MeOH_rate_net_plant }}$ | ${{ countercurrent_baseline.MeOH_rate_net_plant }}$ | ${{ tcr_nsga2_optimum.MeOH_rate_net_plant }}$ |
| **Methanol Output (t/d)** | ${{ conventional_baseline.daily_meoh_ton }}$ | ${{ conventional_optimized.daily_meoh_ton }}$ | ${{ cocurrent_baseline.daily_meoh_ton }}$ | ${{ countercurrent_baseline.daily_meoh_ton }}$ | ${{ tcr_nsga2_optimum.daily_meoh_ton }}$ |
| **Cyclohexane Conversion (%)** | $0.00\%$ | $0.00\%$ | ${{ cocurrent_baseline.X_CH }}\%$ | ${{ countercurrent_baseline.X_CH }}\%$ | ${{ tcr_nsga2_optimum.X_CH }}\%$ |
| **Co-Produced Benzene (t/d)** | $0.00$ | $0.00$ | ${{ cocurrent_baseline.daily_benzene_ton }}$ | ${{ countercurrent_baseline.daily_benzene_ton }}$ | ${{ tcr_nsga2_optimum.daily_benzene_ton }}$ |
| **Coproduced $\text{H}_2$ in Reformate (t/d)** | $0.00$ | $0.00$ | ${{ cocurrent_baseline.daily_h2_ton }}$ | ${{ countercurrent_baseline.daily_h2_ton }}$ | ${{ tcr_nsga2_optimum.daily_h2_ton }}$ |
| **Shell Outlet $y_{\text{CH}} / y_{\text{B}} / y_{\text{H}_2}$ (mol%)** | — | — | ${{ cocurrent_baseline.outlet_y_CH }} / {{ cocurrent_baseline.outlet_y_B }} / {{ cocurrent_baseline.outlet_y_H2 }}$ | ${{ countercurrent_baseline.outlet_y_CH }} / {{ countercurrent_baseline.outlet_y_B }} / {{ countercurrent_baseline.outlet_y_H2 }}$ | ${{ tcr_nsga2_optimum.outlet_y_CH }} / {{ tcr_nsga2_optimum.outlet_y_B }} / {{ tcr_nsga2_optimum.outlet_y_H2 }}$ |
| **Peak Bulk Temp $T_{\text{max,exo}}$ (K)** | ${{ conventional_baseline.T_max_exo }}\text{ K}$ | ${{ conventional_optimized.T_max_exo }}\text{ K}$ | ${{ cocurrent_baseline.T_max_exo }}\text{ K}$ | ${{ countercurrent_baseline.T_max_exo }}\text{ K}$ | ${{ tcr_nsga2_optimum.T_max_exo }}\text{ K}$ |
| **Peak Centerline Temp $T_{\text{cl,max}}$ (K)** | ${{ conventional_baseline.T_centerline_max }}\text{ K}$ | ${{ conventional_optimized.T_centerline_max }}\text{ K}$ | ${{ cocurrent_baseline.T_centerline_max }}\text{ K}$ | ${{ countercurrent_baseline.T_centerline_max }}\text{ K}$ | ${{ tcr_nsga2_optimum.T_centerline_max }}\text{ K}$ |
| **Mean Dynamic $k_{er}$ (W/(m·K))** | ${{ conventional_baseline.k_er_mean }}$ | ${{ conventional_optimized.k_er_mean }}$ | ${{ cocurrent_baseline.k_er_mean }}$ | ${{ countercurrent_baseline.k_er_mean }}$ | ${{ tcr_nsga2_optimum.k_er_mean }}$ |
| **Tube Pressure Drop $\Delta P_{\text{tube}}$ (bar)** | ${{ conventional_baseline.dP_tube }}$ | ${{ conventional_optimized.dP_tube }}$ | ${{ cocurrent_baseline.dP_tube }}$ | ${{ countercurrent_baseline.dP_tube }}$ | ${{ tcr_nsga2_optimum.dP_tube }}$ |
| **Shell Pressure Drop $\Delta P_{\text{shell}}$ (bar)** | — | — | ${{ cocurrent_baseline.dP_shell }}$ | ${{ countercurrent_baseline.dP_shell }}$ | ${{ tcr_nsga2_optimum.dP_shell }}$ |
| **Shell Exit Pressure $P_{\text{shell,out}}$ (bar)** | — | — | ${{ cocurrent_baseline.P_shell_out }}$ | ${{ countercurrent_baseline.P_shell_out }}$ | ${{ tcr_nsga2_optimum.P_shell_out }}$ |
| **Bed-Lifting Ratio $\Delta P_{\text{shell}}/P_{\text{bed}}$** | — | — | ${{ cocurrent_baseline.bed_lifting_ratio }}$ | ${{ countercurrent_baseline.bed_lifting_ratio }}$ | ${{ tcr_nsga2_optimum.bed_lifting_ratio }}$ |
| **Hold-Down Grid Status ($\mathcal{R}_{\text{lift}} \ge 0.85$)** | — | — | {{ co_hold_down_status }} | {{ counter_hold_down_status }} | {{ tcr_knee_hold_down_status }} |
| **Wall Heat Transfer $Q_{\text{wall}}$ (MW)** | ${{ conventional_baseline.Q_wall_total_MW }}\text{ MW}$ | ${{ conventional_optimized.Q_wall_total_MW }}\text{ MW}$ | ${{ cocurrent_baseline.Q_wall_total_MW }}\text{ MW}$ | ${{ countercurrent_baseline.Q_wall_total_MW }}\text{ MW}$ | ${{ tcr_nsga2_optimum.Q_wall_total_MW }}\text{ MW}$ |
| **CMR Steam Generation Credit (MW)** | ${{ conventional_baseline.cmr_steam_credit_MW }}\text{ MW}$ | ${{ conventional_optimized.cmr_steam_credit_MW }}\text{ MW}$ | $0.00\text{ MW}$ | $0.00\text{ MW}$ | $0.00\text{ MW}$ |
| **Tube Enthalpy Closure Error (%)** | ${{ conventional_baseline.enthalpy_err_tube_pct }}\%$ | ${{ conventional_optimized.enthalpy_err_tube_pct }}\%$ | ${{ cocurrent_baseline.enthalpy_err_tube_pct }}\%$ | ${{ countercurrent_baseline.enthalpy_err_tube_pct }}\%$ | ${{ tcr_nsga2_optimum.enthalpy_err_tube_pct }}\%$ |

*Note:* Hold-down grid status in **Table 4** is flagged as Required whenever $\mathcal{R}_{\text{lift}} = \Delta P_{\text{shell}} / P_{\text{bed}} \ge 0.85$ (Eq. (9)).

![Figure 3: Six-Panel Multiphysics Axial Profiles](figures/tcr_multiphysics_profiles.png)

*Figure 3.* Six-panel axial multiphysics profiles at locked syngas throughput ($F_{\text{exo},0} = 0.640\text{ mol/s}$ per tube): (a) tube and shell temperature profiles against the $535.0\text{ K}$ Cu sintering threshold; (b) axial net $\text{CO}_x$ methanol yield; (c) shell-side cyclohexane conversion; (d) local inter-stream wall heat flux $q''(z)$; (e) Ergun pressure drops $\Delta P(z)$ benchmarked against the static shell bed weight ($P_{\text{bed}} = {{ tcr_nsga2_optimum.bed_weight_bar }}\text{ bar}$); and (f) local overall heat transfer coefficient $U(z)$ elevated downstream by $\text{H}_2$ enrichment.

### 5.3 Engineering Audit, Centerline Safety, Shell Hydraulics & NSGA-II Pareto Trade-Offs
Simply optimizing the conventional reactor over $(T_{\text{exo},0}, T_{\text{coolant}})$ raises net methanol yield from ${{ conventional_baseline.yield_net_COx }}\%$ to ${{ conventional_optimized.yield_net_COx }}\%$ ($+{{ delta_cmr_yield_net_pct }}\%$ relative gain; gross Eq. (18) from ${{ conventional_baseline.yield_khademi_eq28 }}\%$ to ${{ conventional_optimized.yield_khademi_eq28 }}\%$, $+{{ delta_cmr_yield_eq28_pct }}\%$), with dynamic radial conductivity $k_{er,\text{mean}} = {{ conventional_optimized.k_er_mean }}\text{ W/(m}\cdot\text{K)}$ yielding a radial centerline rise of $\Delta T_{\text{radial}} = {{ cmr_opt_delta_T_radial_K }}\text{ K}$ and peak centerline temperature $T_{\text{cl,max}} = {{ conventional_optimized.T_centerline_max }}\text{ K}$.

At the NSGA-II TCR knee point ($T_{\text{exo},0} = {{ tcr_nsga2_optimum.T_exo_0 }}\text{ K}$, $T_{\text{endo},0} = {{ tcr_nsga2_optimum.T_endo_0 }}\text{ K}$, $F_{\text{endo},0} = {{ tcr_nsga2_optimum.F_endo_0 }}\text{ mol/s}$, $P_{\text{endo},0} = {{ tcr_nsga2_optimum.P_endo_0 }}\text{ bar}$), **Figure 4** consolidates the First-Law energy, centerline thermal safety, and shell hydraulic stability audits:
- **Radial Centerline Safety & 1D Gradient Check (Figure 4b):** Unified dynamic Bauer–Schlünder radial dispersion ($k_{er,\text{mean}} = {{ conventional_optimized.k_er_mean }}\text{ W/(m}\cdot\text{K)}$ in the optimized CMR and ${{ tcr_nsga2_optimum.k_er_mean }}\text{ W/(m}\cdot\text{K)}$ at the TCR knee point) keeps radial centerline temperature gradients small ($\Delta T_{\text{radial}} = {{ cmr_opt_delta_T_radial_K }}\text{ K}$ and ${{ tcr_knee_delta_T_radial_K }}\text{ K}$, respectively). Consequently, **both** optimized designs remain within the $535.0\text{ K}$ copper sintering ceiling—reaching $T_{\text{centerline,max}} = {{ conventional_optimized.T_centerline_max }}\text{ K}$ (bulk ${{ conventional_optimized.T_max_exo }}\text{ K}$) in the optimized CMR and $T_{\text{centerline,max}} = {{ tcr_nsga2_optimum.T_centerline_max }}\text{ K}$ (bulk ${{ tcr_nsga2_optimum.T_max_exo }}\text{ K}$) at the TCR knee point—confirming small radial temperature gradients in the 1D pseudo-homogeneous model. By contrast, the unoptimized counter-current baseline ($T_{\text{centerline,max}} = {{ countercurrent_baseline.T_centerline_max }}\text{ K}$, bulk ${{ countercurrent_baseline.T_max_exo }}\text{ K}$) breaches the $535.0\text{ K}$ sintering threshold (while the unoptimized co-current baseline peaks near the ceiling at $T_{\text{centerline,max}} = {{ cocurrent_baseline.T_centerline_max }}\text{ K}$, bulk ${{ cocurrent_baseline.T_max_exo }}\text{ K}$), illustrating why both bulk and centerline temperatures should be explicitly bounded in optimization.
- **Shell Hydraulics & Bed-Lifting Engineering (Figure 4c):** Pressurizing the shell inlet to ${{ tcr_nsga2_optimum.P_endo_0 }}\text{ bar}$ guarantees positive effluent discharge at $P_{\text{shell,out}} = {{ tcr_nsga2_optimum.P_shell_out }}\text{ bar} \ge 1.15\text{ bar}$ ($\Delta P_{\text{shell}} = {{ tcr_nsga2_optimum.dP_shell }}\text{ bar}$). Auditing $\Delta P_{\text{shell}}$ against the static $\text{Pt/Al}_2\text{O}_3$ bed weight ($P_{\text{bed}} = {{ tcr_nsga2_optimum.bed_weight_bar }}\text{ bar}$) yields a bed-lifting ratio of **${{ tcr_nsga2_optimum.bed_lifting_ratio }}$** (hold-down grid: {{ tcr_knee_hold_down_status }}; co-current baseline $\mathcal{R}_{\text{lift}} = {{ cocurrent_baseline.bed_lifting_ratio }}$: {{ co_hold_down_status }}; counter-current baseline $\mathcal{R}_{\text{lift}} = {{ countercurrent_baseline.bed_lifting_ratio }}$: {{ counter_hold_down_status }}). Any vertical upward-flow implementation operating near or above $\mathcal{R}_{\text{lift}} = 0.85$ therefore requires either a mechanical top hold-down grid or downward shell-side gas flow. Quantifying annular wall-channeling sensitivity ($\varepsilon_{\text{shell}} = 0.45$ vs. $0.40$ bulk) at the knee point lowers $\Delta P_{\text{shell}}$ to ${{ wc.dP_shell_045_bar }}\text{ bar}$ ($\mathcal{R}_{\text{lift}} = {{ wc.bed_lifting_ratio_045_fixed_rho_b }}$ at fixed $\rho_b$ and ${{ wc.bed_lifting_ratio_045_fixed_rho_p }}$ at fixed $\rho_p$), confirming that uniform $\varepsilon_{\text{shell}} = 0.40$ provides a conservative upper bound on bed-lifting risk.

![Figure 4: System-Level Engineering Audit of Energy, Centerline Safety, and Shell Hydraulics](figures/comparison_coupled_vs_conventional.png)

*Figure 4.* System-level engineering audit: (a) First-Law battery-limit thermal heating duties ($\text{MW}_{\text{th}}$) contrasting optimized CMR steam-credit recovery against TCR feed conditioning and extractive distillation reboiler load, with flash cooling ($\text{MW}_{\text{cw}}$) and $\text{H}_2$ PSA compression work ($\text{MW}_e$) reported separately by energy quality; (b) peak bulk vs. dynamic radial centerline temperatures against the $535.0\text{ K}$ Cu sintering ceiling; and (c) shell upward-flow bed-lifting ratios ($\Delta P_{\text{shell}} / P_{\text{bed}}$) relative to the $0.85$ hold-down grid threshold and $1.00$ fluidization boundary.

Across the broader design space under locked syngas throughput ($0.640\text{ mol/s}$), the multi-objective NSGA-II Pareto frontier (**Figure 5**) quantifies the unavoidable trade-off between methanol synthesis yield, benzene/hydrogen co-production, and peak tube temperature—demonstrating that every feasible co-current TCR operating point remains strictly bounded below both the optimized CMR yield (${{ conventional_optimized.yield_net_COx }}\%$) and the theoretical 5-node OTP ceiling (${{ otp.eta035.otp_net }}\%$).

![Figure 5: NSGA-II Multi-Objective Pareto Frontier Under Thermodynamic Ceilings](figures/nsga2_pareto_front.png)

*Figure 5.* Multi-objective NSGA-II optimization of co-current TCR operation ($F_{\text{exo},0} = 0.640\text{ mol/s}$, $\eta_{\text{exo}} = 0.35$): (a) 2D Pareto projection showing net $\text{CO}_x$ methanol yield vs. plant benzene production rate colored by $T_{\text{exo},0}$, highlighting the knee point (${{ tcr_nsga2_optimum.yield_net_COx }}\%$ yield, ${{ tcr_nsga2_optimum.Benzene_rate_plant }}\text{ mol/s}$ benzene) bounded strictly beneath the optimized CMR (${{ conventional_optimized.yield_net_COx }}\%$) and 5-node OTP ceiling (${{ otp.eta035.otp_net }}\%$); (b) 3D objective space mapping benzene production, net methanol yield, and peak tube temperature $T_{\max}$ (K) colored by shell inlet pressure $P_{\text{endo},0}$.

### 5.4 Dual Real-Gas Peng–Robinson EOS vs. Ideal-Gas Audit
To resolve high-pressure non-ideality at $76.98\text{ bar}$ transparently across both reactors, **Table 5** evaluates **both** the optimized CMR ($T_0 = {{ eos.T0_K }}\text{ K}$, $T_{\text{cool}} = {{ eos.T_cool_K }}\text{ K}$) and the NSGA-II TCR knee point ($T_{\text{exo},0} = {{ eos.tcr_knee.T_exo_0 }}\text{ K}$, $T_{\text{endo},0} = {{ eos.tcr_knee.T_endo_0 }}\text{ K}$) at $\eta_{\text{exo}} = {{ eos.eta_exo }}$ across all three real-gas levels using Peng–Robinson [6] van der Waals mixing rules ($k_{ij} = {{ eos.kij }}$): (a) Ideal Gas ($p_i = y_i P$, $\phi_i \equiv 1$, $Z \equiv 1$); (b) PR-EOS Equilibrium/Hydrodynamic Only ($K_\phi$-corrected $K_{\text{eq}}$ and $Z$-corrected Ergun $\Delta P$, ideal $p_i$ in rate numerator/denominator); and (c) PR-EOS Full Fugacity ($f_i = \phi_i p_i$ substituted into all numerator, denominator, and driving-force terms of Eqs. (12)–(13) alongside $Z$-corrected $\Delta P$).

**Table 5.** Dual Peng–Robinson equation-of-state (PR-EOS, $k_{ij} = {{ eos.kij }}$) sensitivity audit across optimized CMR and NSGA-II TCR knee operating points ($\eta_{\text{exo}} = {{ eos.eta_exo }}$).

| Reactor & Thermodynamic State Formulation | Characteristic Inlet Temps (K) | Net $\text{CO}_x$ Methanol Yield (%) | Peak Bulk Temp $T_{\text{max}}$ (K) | Shift vs. Ideal Gas (pp) |
| :--- | :---: | :---: | :---: | :---: |
| **CMR Opt. — Ideal Gas ($p_i = y_i P$)** | ${{ eos.T0_K }}\text{ / }{{ eos.T_cool_K }}\text{ K}$ | ${{ eos.yield_net_ideal }}\%$ | ${{ eos.T_max_ideal }}\text{ K}$ | $0.00\text{ pp}$ |
| **CMR Opt. — PR-EOS ($K_\phi + Z$ Only)** | ${{ eos.T0_K }}\text{ / }{{ eos.T_cool_K }}\text{ K}$ | ${{ eos.cmr.kphi_z.yield_net }}\%$ | ${{ eos.cmr.kphi_z.T_max }}\text{ K}$ | ${{ eos.cmr.kphi_z.diff_pp }}\text{ pp}$ |
| **CMR Opt. — PR-EOS Full Fugacity ($f_i = \phi_i p_i$)** | ${{ eos.T0_K }}\text{ / }{{ eos.T_cool_K }}\text{ K}$ | **${{ eos.yield_net_real_eos }}\%$** | ${{ eos.T_max_real_eos }}\text{ K}$ | **${{ eos.diff_pct_points }}\text{ pp}$** |
| **TCR Knee — Ideal Gas ($p_i = y_i P$)** | ${{ eos.tcr_knee.T_exo_0 }}\text{ / }{{ eos.tcr_knee.T_endo_0 }}\text{ K}$ | ${{ eos.tcr_knee.ideal.yield_net }}\%$ | ${{ eos.tcr_knee.ideal.T_max }}\text{ K}$ | $0.00\text{ pp}$ |
| **TCR Knee — PR-EOS ($K_\phi + Z$ Only)** | ${{ eos.tcr_knee.T_exo_0 }}\text{ / }{{ eos.tcr_knee.T_endo_0 }}\text{ K}$ | ${{ eos.tcr_knee.kphi_z.yield_net }}\%$ | ${{ eos.tcr_knee.kphi_z.T_max }}\text{ K}$ | ${{ eos.tcr_knee.kphi_z.diff_pp }}\text{ pp}$ |
| **TCR Knee — PR-EOS Full Fugacity ($f_i = \phi_i p_i$)** | ${{ eos.tcr_knee.T_exo_0 }}\text{ / }{{ eos.tcr_knee.T_endo_0 }}\text{ K}$ | **${{ eos.tcr_knee.full.yield_net }}\%$** | ${{ eos.tcr_knee.full.T_max }}\text{ K}$ | **${{ eos.tcr_knee.full.diff_pp }}\text{ pp}$** |

At the CMR hotspot ($K_{\phi,1} = {{ eos.cmr_hot.K_phi1 }}$, $K_{\phi,2} = {{ eos.cmr_hot.K_phi2 }}$; $\phi_{\text{CH}_3\text{OH}} = {{ eos.cmr_hot.phi_MeOH }}$, $\phi_{\text{H}_2\text{O}} = {{ eos.cmr_hot.phi_H2O }}$, $\phi_{\text{H}_2} = {{ eos.cmr_hot.phi_H2 }}$), equilibrium/hydrodynamic correction alone ($K_\phi + Z$) yields a near-zero shift of ${{ eos.cmr.kphi_z.diff_pp }}\text{ pp}$ on CMR (${{ eos.tcr_knee.kphi_z.diff_pp }}\text{ pp}$ on TCR knee; $K_{\phi,1} = {{ eos.tcr_hot.K_phi1 }}$, $K_{\phi,2} = {{ eos.tcr_hot.K_phi2 }}$), whereas substituting $f_i = \phi_i p_i$ into the cubic VBF adsorption denominator relieves water inhibition ($\phi_{\text{H}_2\text{O}} < 1$) and boosts net yields by ${{ eos.diff_pct_points }}\text{ pp}$ (CMR) and ${{ eos.tcr_knee.full.diff_pp }}\text{ pp}$ (TCR knee) comparably across both configurations—preserving the relative CMR-vs-TCR comparison (**Table 5**).

### 5.5 Parametric Sensitivity: Effectiveness Factor ($\eta_{\text{exo}}$), $\text{H}_2$ Co-Feed & Shell-Side Heat Transfer ($h_{w,\text{shell}}$)
Sensitivity sweeps (**Figure 6**) under a constant effectiveness factor isolate the governing role of catalyst pellet effectiveness factor $\eta_{\text{exo}} \in [0.20, 1.00]$ on co-current TCR performance (**Table 6**), alongside the effect of $5\text{ mol}\%$ $\text{H}_2$ co-feed on shell conversion (**Table 7**). Furthermore, because the low-pressure annular shell gas exhibits substantially lower convective conductance than the high-pressure $\text{H}_2$-rich tube syngas, shell-side heat transfer accounts for **$70.8\text{--}75.9\%$ of total wall thermal resistance** ($1/U$, Eq. (6)) at the NSGA-II TCR knee point (and $77.1\text{--}82.9\%$ in the baseline TCR configurations). To quantify epistemic uncertainty in annular packed-bed wall Nusselt correlations, **Table 8** reports a $\pm 30\%$ perturbation sweep on the shell-side heat-transfer scaling factor ($0.70\times, 1.00\times, 1.30\times$) evaluated directly at the NSGA-II TCR knee point ($F_{\text{exo},0} = 0.640\text{ mol/s}$, $\eta_{\text{exo}} = 0.35$).

{{ table_eta_sweep }}

{{ table_h2_cofeed }}

{{ ho_sensitivity_table }}

**Table 8** demonstrates that while $\pm 30\%$ variations in $h_{w,\text{shell}}$ noticeably shift $\bar{U}$, coupled wall heat transfer $Q_{\text{wall}}$, peak catalyst temperature ($T_{\text{max,exo}}$, $T_{\text{cl,max}}$), and endothermic cyclohexane conversion $X_{\text{CH}}$, the single-pass methanol yield remains tightly bounded below the OTP ceiling established in Section 5.1—confirming that our central ceiling and techno-economic conclusions are robust against shell-side heat transfer correlation uncertainty.

![Figure 6: Four-Panel Parametric Sensitivity Analysis](figures/sensitivity_analysis.png)

*Figure 6.* Four-panel parametric sensitivity analysis (constant effectiveness factor mode, $F_{\text{exo},0} = 0.640\text{ mol/s}$): (a) tube inlet temperature $T_{\text{exo},0}$ sweep; (b) shell feed flow rate $F_{\text{endo},0}$ sweep; (c) pellet effectiveness factor $\eta_{\text{exo}} \in [0.20, 1.00]$ sweep; and (d) $\pm 30\%$ perturbation of shell-side wall heat transfer coefficient $h_{w,\text{shell}}$ at the NSGA-II knee point showing net methanol yield vs. peak bulk temperature $T_{\text{max,exo}}$ relative to the optimized CMR yield (${{ conventional_optimized.yield_net_COx }}\%$) and $535.0\text{ K}$ Cu sintering ceiling.

---

## 6. Plant Battery-Limit Energy, Separation Accounting & Industrial Operability

A rigorous First-Law techno-economic comparison must evaluate **all** energy streams crossing the plant battery limits while strictly preserving thermodynamic energy-quality boundaries: **external heating duties ($\text{MW}_{\text{th}}$)**, **cooling-water heat rejection ($\text{MW}_{\text{cw}}$)**, and **electrical shaft work ($\text{MW}_e$)** are reported in separate sections of **Table 9** (and visualized in **Figure 4a**) and are **never** summed across distinct energy qualities.

**Table 9.** First-Law battery-limit energy, FEHE pinch integration ($\Delta T_{\min} = 15\text{ K}$), cooling-water, and electrical shaft work audit comparing the optimized CMR and the NSGA-II TCR knee point.

| Battery-Limit Energy / Utility Stream (First-Law Grade) | Optimized CMR | TCR NSGA-II Knee Point | Engineering Basis & Impact |
| :--- | :---: | :---: | :--- |
| **External Heating & Steam-Credit Streams ($\text{MW}_{\text{th}}$)** | | | *Consistent thermal-heating basis only* |
| **Syngas Sensible Preheating ($298.15\text{ K} \to T_{\text{exo},0}$)** | ${{ conventional_optimized.syngas_preheat_duty_MW }}\text{ MW}_{\text{th}}$ | ${{ tcr_nsga2_optimum.syngas_preheat_duty_MW }}\text{ MW}_{\text{th}}$ | High-pressure syngas feed preheating |
| **Cyclohexane Vaporization & Preheating** | $0.00\text{ MW}_{\text{th}}$ | ${{ tcr_nsga2_optimum.cyclohexane_vaporization_and_preheat_duty_MW }}\text{ MW}_{\text{th}}$ | Liquid preheat + $\Delta H_{\text{vap}} = 30.1\text{ kJ/mol}$ + superheat |
| **Total Upstream Feed Conditioning Duty** | **${{ conventional_optimized.syngas_preheat_duty_MW }}\text{ MW}_{\text{th}}$** | **${{ tcr_nsga2_optimum.total_feed_preheat_duty_MW }}\text{ MW}_{\text{th}}$** | External feed heating input (baseline TCR: ${{ process_thermal_duties.total_feed_preheat_duty_MW }}\text{ MW}_{\text{th}}$) |
| **Downstream Extractive Distillation Reboiler** | $0.00\text{ MW}_{\text{th}}$ | **${{ tcr_nsga2_optimum.Q_reboiler_sep_MW }}\text{ MW}_{\text{th}}$** | Total $\text{C}_6$ feed ($\text{C}_6\text{H}_6 + \text{C}_6\text{H}_{12}$) at $2.0\text{ MJ/kg}_{\text{C}_6}$ [15,16] |
| **CMR Boiling-Water Steam Generation Credit** | **$-{{ conventional_optimized.cmr_steam_credit_MW }}\text{ MW}_{\text{th}}$** | $0.00\text{ MW}_{\text{th}}$ | Exportable MP steam credit (baseline CMR: ${{ conventional_baseline.cmr_steam_credit_MW }}\text{ MW}_{\text{th}}$) |
| **Net External Heating Duty (Feed + Reboiler $-$ Steam Credit)** | **${{ cmr_opt_net_thermal_demand_MW }}\text{ MW}_{\text{th}}$** | **${{ tcr_nsga2_optimum.total_plant_thermal_input_MW }}\text{ MW}_{\text{th}}$** | Unpinched TCR heating penalty vs. CMR: **${{ tcr_vs_cmr_net_thermal_penalty_MW }}\text{ MW}_{\text{th}}$** |
| **FEHE Pinch Heat Recovery ($\Delta T_{\min} = 15\text{ K}$)** | $-{{ ble.fehe_recovered_cmr_MW }}\text{ MW}_{\text{th}}$ | $-{{ ble.fehe_recovered_tcr_MW }}\text{ MW}_{\text{th}}$ | Effluent preheats syngas; $1.34\text{ bar}$ shell cannot boil $2.84\text{ bar}$ CH or reboiler |
| **Pinched Net External Heating Duty** | **${{ ble.cmr_pinched_net_heating_MW }}\text{ MW}_{\text{th}}$** | **${{ ble.tcr_pinched_net_heating_MW }}\text{ MW}_{\text{th}}$** | Pinched TCR heating penalty vs. pinched CMR: **${{ ble.delta_pinched_MW }}\text{ MW}_{\text{th}}$** |
| **Internal Wall Transfer & Cooling-Water Duties ($\text{MW}_{\text{cw}}$)** | | | *Not summed into $\text{MW}_{\text{th}}$ heating duty* |
| **Reaction-Zone Wall Heat Transfer / Cooling** | ${{ conventional_optimized.Q_wall_total_MW }}\text{ MW}_{\text{th}}$ (boiling jacket) | **$0.0\text{ kW}$** (${{ tcr_nsga2_optimum.Q_wall_total_MW }}\text{ MW}_{\text{th}}$ *in situ*) | Core heat transfer across $2962$ tube walls |
| **Downstream Methanol Tube Flash Condenser** | ${{ conventional_optimized.Q_flash_condenser_MW }}\text{ MW}_{\text{cw}}$ | ${{ tcr_nsga2_optimum.Q_flash_condenser_tube_MW }}\text{ MW}_{\text{cw}}$ | Cooling-water duty cooling tube effluent to $308.15\text{ K}$ |
| **Downstream Reformate / Shell Flash Condenser** | $0.00\text{ MW}_{\text{cw}}$ | ${{ tcr_nsga2_optimum.Q_flash_condenser_shell_MW }}\text{ MW}_{\text{cw}}$ | Cooling-water duty cooling shell reformate to $308.15\text{ K}$ |
| **Electrical Shaft Work ($\text{MW}_e$)** | | | *High-grade work; not summed into $\text{MW}_{\text{th}}$* |
| **Hydrogen PSA Compression Work (Isothermal Pure-$\text{H}_2$)** | $0.00\text{ MW}_e$ | **${{ tcr_nsga2_optimum.W_psa_H2_MW }}\text{ MW}_e$** | Isothermal compression of net produced $\text{H}_2$ ($P_{\text{shell,out}} \to 20\text{ bar}$, $313.15\text{ K}$, $\eta_{\text{iso}} = 0.75$) |
| **Hydrogen PSA Compression Work (3-Stage Adiabatic Co-Feed)** | $0.00\text{ MW}_e$ | **${{ ble.psa_3stage_adiabatic_full_cofeed_MW }}\text{ MW}_e$** | 3-stage adiabatic ($\gamma = 1.405$, $\eta_{\text{isen}} = 0.75$) on total $\text{H}_2$; $\text{C}_6$ slip = ${{ ble.shell_flash_c6_vapor_slip_pct }}\%$ |

### 6.1 Candid Techno-Economic Framing
1. **The Steam-Credit vs. Azeotrope Penalty:** Notably, the *in situ* coupled wall heat transferred inside the TCR (${{ tcr_nsga2_optimum.Q_wall_total_MW }}\text{ MW}_{\text{th}}$) roughly matches the foregone CMR boiling-water steam credit (${{ conventional_optimized.cmr_steam_credit_MW }}\text{ MW}_{\text{th}}$), so the unpinched net external heating penalty (${{ tcr_vs_cmr_net_thermal_penalty_MW }}\text{ MW}_{\text{th}}$ in **Table 9**) arises fundamentally from cyclohexane vaporization/preheating and downstream benzene–cyclohexane extractive distillation. Because single-pass cyclohexane dehydrogenation at $485\text{--}535\text{ K}$ and ${{ tcr_nsga2_optimum.P_endo_0 }}\text{ bar}$ is strictly bounded by Le Chatelier equilibrium at $X_{\text{CH}} = {{ tcr_nsga2_optimum.X_CH }}\%$, **${{ tcr_knee_unconverted_ch_pct }}\%$** of the shell cyclohexane passes through unconverted. Separating co-produced benzene ($T_{\text{bp}} = 80.1^\circ\text{C}$) from unconverted cyclohexane ($T_{\text{bp}} = 80.7^\circ\text{C}$) requires breaking a close-boiling azeotrope ($\Delta T_{\text{bp}} = 0.6\text{ K}$) via sulfolane or NMP extractive distillation plus solvent recovery. Evaluating reboiler demand on the **total $\text{C}_6$ liquid mixture mass flow** entering the extractive column at $2.0\text{ MJ/kg}_{\text{C}_6}$ (the midpoint of the $1.5\text{--}2.5\text{ MJ/kg}_{\text{C}_6}$ industrial range reported by Qin et al. [15] and Sun et al. [16]) yields ${{ tcr_nsga2_optimum.Q_reboiler_sep_MW }}\text{ MW}_{\text{th}}$ (sensitivity range ${{ ble.extractive_range_min_MW }}\text{--}{{ ble.extractive_range_max_MW }}\text{ MW}_{\text{th}}$ across $1.5\text{--}2.5\text{ MJ/kg}_{\text{C}_6}$), in addition to ${{ tcr_nsga2_optimum.cyclohexane_vaporization_and_preheat_duty_MW }}\text{ MW}_{\text{th}}$ of cyclohexane vaporization/preheating and separate flash-condenser cooling duties ($\text{MW}_{\text{cw}}$). Incorporating feed–effluent heat-exchanger (FEHE, $\Delta T_{\min} = 15\text{ K}$) pinch integration recovers ${{ ble.fehe_recovered_cmr_MW }}\text{ MW}_{\text{th}}$ on CMR (net pinched heat export ${{ ble.cmr_pinched_net_heating_MW }}\text{ MW}_{\text{th}}$) and ${{ ble.fehe_recovered_tcr_MW }}\text{ MW}_{\text{th}}$ on TCR (offsetting syngas preheat while leaving ${{ ble.tcr_pinched_net_heating_MW }}\text{ MW}_{\text{th}}$ because $1.34\text{ bar}$ shell condensation cannot boil $2.84\text{ bar}$ cyclohexane or drive the extractive reboiler; net pinched penalty ${{ ble.delta_pinched_MW }}\text{ MW}_{\text{th}}$). Furthermore, Raoult's Law flash equilibrium at $308.15\text{ K}$ and $P_{\text{shell,out}} = {{ tcr_nsga2_optimum.P_shell_out }}\text{ bar}$ indicates ${{ ble.shell_flash_c6_vapor_slip_pct }}\%$ uncondensed $\text{C}_6$ vapor slip in the $\text{H}_2$ off-gas unless chilled or compressed prior to phase separation. Downstream $\text{H}_2$ PSA feed compression from $P_{\text{shell,out}}$ to $20.0\text{ bar}$ at $313.15\text{ K}$ requires ${{ tcr_nsga2_optimum.W_psa_H2_MW }}\text{ MW}_e$ (pure-$\text{H}_2$ isothermal lower bound) versus ${{ ble.psa_3stage_adiabatic_full_cofeed_MW }}\text{ MW}_e$ for 3-stage adiabatic compression ($\gamma = 1.405$, $\eta_{\text{isen}} = 0.75$) including the $5\%\ \text{H}_2$ co-feed.
2. **Co-Product Valuation Requirement:** Consequently, methanol–cyclohexane thermal coupling is economically viable *only* when the market premium for co-produced benzene (${{ tcr_nsga2_optimum.daily_benzene_ton }}\text{ t/d}$) and reformate-derived hydrogen (${{ tcr_nsga2_optimum.daily_h2_ton }}\text{ t/d}$ within an $\text{H}_2$-rich reformate stream containing ${{ tcr_nsga2_optimum.outlet_y_H2 }}\text{ mol}\% \text{ H}_2$) outweighs the lost steam credit, extractive distillation opex/capex, and added shell-and-tube mechanical complexity. Note that this coproduct hydrogen originates from hydrocarbon dehydrogenation and represents fossil/LOHC-carrier hydrogen rather than renewable electrolytic hydrogen unless bio-derived cyclohexane is sourced.

### 6.2 Industrial Operability, Model Validity, and Scope Limitations
Beyond steady-state First-Law energy accounting, commercial deployment of a methanol–cyclohexane TCR faces decisive mechanical, operational, and modeling constraints that must be evaluated transparently:

1. **Catalyst Turnaround & Precious-Metal CAPEX:** Filling the $2962$ triangular-pitch annular shell unit cells ($A_{\text{shell}} = 1.2566 \times 10^{-3}\text{ m}^2$, $L = 7.022\text{ m}$, $\rho_{b,\text{endo}} = 1077.0\text{ kg/m}^3$) requires a dynamic shell $\text{Pt/Al}_2\text{O}_3$ catalyst charge of **${{ knee_shell_cat_ton }}\text{ tonnes}$**. At commercial dehydrogenation loadings of $0.3\text{--}1.0\text{ wt}\%\text{ Pt}$, this corresponds to **${{ knee_pt_min_kg }}\text{--}{{ knee_pt_max_kg }}\text{ kg}$ of metallic platinum** locked inside a single reactor shell—representing a multi-million-dollar precious-metal working-capital inventory absent in boiling-water CMRs. Moreover, commercial $\text{Cu/ZnO/Al}_2\text{O}_3$ (typical 3–5 year life) and $\text{Pt/Al}_2\text{O}_3$ (periodic oxidative decoking/regeneration) exhibit mismatched deactivation schedules, necessitating complex mechanical tube-bundle unloading, vacuum catalyst extraction, and shell repacking without inducing packing maldistribution.
2. **Process Control, Startup Sequencing & High-$\Delta P$ Safety Interlocks:** Unlike a boiling-water Lurgi jacket—whose saturation temperature is self-regulating via steam-drum pressure—a TCR couples two chemically and economically distinct production loops without an independent reaction-zone heat sink. Startup requires synchronized preheating of both streams and careful light-off sequencing to prevent copper thermal runaway if endothermic shell flow trips or loses vaporization feed. Equally critical, the $\sim 75\text{ bar}$ tube-to-shell differential pressure creates an acute process-safety and catalyst-integrity hazard: even a minor tube-wall pinhole leak injects high-pressure $\text{CO}$-bearing syngas directly into the low-pressure shell, instantaneously poisoning the $\text{Pt/Al}_2\text{O}_3$ bed via strong $\text{CO}$ chemisorption and risking rapid shell over-pressurization unless protected by fast-acting pressure-relief headers and emergency isolation interlocks.
3. **Model Validity and Scope Boundaries:** Four deliberate modeling boundaries bound the interpretation of these results:
   - *(i) Constant lumped effectiveness factor vs. 2D dusty-gas pellet transport:* Production runs apply a constant lumped $\eta_{\text{exo}} = 0.35$ rather than solving coupled non-isothermal Stefan–Maxwell/dusty-gas pellet equations at every axial node. While our $\eta_{\text{exo}} \in [0.20, 1.00]$ sensitivity sweep (**Table 6**) and dual-$\eta$ OTP ceilings ($\eta = 0.35, 1.00$, **Table 3**) bracket the full kinetic envelope, spatially varying intrapellet concentration gradients in a 2D heterogeneous model could slightly shift local hotspot shapes.
   - *(ii) Itoh [4] shell kinetic extrapolation:* The Itoh [4] dehydrogenation rate parameters were originally fitted near $423\text{--}523\text{ K}$ and $101.3\text{ kPa}$; applying them at $2.0\text{--}3.0\text{ bar}$ and up to $\sim 535\text{ K}$ extrapolates beyond the original experimental pressure–temperature envelope, although thermodynamic reversibility is strictly preserved via NIST-anchored Kirchhoff $K_p(T)$ [13].
   - *(iii) Annular wall-channeling voidage effect on Ergun $\Delta P_{\text{shell}}$:* In the narrow triangular-pitch annular gap (equivalent width $\sim 3.7\, d_p$), geometric wall-packing disruption increases near-wall voidage to $\varepsilon \approx 0.43\text{--}0.48$ relative to bulk $\varepsilon = 0.40$, as quantified in Section 5.3 ($\varepsilon = 0.45$ sensitivity). Uniform-voidage Ergun correlation therefore provides a conservative upper bound on $\Delta P_{\text{shell}}$ and $\mathcal{R}_{\text{lift}}$.
   - *(iv) Single-pass fixed-inlet scope vs. closed recycle loop & plant-data validation:* This study benchmarks single-pass reactors at strictly fixed syngas inlet conditions ($F_{\text{exo},0} = 0.640\text{ mol/s}$) rather than a closed methanol synthesis recycle loop ($3:1\text{--}5:1$ recycle ratio). Likewise, kinetic parameters follow published VBF [1] and Graaf et al. [3] models rather than parameters refitted to proprietary commercial plant data.

---

## 7. Conclusions

1. **Benchmark Forensics Resolve Published Discrepancies:** Re-examining Khademi et al. [2] uncovers critical typographical errors in their printed Table 1 methanol kinetic parameters ($E_{a,1}$ off by $50\text{ kJ/mol}$, RWGS pre-exponential off by $10^5$) and Table 4 cyclohexane equilibrium temperature sensitivity (printed $B = +3190\text{ K}$ vs. NIST-anchored van 't Hoff slope ${{ benchmark.table4_typo.true_dH_over_R }}\text{ K}$), alongside a $+3.57\text{ pp}$ gross-yield offset in Eq. (18). Transparent dual reporting of gross and net $\text{CO}_x$ yields is essential for reproducible benchmarking.
2. **Optimized Conventional Reactors Already Approach the Theoretical OTP Ceiling:** Under commercial intrapellet diffusion resistance ($\eta_{\text{exo}} = 0.35$) and equal throughput ($0.640\text{ mol/s}$), the 5-node L-BFGS-B Optimal Temperature Profile establishes a strict single-pass net yield ceiling of ${{ otp.eta035.otp_net }}\%$. A properly optimized boiling-water CMR already achieves ${{ conventional_optimized.yield_net_COx }}\%$ net yield (${{ conventional_optimized.daily_meoh_ton }}\text{ t/d}$)—within ${{ cmr_opt_vs_otp_eta035_gap_pp }}\text{ pp}$ of the theoretical optimum—leaving negligible headroom for yield-driven claims of TCR superiority.
3. **First-Law Battery-Limit Accounting Overturns "Zero-Utility" Claims:** Separating heating duties ($\text{MW}_{\text{th}}$), cooling-water rejection ($\text{MW}_{\text{cw}}$), and electrical shaft work ($\text{MW}_e$) reveals that the TCR's *in situ* coupled wall heat (${{ tcr_nsga2_optimum.Q_wall_total_MW }}\text{ MW}_{\text{th}}$) approximately offsets the optimized CMR's exportable boiling-water steam credit (${{ conventional_optimized.cmr_steam_credit_MW }}\text{ MW}_{\text{th}}$). Unpinched, the NSGA-II TCR knee point incurs a net external heating penalty of ${{ tcr_vs_cmr_net_thermal_penalty_MW }}\text{ MW}_{\text{th}}$ from feed conditioning (${{ tcr_nsga2_optimum.total_feed_preheat_duty_MW }}\text{ MW}_{\text{th}}$) and benzene–cyclohexane extractive distillation (${{ tcr_nsga2_optimum.Q_reboiler_sep_MW }}\text{ MW}_{\text{th}}$). Even after FEHE pinch integration ($\Delta T_{\min} = 15\text{ K}$), the CMR becomes a net heat exporter (${{ ble.cmr_pinched_net_heating_MW }}\text{ MW}_{\text{th}}$) while the TCR retains ${{ ble.tcr_pinched_net_heating_MW }}\text{ MW}_{\text{th}}$ net external heating demand (${{ ble.delta_pinched_MW }}\text{ MW}_{\text{th}}$ penalty), alongside ${{ ble.psa_3stage_adiabatic_full_cofeed_MW }}\text{ MW}_e$ of adiabatic PSA work and ${{ knee_pt_min_kg }}\text{--}{{ knee_pt_max_kg }}\text{ kg}$ Pt inventory. TCR deployment must therefore be justified strictly by co-product arbitrage or dedicated LOHC dehydrogenation integration.
4. **Radial Centerline Safety & Shell Bed-Lifting Hydraulics:** Dynamic Bauer–Schlünder radial conductivity ($k_{er,\text{mean}} = {{ conventional_optimized.k_er_mean }}\text{ W/(m}\cdot\text{K)}$ in the optimized CMR; ${{ tcr_nsga2_optimum.k_er_mean }}\text{ W/(m}\cdot\text{K)}$ at the TCR knee point) keeps radial centerline temperature gradients modest ($\Delta T_{\text{radial}} = {{ cmr_opt_delta_T_radial_K }}\text{ K}$ and ${{ tcr_knee_delta_T_radial_K }}\text{ K}$), maintaining both optimized designs within the $535.0\text{ K}$ copper sintering threshold ($T_{\text{cl,max}} = {{ conventional_optimized.T_centerline_max }}\text{ K}$ in the optimized CMR and ${{ tcr_nsga2_optimum.T_centerline_max }}\text{ K}$ at the TCR knee point), whereas the unoptimized counter-current baseline (${{ countercurrent_baseline.T_centerline_max }}\text{ K}$) exceeds $535.0\text{ K}$. Simultaneously, hydraulic auditing against static bed weight ($P_{\text{bed}} = {{ tcr_nsga2_optimum.bed_weight_bar }}\text{ bar}$) yields $\mathcal{R}_{\text{lift}} = {{ tcr_nsga2_optimum.bed_lifting_ratio }}$ at bulk $\varepsilon = 0.40$ (${{ wc.bed_lifting_ratio_045_fixed_rho_b }}\text{--}{{ wc.bed_lifting_ratio_045_fixed_rho_p }}$ under wall-channeled $\varepsilon = 0.45$), exceeding the $0.85$ threshold and requiring mechanical hold-down grids or downward shell flow.
5. **Dual Real-Gas Peng–Robinson EOS Audit:** Evaluating both the optimized CMR and the TCR knee across equilibrium/hydrodynamic ($K_\phi + Z$: ${{ eos.cmr.kphi_z.diff_pp }}\text{ pp}$ and ${{ eos.tcr_knee.kphi_z.diff_pp }}\text{ pp}$) and full-fugacity ($f_i = \phi_i p_i$: ${{ eos.diff_pct_points }}\text{ pp}$ and ${{ eos.tcr_knee.full.diff_pp }}\text{ pp}$) PR-EOS formulations ($k_{ij} = {{ eos.kij }}$) demonstrates that full-fugacity relief of kinetic water inhibition shifts both reactors comparably without altering the CMR-vs-TCR parity.

---

## CRediT Authorship Contribution Statement

**Arash Farahani:** Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, Data curation, Writing – original draft, Writing – review & editing, Visualization.

## Declaration of Competing Interest

The author declares that he has no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.

## Funding

This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.

## Data and Code Availability

All simulation code, configuration files, automated verification tests, and generated numerical datasets supporting the findings of this study are openly available at https://github.com/arash-farahani81/reactor under the MIT License.

---

## 8. References

1. Vanden Bussche, K. M., & Froment, G. F. (1996). A steady-state kinetic model for synthesis of methanol and the water gas shift reaction on a commercial $\text{Cu/ZnO/Al}_2\text{O}_3$ catalyst. *Journal of Catalysis*, 161(1), 1–10.
2. Khademi, M. H., Setoodeh, P., Rahimpour, M. R., & Jahanmiri, A. (2009). Optimization of methanol synthesis and cyclohexane dehydrogenation in a thermally coupled reactor using differential evolution (DE) method. *International Journal of Hydrogen Energy*, 34(16), 6930–6944.
3. Graaf, G. H., Stamhuis, E. J., & Beenackers, A. A. C. M. (1988). Kinetics of low-pressure methanol synthesis. *Chemical Engineering Science*, 43(12), 3185–3195.
4. Itoh, N. (1987). A membrane reactor for dehydrogenation of cyclohexane. *AIChE Journal*, 33(9), 1576–1578.
5. Froment, G. F., Bischoff, K. B., & De Wilde, J. (2011). *Chemical Reactor Analysis and Design* (3rd ed.). John Wiley & Sons.
6. Peng, D.-Y., & Robinson, D. B. (1976). A new two-constant equation of state. *Industrial & Engineering Chemistry Fundamentals*, 15(1), 59–64.
7. Bauer, R., & Schlünder, E. U. (1978). Effective radial thermal conductivity of packings in gas flow. Part I & II. *International Chemical Engineering*, 18(1–2), 181–204.
8. Dixon, A. G. (1996). An improved equation for the overall heat transfer coefficient in packed beds. *Chemical Engineering and Processing: Process Intensification*, 35(4/5), 323–331.
9. Li, C.-H., & Finlayson, B. A. (1977). Heat transfer in packed beds—a reevaluation. *Chemical Engineering Science*, 32(9), 1055–1066.
10. Ergun, S. (1952). Fluid flow through packed columns. *Chemical Engineering Progress*, 48, 89–94.
11. Eisfeld, B., & Schnitzlein, K. (2001). The influence of confining walls on the pressure drop in packed beds. *Chemical Engineering Science*, 56(14), 4321–4329.
12. Deb, K., Pratap, A., Agarwal, S., & Meyarivan, T. (2002). A fast and elitist multiobjective genetic algorithm: NSGA-II. *IEEE Transactions on Evolutionary Computation*, 6(2), 182–197.
13. NIST Chemistry WebBook, NIST Standard Reference Database Number 69. National Institute of Standards and Technology, Gaithersburg, MD.
14. American Society of Mechanical Engineers (ASME). (2021). *Boiler and Pressure Vessel Code, Section VIII, Division 1 & Section II, Part D*.
15. Qin, J., Ye, Q., Xiong, X., & Li, N. (2013). Control of benzene–cyclohexane separation system via extractive distillation using sulfolane as entrainer. *Industrial & Engineering Chemistry Research*, 52(31), 10754–10766.
16. Sun, L., Wang, Q., Li, L., Zhai, J., & Liu, Y. (2014). Design and control of extractive dividing wall column for separating benzene/cyclohexane mixtures. *Industrial & Engineering Chemistry Research*, 53(19), 8120–8131.
17. Wassiljewa, A. (1904). Wärmeleitung in Gasgemischen. *Physikalische Zeitschrift*, 5, 737–742.
18. Mason, E. A., & Saxena, S. C. (1958). Approximate formula for the thermal conductivity of gas mixtures. *The Physics of Fluids*, 1(5), 361–369.
19. Van Heerden, C. (1953). Autothermic processes: Properties and reactor design. *Industrial & Engineering Chemistry*, 45(6), 1242–1247.
