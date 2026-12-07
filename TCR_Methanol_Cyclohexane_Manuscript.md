# A Critical Re-Assessment and Thermodynamic Ceiling Analysis of Thermally Coupled Methanol–Cyclohexane Reactors

**Arash Farahani**$^{a,*}$

$^a$ [Department of Chemical Engineering, University, City, Country]  
$^*$Corresponding author: [email@domain.com] | ORCID: [0000-0000-0000-0000]

**Keywords:** Thermally Coupled Reactor (TCR), Methanol Synthesis, Cyclohexane Dehydrogenation, Optimal Temperature Profile (OTP), Peng–Robinson EOS, Battery-Limit Energy Accounting, Bed-Lifting Hydraulics

---

## Highlights

- Khademi et al. Table 1/4 typos and +3.57 pp gross-yield offset are reconciled.
- Optimized CMR (31.27% net) matches 535 K OTP ceilings (31.09–31.52%).
- Counter-current TCR yields 0/17 feasible points; pinched TCR needs 37.45 MW.
- Upward shell flow exceeds 0.85 lifting limit (2.33 bulk, 1.27–1.38 wall).

---

## Abstract

Thermally coupled shell-and-tube reactors (TCRs) pairing exothermic methanol synthesis with endothermic cyclohexane dehydrogenation are evaluated against conventional boiling-water methanol reactors (CMRs) using a variable-property 1D pseudo-homogeneous model with dynamic Bauer–Schlünder radial conductivity and locked equal-throughput syngas feed ($0.640\text{ mol/s}$ per tube, $2962$ tubes, $\eta_{\text{exo}} = 0.35$). Forensic reconciliation of the Khademi et al. (2009) benchmark resolves two Table 1 kinetic misprints and a Table 4 equilibrium exponent error ($+3190\text{ K}$ vs. NIST-anchored $-24{,}704\text{ K}$), reproducing their CMR yield ($38.84\%$ gross) while exposing a $+3.57\text{ percentage-point}$ ($\text{pp}$) recycle-methanol offset in their gross-yield metric. A 5-node Optimal Temperature Profile (OTP) bounded at $535.0\text{ K}$ yields single-pass net $\text{CO}_x$ ceilings of $31.09\%$ (centerline-constrained) and $31.52\%$ (bulk-constrained), whereas an equal-throughput optimized CMR achieves $31.27\%$ ($0.25\text{ pp}$ below bulk OTP) and the $80\times 60$ NSGA-II co-current TCR knee reaches $30.68\%$ while counter-current operation gives $0/17$ feasible points ($\min T_{\text{rad,max}} = 549.39\text{ K}$). Centerline-constrained Peng–Robinson EOS audits confirm parallel parity between CMR ($33.55\%$) and TCR knee ($33.31\%$). Under pinch integration ($\Delta T_{\min} = 15\text{ K}$), the CMR exports heat ($-5.02\text{ MW}_{\text{th}}$), whereas the TCR requires $37.45\text{ MW}_{\text{th}}$ external heating, $0.89\text{--}1.06\text{ MW}_e$ PSA work, $84.4\text{--}281.5\text{ kg}$ Pt, and bed hold-down grids ($\mathcal{R}_{\text{lift}} = 2.33$ bulk; $1.38$ wall-channeled).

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
| $C_p^{\text{dep}}$ | Peng–Robinson mixture heat-capacity departure | $\text{J}/(\text{mol}\cdot\text{K})$ |
| $C_{p,i}$ | Ideal-gas molar heat capacity of species $i$ | $\text{J}/(\text{mol}\cdot\text{K})$ |
| $C_{\text{react}}$ | Gas-phase reactant molar concentration for Thiele evaluation | $\text{mol}/\text{m}^3$ |
| $\dot{C}$ | Stream thermal capacity flow rate ($F C_p$) | $\text{W}/\text{K}$ |
| $D$ | Characteristic packed-bed channel or tube diameter | $\text{m}$ |
| $D_{\text{eff}}$ | Effective intrapellet molecular/Knudsen diffusivity | $\text{m}^2/\text{s}$ |
| $D_{h,\text{ann}}$ | Annular gap characteristic diameter ($D_{\text{shell,eff}} - D_{\text{out}}$) for dispersion | $\text{m}$ |
| $D_{h,\text{shell}}$ | Shell-side Ergun momentum hydraulic diameter ($4 A_{\text{shell}} / (\pi D_{\text{out}})$) | $\text{m}$ |
| $D_{\text{in}}, D_{\text{out}}$ | Inner and outer catalyst tube diameters | $\text{m}$ |
| $D_{\text{shell,eff}}$ | Equivalent shell unit-cell diameter | $\text{m}$ |
| $d_p$ | Catalyst pellet diameter | $\text{m}$ |
| $F_i$ | Molar flow rate of species $i$ per tube | $\text{mol}/\text{s}$ |
| $f_i$ | Component fugacity of species $i$ | $\text{bar}$ |
| $g$ | Standard gravitational acceleration ($9.80665$) | $\text{m}/\text{s}^2$ |
| $H^{\text{dep}}, \bar{H}_i^{\text{dep}}$ | Peng–Robinson mixture and partial molar departure enthalpies | $\text{J}/\text{mol}$ |
| $h_{\text{cool}}$ | Boiling-water jacket film heat transfer coefficient | $\text{W}/(\text{m}^2\cdot\text{K})$ |
| $h_{i,\text{eff}}, h_{o,\text{eff}}$ | Effective tube-side and shell-side heat transfer coefficients | $\text{W}/(\text{m}^2\cdot\text{K})$ |
| $h_w$ | Wall film heat transfer coefficient | $\text{W}/(\text{m}^2\cdot\text{K})$ |
| $K_1$ | Eisfeld–Schnitzlein Ergun viscous coefficient ($154$) | — |
| $K_{\text{ad},m}$ | Adsorption equilibrium constant for surface species $m$ | $\text{bar}^{-n}$ |
| $K_B(T)$ | Benzene adsorption equilibrium constant in Itoh rate law | $\text{Pa}^2$ or $\text{bar}^2$ |
| $K_{\text{eq}}, K_p$ | Thermodynamic equilibrium constants | $\text{bar}^{\Delta\nu}$ or $\text{Pa}^3$ |
| $K_w$ | Tube-wall thermal conductivity | $\text{W}/(\text{m}\cdot\text{K})$ |
| $K_\phi$ | Equilibrium fugacity coefficient quotient | — |
| $k(T)$ | Cyclohexane dehydrogenation kinetic rate constant | $\text{mol}/(\text{kg}_{\text{cat}}\cdot\text{s}\cdot\text{Pa})$ |
| $k_1', k_5'$ | Vanden Bussche–Froment RWGS and methanol kinetic rate constants | $\text{mol}/(\text{kg}_{\text{cat}}\cdot\text{s}\cdot\text{bar}^n)$ |
| $k_{er}, k_{er}^0$ | Effective and stagnant packed-bed radial thermal conductivities | $\text{W}/(\text{m}\cdot\text{K})$ |
| $k_g, k_i, k_{\text{mix}}$ | Gas-phase, pure-species $i$, and mixture thermal conductivities | $\text{W}/(\text{m}\cdot\text{K})$ |
| $k_{ij}$ | Peng–Robinson binary interaction parameter | — |
| $L$ | Catalytic reactor length | $\text{m}$ |
| $L_{\text{eff,ann}}$ | Analytical one-sided heated cylindrical-annulus conduction length | $\text{m}$ |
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
| $q'_{\text{wall}}(z)$ | Local signed linear wall heat transfer rate ($U(z) a_H (T_{\text{tube}} - T_{\text{shell}})$) | $\text{W}/\text{m}$ |
| $q''(z)$ | Local radial wall heat flux ($q'_{\text{wall}}(z) / a_H$) | $\text{W}/\text{m}^2$ |
| $q_v(z)$ | Signed volumetric radial heat transfer rate ($\lvert q'_{\text{wall}}(z) \rvert / A_{\text{tube}}$ or $q'_{\text{wall}}(z) / A_{\text{tube}}$) | $\text{W}/\text{m}^3$ |
| $R$ | Universal gas constant ($8.31446$) | $\text{J}/(\text{mol}\cdot\text{K})$ |
| $R_{\text{in}}, R_o, R_e$ | Inner tube radius, outer tube radius, and equivalent shell outer radius | $\text{m}$ |
| $R_p$ | Spherical catalyst pellet radius ($d_p / 2$) | $\text{m}$ |
| $Re_p$ | Particle Reynolds number ($\rho_g u_s d_p / \mu$) | — |
| $\mathcal{R}_{\text{lift}}$ | Dimensionless upward-flow bed-lifting ratio ($\Delta P_{\text{shell}} / P_{\text{bed}}$) | — |
| $r_1, r_2, r_3$ | Graaf kinetic rates for CO hydrogenation, RWGS, and $\text{CO}_2$ hydrogenation | $\text{mol}/(\text{kg}_{\text{cat}}\cdot\text{s})$ |
| $r_j, r_{\text{vol}}$ | Mass-specific and pellet-volume-specific reaction rates | $\text{mol}/(\text{kg}_{\text{cat}}\cdot\text{s})$, $\text{mol}/(\text{m}^3\cdot\text{s})$ |
| $S_{\text{allow}}$ | ASME allowable stress at design temperature | $\text{MPa}$ |
| $S_{298}^\circ$ | Standard molar entropy at $298.15\text{ K}$ | $\text{J}/(\text{mol}\cdot\text{K})$ |
| $T, T_{\text{mean}}$ | Cross-sectional bulk gas/catalyst temperature | $\text{K}$ |
| $T_{\text{bp}}, T_{\text{dew}}$ | Shell feed mixture bubble-point and dew-point temperatures | $\text{K}$ |
| $T_{\text{cl}}, T_{\text{rad,max}}$ | Radial centerline temperature and peak radial catalyst temperature | $\text{K}$ |
| $U, \bar{U}$ | Local and axially averaged overall heat transfer coefficients | $\text{W}/(\text{m}^2\cdot\text{K})$ |
| $u_s$ | Superficial gas velocity | $\text{m}/\text{s}$ |
| $X_{\text{CH}}, X_{\text{CO}_2}$ | Single-pass cyclohexane and carbon dioxide conversions | $\%$ |
| $y_i$ | Gas-phase mole fraction of species $i$ | — |
| $Z$ | Peng–Robinson mixture compressibility factor | — |
| $z$ | Axial coordinate along reactor length | $\text{m}$ |

### Greek Symbols
| Symbol | Description | SI / Reported Unit |
| :--- | :--- | :--- |
| $\alpha$ | Picard fixed-point under-relaxation factor | — |
| $\Delta H_r^\circ$ | Standard enthalpy of reaction | $\text{J}/\text{mol}$ or $\text{kJ}/\text{mol}$ |
| $\Delta H_{\text{vap}}$ | Enthalpy of vaporization | $\text{kJ}/\text{mol}$ |
| $\Delta P$ | Packed-bed frictional pressure drop | $\text{bar}$ |
| $\Delta P_{\max}$ | Maximum tube-to-shell wall differential pressure ($\sigma_\theta$ basis) | $\text{MPa}$ |
| $\Delta S_{r,298}^\circ$ | Standard entropy of reaction at $298.15\text{ K}$ | $\text{J}/(\text{mol}\cdot\text{K})$ |
| $\Delta T_{\min}$ | Minimum pinch temperature approach | $\text{K}$ |
| $\Delta T_{\text{radial}}$ | Centerline-to-bulk radial temperature difference ($T_{\text{cl}} - T_{\text{mean}}$) | $\text{K}$ |
| $\varepsilon$ | Packed-bed void fraction | — |
| $\eta_{\text{exo}}, \eta_{\text{endo}}$ | Exothermic and endothermic pellet effectiveness factors | — |
| $\eta_{\text{isen}}, \eta_{\text{iso}}$ | Adiabatic isentropic and isothermal compressor efficiencies | — |
| $\gamma$ | Ideal-gas heat capacity ratio ($C_p / C_v$) or annulus radius ratio ($R_e / R_o$) | — |
| $\mu, \mu_i$ | Gas mixture and pure-species dynamic viscosities | $\text{Pa}\cdot\text{s}$ |
| $\nu_{i,j}$ | Stoichiometric coefficient of species $i$ in reaction $j$ | — |
| $\rho_b, \rho_p$ | Catalyst bed bulk density and skeletal pellet density | $\text{kg}/\text{m}^3$ |
| $\rho_g$ | Gas mixture mass density | $\text{kg}/\text{m}^3$ |
| $\sigma_\theta$ | Inner tube-wall circumferential Lamé hoop stress | $\text{MPa}$ |
| $\Phi$ | Generalized spherical Thiele modulus | — |
| $\Phi_{ij}$ | Wassiljewa–Mason–Saxena / Wilke binary interaction parameter | — |
| $\phi_i$ | Peng–Robinson fugacity coefficient of species $i$ | — |

### Subscripts, Superscripts, and Abbreviations
- **Subscripts/Superscripts:** $0$ (inlet), $\text{B}$ (benzene), $\text{bed}$ (catalyst bed), $\text{CH}$ (cyclohexane), $\text{cl}$ (centerline), $\text{cool}$ (coolant), $\text{cw}$ (cooling water), $\text{dep}$ (Peng–Robinson departure property), $e$ (electrical work), $\text{eff}$ (effective), $\text{endo}$ (endothermic shell), $\text{eq}$ (equilibrium), $\text{exo}$ (exothermic tube), $g$ (gas phase), $\text{in}$ (inner/inlet), $\text{iso}$ (isothermal), $\max$ (maximum), $\text{MeOH}$ (methanol), $\min$ (minimum), $\text{net}$ (net carbon-oxide basis), $\text{out}$ (outer/outlet), $p$ (pellet), $r$ (reaction), $\text{rad}$ (radial), $\text{RWGS}$ (reverse water-gas shift), $s$ (superficial), $\text{shell}$ (annular shell), $\text{th}$ (thermal heating grade), $\text{tube}$ (inner tube), $w$ (wall).
- **Abbreviations:** ASME (American Society of Mechanical Engineers), BVP (Boundary-Value Problem), CMR (Conventional Methanol Reactor), DGM (Dusty Gas Model), EOS (Equation of State), FEHE (Feed–Effluent Heat Exchanger), IAPWS (International Association for the Properties of Water and Steam), LOHC (Liquid Organic Hydrogen Carrier), MP (Medium Pressure), NIST (National Institute of Standards and Technology), NSGA-II (Nondominated Sorting Genetic Algorithm II), OTCR (Optimized Thermally Coupled Reactor), OTP (Optimal Temperature Profile), PR (Peng–Robinson), PSA (Pressure Swing Adsorption), PTA (Problem Table Algorithm), RWGS (Reverse Water-Gas Shift), TCR (Thermally Coupled Reactor), VBF (Vanden Bussche and Froment), VLE (Vapor–Liquid Equilibrium).

---

## 1. Introduction & Critical Motivation

### 1.1 Industrial Methanol Synthesis and the Thermal Coupling Hypothesis
Commercial methanol synthesis converts pressurized synthesis gas ($\text{H}_2/\text{CO}/\text{CO}_2$, $50\text{--}100\text{ bar}$, $480\text{--}540\text{ K}$) over $\text{Cu/ZnO/Al}_2\text{O}_3$ catalysts via exothermic hydrogenation reactions coupled with the endothermic reverse water-gas shift (RWGS) reaction [1,2]. Because copper crystallites sinter rapidly above $535\text{--}550\text{ K}$ while equilibrium conversion deteriorates monotonically with rising temperature, industrial Lurgi-type reactors pack catalyst inside narrow tubes ($D_{\text{in}} = 0.038\text{ m}$) surrounded by boiling water [3,4]. Crucially, that boiling-water jacket is not merely a waste-heat sink: it recovers the enthalpy of reaction as exportable medium-pressure steam ($20\text{--}40\text{ bar}$), offsetting upstream compression and distillation energy demands.

Thermally coupled reactors (TCRs) replace the boiling-water jacket with a second catalytic bed in the shell carrying an endothermic reaction—most prominently cyclohexane dehydrogenation ($\text{C}_6\text{H}_{12} \rightleftharpoons \text{C}_6\text{H}_6 + 3\text{H}_2$, $\Delta H_{298}^\circ = +206.07\text{ kJ/mol}$ [5]) over $\text{Pt/Al}_2\text{O}_3$, proposed for liquid organic hydrogen carrier (LOHC) release and chemical co-production [3,6]. Prior optimization studies frequently claim significant methanol yield improvements alongside "zero cooling utility" operation [3]. However, a rigorous engineering appraisal reveals five critical blind spots in earlier literature:

1. **Unverified Literature Kinetics & Equilibrium Typos:** Published TCR benchmark papers [3] contain severe typographical errors in printed kinetic activation energies, pre-exponential factors, and endothermic equilibrium correlations, as well as a gross yield metric that folds inlet recycle methanol into reported conversion yields.
2. **Absence of a Thermodynamic Ceiling Benchmark:** Comparing a tuned TCR against an *unoptimized* baseline CMR conflates thermal coupling benefits with simple inlet-temperature optimization. Without computing the theoretical Optimal Temperature Profile (OTP) ceiling under identical kinetic and thermal sintering bounds (both bulk- and centerline-constrained), the true thermodynamic headroom available to any thermal-management scheme remains obscured.
3. **Incomplete Battery-Limit Energy Accounting:** Treating boiling-water heat removal in a CMR as a pure utility penalty ignores its valuable steam-generation credit, while treating TCR reaction-zone heat integration as "free" ignores cyclohexane vaporization/preheating, low single-pass conversion, and the energy-intensive extractive distillation required to break the benzene–cyclohexane azeotrope ($\Delta T_{\text{bp}} = 0.6\text{ K}$) [7,8].
4. **Inconsistent Radial Conductivity & Ignored Shell Bed-Lifting Hydraulics:** Fixed-bed thermal analyses that apply artificially low static radial conductivities ($k_{er}$) misstate centerline sintering margins [9,10], while shell-side packed beds subjected to high Ergun pressure drops [11,12] in upward-flow configurations face fluidization and bed-lifting risks unless audited against catalyst bed weight ($\Delta P_{\text{shell}} / P_{\text{bed}}$).
5. **Mischaracterized High-Pressure Real-Gas Effects:** At $77\text{ bar}$, polar $\text{CH}_3\text{OH}$ and $\text{H}_2\text{O}$ exhibit sub-unity fugacity coefficients under the Peng–Robinson equation of state [13]. Evaluating real-gas thermodynamics solely via equilibrium ratios omits the competing kinetic substitution into Langmuir–Hinshelwood adsorption denominators, real-gas departure enthalpies in the energy balance, and re-optimization back onto the $535.0\text{ K}$ thermal boundary.

### 1.2 Scope and Contributions of This Study
This work resolves each of these five gaps within a unified multiphysics simulation framework with verified mass/enthalpy conservation and thermodynamic derivatives:
- **(a) Khademi et al. [3] Forensic Audit:** Exact reproduction using the published shell geometry ($D_{\text{shell}} = 0.060\text{ m}$, $A_{\text{shell}} = 1.44199 \times 10^{-3}\text{ m}^2$, $\varepsilon_{\text{shell}} = 0.39$), reconciliation of printed kinetic and equilibrium typographical errors, exact 3-to-2 Graaf et al. [2] stoichiometric projection, authentic Graaf Thiele effectiveness evaluation, and transparent dual reporting of gross versus net $\text{CO}_x$ methanol yields.
- **(b) Optimal Temperature Profile (OTP) Ceiling Analysis:** 5-node L-BFGS-B optimal temperature trajectories (both bulk-constrained and radial-centerline-constrained $T_{\text{rad,max}} \le 535.0\text{ K}$) and high-resolution isothermal reactor ceilings at $\eta_{\text{exo}} = 0.35$ and $\eta_{\text{exo}} = 1.0$, proving that an equal-throughput optimized CMR already operates at the theoretical kinetic-thermodynamic ceiling.
- **(c) Fair Battery-Limit Energy & PTA Pinch Accounting:** Rigorous Problem Table Algorithm (PTA) feed–effluent heat-exchanger (FEHE, $\Delta T_{\min} = 15\text{ K}$) pinch integration [14] comparing CMR steam-generation thermal credit against TCR feed conditioning, extractive distillation reboiler duty [7,8], flash vapor–liquid equilibrium (VLE) slip, pinched cooling duties, and hydrogen pressure swing adsorption (PSA) compression work.
- **(d) Unified Dynamic Radial Conduction & Shell Hydraulic Stability:** Implementation of dynamic Bauer–Schlünder $k_{er}(z)$ [9] (using exact annular gap dispersion $D_{h,\text{ann}} = 16.0\text{ mm}$) and Dixon [10] / analytical annular radial resistance alongside upward-flow bed-lifting ratios ($\Delta P_{\text{shell}} / P_{\text{bed}}$) and fixed-$\rho_p$ wall-channeling sensitivity checks.
- **(e) Dual Real-Gas Peng–Robinson EOS Audit:** Quantitative comparison of ideal-gas kinetics, equilibrium/compressibility ($K_\phi + Z$), full-fugacity ($f_i = \phi_i p_i$) fixed-point, and centerline-constrained ($T_{\text{rad,max}} \le 535.0\text{ K}$) PR-EOS re-optimization [13] with full mixture departure enthalpy, heat capacity, and isothermal pressure-work balances across both CMR and the NSGA-II TCR knee point.

---

## 2. Mathematical Modeling & Physical Formulations

### 2.1 Reactor Geometry, Catalyst Beds, and Feed Specifications
The industrial benchmark basis follows a commercial multi-tubular shell-and-tube Lurgi methanol converter scale ($N_{\text{tubes}} = 2962$ tubes, industrial bundle-scaling basis), with single-tube dimensions from Khademi et al. [3], Table 7 ($L = 7.022\text{ m}$, $D_{\text{in}} = 0.038\text{ m}$, $D_{\text{out}} = 0.042\text{ m}$, ASME SA-213 T22 [$2.25\text{Cr--}1\text{Mo}$ alloy steel] [15] tube wall with benchmark $K_w = 48.0\text{ W/(m}\cdot\text{K)}$ [3]). For the production unit-cell model, $D_{\text{shell,eff}} = 0.058\text{ m}$ serves as the authoritative geometry parameter, uniquely determining the triangular pitch $p_t = D_{\text{shell,eff}} / \sqrt{2\sqrt{3}/\pi} = 0.055234\text{ m}$ ($p_t / D_{\text{out}} = 1.315$) and single-source shell flow area $A_{\text{shell}} = \frac{\pi}{4}(D_{\text{shell,eff}}^2 - D_{\text{out}}^2) = 1.2566 \times 10^{-3}\text{ m}^2$. For exact literature benchmarking against Khademi et al. [3], Tables 7–8, the benchmark configuration overrides shell geometry to their published $D_{\text{shell}} = 0.060\text{ m}$ ($A_{\text{shell}} = 1.44199 \times 10^{-3}\text{ m}^2$) and $\varepsilon_{\text{shell}} = 0.39$. **Table 1** summarizes all geometric, catalyst-bed, and feed parameters.

**Table 1.** Reactor geometry, catalyst bed properties, and inlet feed specifications for production and benchmark simulations.

| Parameter | Exothermic Tube ($\text{Cu/ZnO/Al}_2\text{O}_3$) | Endothermic Shell ($\text{Pt/Al}_2\text{O}_3$) | Source / Notes |
| :--- | :--- | :--- | :--- |
| **Reactor Length $L$** | $7.022\text{ m}$ | $7.022\text{ m}$ | Khademi et al. [3], Table 7 |
| **Flow Diameters** | $D_{\text{in}} = 0.038\text{ m}$, $D_{\text{out}} = 0.042\text{ m}$ | $D_{\text{shell,eff}} = 0.058\text{ m}$ ($0.060\text{ m}$ bench.) | Authoritative unit-cell ($p_t = 0.055234\text{ m}$) / [3] |
| **Catalyst Pellet Diameter $d_p$** | $5.47 \times 10^{-3}\text{ m}$ | $3.55 \times 10^{-3}\text{ m}$ | Khademi et al. [3], Tables 7–8 |
| **Catalyst Bulk Density $\rho_b$** | $1140.0\text{ kg/m}^3$ | $1077.0\text{ kg/m}^3$ | Tube: [3]; Shell: assumed industrial $\text{Pt/Al}_2\text{O}_3$ bed |
| **Bed Void Fraction $\varepsilon$** | $0.39$ | $0.40$ ($0.39$ bench.) | [3], Tables 7–8; Prod. unit cell |
| **Baseline Effectiveness $\eta$** | $0.35$ (commercial lumped); $1.0$ (Graaf bench.) | $1.0$ | Commercial pellet baseline [4]; swept $\eta_{\text{exo}}$ |
| **Inlet Pressure $P_0$** | $76.98\text{ bar}$ | $2.50\text{ bar}$ prod. ($1.013\text{ bar}$ bench.) | Pressurized shell avoids vacuum |
| **Inlet Flow Rate $F_0$ (per tube)** | $0.640\text{ mol/s}$ (strictly locked) | $0.040\text{ mol/s}$ prod. ($0.111\text{ mol/s}$ bench.) | Equal-throughput basis |
| **Feed Composition (mol frac.)** | $\text{H}_2: 0.6590$, $\text{CO}_2: 0.0940$, $\text{CO}: 0.0460$, $\text{CH}_3\text{OH}: 0.0050$, $\text{H}_2\text{O}: 0.0004$, $\text{CH}_4: 0.1026$, $\text{N}_2: 0.0930$ | Prod.: $95\%\text{ C}_6\text{H}_{12} / 5\%\text{ H}_2$; Bench.: $10\%\text{ C}_6\text{H}_{12} / 90\%\text{ Ar}$ | [3], Table 7; $5\%\text{ H}_2$ co-feed industrial coking practice |

#### Mechanical Tube-Wall Integrity (ASME Section VIII / Section II Part D & IAPWS-95)
Using the thick-wall Lamé equation at the inner tube wall ($\Delta P_{\max} = P_{\text{tube},\max} - P_{\text{shell},\min}$ in $\text{MPa}$, $D_{\text{in}} = 0.038\text{ m}$, $D_{\text{out}} = 0.042\text{ m}$, Lamé factor $(D_{\text{out}}^2 + D_{\text{in}}^2)/(D_{\text{out}}^2 - D_{\text{in}}^2) = 10.025$):
$$\sigma_\theta = \Delta P_{\max} \left(\frac{D_{\text{out}}^2 + D_{\text{in}}^2}{D_{\text{out}}^2 - D_{\text{in}}^2}\right) \tag{1}$$
At the NSGA-II TCR knee point, Eq. (1) gives $\sigma_\theta = 75.5\text{ MPa}$. Against the ASME BPVC Section II Part D Table 1A allowable stress [15] for ASME SA-213 T22 ($2.25\text{Cr--}1\text{Mo}$) at $533\text{ K}$ ($500^\circ\text{F}$, $S_{\text{allow}} = 123.0\text{ MPa}$ [$17.9\text{ ksi}$]), this corresponds to an allowable-stress design margin $S_{\text{allow}} / \sigma_\theta = 1.63 \ge 1.0$ (distinct from material yield safety factor $S_y / \sigma_\theta$, as $S_{\text{allow}}$ already embeds ASME design factors). For the optimized CMR, evaluating the IAPWS-95 saturation vapor pressure of the boiling-water jacket [16] at $T_{\text{coolant}} = 523.5\text{ K}$ gives $P_{\text{sat}} = 40.00\text{ bar}$, which reduces the normal operating wall differential stress to $\sigma_{\theta,\text{op}} = 37.08\text{ MPa}$ (margin $3.32$), whereas a hypothetical upset/depressurized atmospheric-jacket scenario ($1.013\text{ bar}$) yields $\sigma_{\theta,\text{upset}} = 76.16\text{ MPa}$ (margin $1.62$)—both well within ASME limits.

### 2.2 Unified Dynamic Radial Conductivity, Wall Heat Transfer, and Shell Hydraulics

#### Dynamic Bauer–Schlünder Effective Radial Conductivity ($k_{er}$) & Signed Radial Peak Screening
In packed-bed methanol tubes with low tube-to-pellet aspect ratio ($D_{\text{in}}/d_p = 6.95$), radial heat dispersion is dominated by convective mixing at high superficial mass flux ($Re_p \approx 1916$). Rather than assuming an artificially static low radial conductivity, the model evaluates effective radial thermal conductivity dynamically along both beds using the unified Bauer–Schlünder correlation [9]:
$$k_{er}(z) = k_{er}^0 + \frac{Re_p(z)\, Pr(z)}{Pe_{hr}}\, k_g(z), \qquad Pe_{hr} = 8.0 \left[2 - \left(1 - \frac{2 d_p}{D}\right)^2\right] \tag{2}$$
Evaluating $Pe_{hr}$ dynamically from characteristic bed geometry via Eq. (2) gives $Pe_{hr} = 11.9432$ for the tube ($d_p = 5.47\text{ mm}$, $D = D_{\text{in}} = 38.0\text{ mm}$) and $Pe_{hr} = 13.5247$ for the annular shell using the exact annular gap width $D = D_{h,\text{ann}} = D_{\text{shell,eff}} - D_{\text{out}} = 16.0\text{ mm}$, where $k_{er}^0$ is the stagnant packed-bed conductivity and $k_g(z)$ is the local gas thermal conductivity. Using this unified dynamic $k_{er}(z)$ and the **signed** local wall heat transfer rate $q'_{\text{wall}}(z) = U(z) a_H (T_{\text{mean}}(z) - T_{\text{shell}}(z))$ ($\text{W/m}$), the parabolic radial temperature distribution across $r \in [0, R_{\text{in}}]$ evaluates both the centerline and inner-wall temperatures via $q_v(z) = q'_{\text{wall}}(z) / A_{\text{tube}}$:
$$T_{\text{cl}}(z) = T_{\text{mean}}(z) + \frac{q_v(z)\, R_{\text{in}}^2}{8\, k_{er}(z)}, \qquad T_{\text{wall,in}}(z) = T_{\text{mean}}(z) - \frac{q_v(z)\, R_{\text{in}}^2}{8\, k_{er}(z)}, \qquad T_{\text{rad,max}} = \max_{z \in [0, L]} \max\!\big(T_{\text{cl}}(z),\, T_{\text{wall,in}}(z)\big) \tag{3}$$
Equation (3) preserves the exact sign of radial heat flow (when cooling dominates, $q_v > 0 \Rightarrow T_{\text{cl}} > T_{\text{mean}}$; when localized endothermic shell heating occurs near an entrance, $q_v < 0 \Rightarrow T_{\text{wall,in}} > T_{\text{cl}}$). Across the equal-throughput production regimes, dynamic convective dispersion produces $k_{er,\text{mean}} = 8.57\text{ W/(m}\cdot\text{K)}$ at the TCR knee point and $8.56\text{ W/(m}\cdot\text{K)}$ in the optimized CMR. Radial centerline differences from Eq. (3) remain small ($\Delta T_{\text{radial}} = 3.07\text{ K}$ in the optimized CMR, $T_{\text{cl,max}} = 535.0\text{ K}$; $\Delta T_{\text{radial}} = 1.47\text{ K}$ at the TCR knee point, $T_{\text{cl,max}} = 530.1\text{ K}$), whereas the unoptimized counter-current baseline ($552.8\text{ K}$) breaches the sintering threshold. We explicitly qualify $T_{\text{rad,max}} \le 535.0\text{ K}$ in Eq. (3) as a **1D parabolic continuum screening bound**; external gas–solid film temperature jumps, intrapellet radial gradients, and 2D multi-tube flow maldistribution are outside the 1D pseudo-homogeneous scope.

#### Shell-Side Wassiljewa–Mason–Saxena Conductivity, Wilke Viscosity & Overall Heat Transfer Coefficient $U(z)$
On the endothermic shell side, local gas mixture thermal conductivity $k_{g,\text{endo}}(T, \mathbf{y})$ and dynamic viscosity $\mu_{\text{endo}}(T, \mathbf{y})$ ($1.1\text{--}1.2 \times 10^{-5}\text{ Pa}\cdot\text{s}$ across the reactive zone) are evaluated continuously as functions of local temperature and composition via the Wassiljewa [17] equation with Mason–Saxena [18] interaction parameters alongside the Wilke [19] mixture viscosity mixing rule:
$$k_{\text{mix}} = \sum_i \frac{y_i k_i}{\sum_j y_j \Phi_{ij}}, \qquad \mu_{\text{mix}} = \sum_i \frac{y_i \mu_i}{\sum_j y_j \Phi_{ij}}, \qquad \Phi_{ij} = \frac{\left[1 + (\mu_i / \mu_j)^{1/2} (M_{w,j} / M_{w,i})^{1/4}\right]^2}{\left[8(1 + M_{w,i} / M_{w,j})\right]^{1/2}} \tag{4}$$
whereas the high-pressure $\text{H}_2$-rich tube syngas uses constant effective mixture transport properties ($k_{g,\text{exo}} = 0.12\text{ W/(m}\cdot\text{K)}$, $\mu_{\text{exo}} = 1.8 \times 10^{-5}\text{ Pa}\cdot\text{s}$). On the shell side, Eq. (4) captures how hydrogen generation progressively enriches low-conductivity cyclohexane vapor ($k_g \approx 0.0245\text{ W/(m}\cdot\text{K)}$) with high-conductivity $\text{H}_2$ ($k_g \approx 0.2580\text{ W/(m}\cdot\text{K)}$), elevating the local heat transfer coefficient downstream. Tube-side heat transfer follows authentic Li and Finlayson [20] wall film ($Nu_{w,i} = 0.17 Re_p^{0.79}$) paired with Dixon [10] Biot-dependent radial conduction ($Bi_i = h_{w,i} (D_{\text{in}}/2) / k_{er,\text{exo}}$), while shell-side heat transfer pairs the empirical annular wall Nusselt correlation $Nu_{w,o} = 0.20 Re_p^{0.75} Pr^{1/3}$ with the analytical one-sided heated cylindrical-annulus radial conduction length $L_{\text{eff,ann}} = L_{\text{eff},0}\,[1 + 0.10\, Bi_{\text{ann}} / (Bi_{\text{ann}} + 2)]$ ($L_{\text{eff},0} = 2.64\text{ mm}$ at $Bi_{\text{ann}} \to 0$, giving $L_{\text{eff,ann}} \approx 2.74\text{ mm}$ across $Bi_{\text{ann}} = 1.18\text{--}1.41$):
$$\frac{1}{h_{i,\text{eff}}} = \frac{d_{p,\text{exo}}}{Nu_{w,i}\, k_{g,\text{exo}}} + \frac{D_{\text{in}}}{6\,\frac{Bi_i + 4}{Bi_i + 3}\, k_{er,\text{exo}}}, \qquad \frac{1}{h_{o,\text{eff}}} = \frac{d_{p,\text{endo}}}{Nu_{w,o}\, k_{g,\text{endo}}} + \frac{L_{\text{eff,ann}}}{k_{er,\text{endo}}} \tag{5}$$
Substituting Eq. (5) gives the local overall heat transfer coefficient referenced to the tube inner area ($a_H = \pi D_{\text{in}}$):
$$\frac{1}{U(z)} = \frac{1}{h_{i,\text{eff}}(z)} + \frac{D_{\text{in}}}{2 K_w} \ln\!\left(\frac{D_{\text{out}}}{D_{\text{in}}}\right) + \frac{D_{\text{in}}}{D_{\text{out}}\, h_{o,\text{eff}}(z)} \tag{6}$$
For the conventional boiling-water reactor (CMR), the shell resistance in Eq. (6) is replaced by the boiling-water film coefficient $h_{\text{cool}} = 6000\text{ W/(m}^2\cdot\text{K)}$.

#### Shell-Side Upward-Flow Bed-Lifting Hydraulic Audit
Packed-bed pressure drop is governed by the Ergun [11] equation with authentic Eisfeld and Schnitzlein [12] wall-effect corrections ($K_1 = 154$, $A_w = 1 + 2/[3(D_h/d_p)(1-\varepsilon)]$, $B_w = [1.15(d_p/D_h)^2 + 0.87]^2$) using tube $D_h = D_{\text{in}}$ and shell momentum hydraulic diameter $D_{h,\text{shell}} = 4 A_{\text{shell}} / (\pi D_{\text{out}}) = 38.10\text{ mm}$ (matching wetted-perimeter momentum friction, distinct from annular thermal dispersion gap $D_{h,\text{ann}} = 16.0\text{ mm}$):
$$\frac{dP}{dz} = -\left[\frac{154 A_w^2\, \mu\, (1-\varepsilon)^2}{\varepsilon^3 d_p^2} u_s + \frac{(A_w / B_w)\, (1-\varepsilon)}{\varepsilon^3 d_p} \rho_g u_s^2\right] \tag{7}$$
In counter-current or vertical upflow shell arrangements, excessive frictional pressure drop from Eq. (7) across the annular $\text{Pt/Al}_2\text{O}_3$ bed can exceed the gravitational weight per unit area of the catalyst column, causing bed lifting, channeling, and attrition. The static bed weight pressure is:
$$P_{\text{bed}} = \rho_{b,\text{endo}}\, g\, L = 1077.0 \times 9.80665 \times 7.022 \times 10^{-5} = 0.742\text{ bar} \tag{8}$$
We define the dimensionless **bed-lifting ratio** as:
$$\mathcal{R}_{\text{lift}} \equiv \frac{\Delta P_{\text{shell}}}{P_{\text{bed}}} \tag{9}$$
Whenever $\mathcal{R}_{\text{lift}} \ge 0.85$ (applying a standard $15\%$ fluidization safety margin), upward shell flow is hydraulically unstable without mechanical restraint and is flagged as requiring a top **catalyst hold-down grid** (or downflow shell orientation).

### 2.3 Thermodynamically Consistent Reaction Kinetics, Thiele Diagnostics & Real-Gas Fugacities

#### Production Exothermic Kinetics: Vanden Bussche & Froment [1]
Production simulations employ the two-independent-reaction Vanden Bussche and Froment (VBF) [1] mechanism over commercial $\text{Cu/ZnO/Al}_2\text{O}_3$:
$$\text{(R1) }\ \text{CO}_2 + 3\text{H}_2 \rightleftharpoons \text{CH}_3\text{OH} + \text{H}_2\text{O}, \qquad \Delta H_{298}^\circ = -48.98\text{ kJ/mol} \tag{10}$$
$$\text{(R2) }\ \text{CO}_2 + \text{H}_2 \rightleftharpoons \text{CO} + \text{H}_2\text{O}, \qquad \Delta H_{298}^\circ = +41.16\text{ kJ/mol} \tag{11}$$
Primary production and optimization simulations evaluate VBF kinetics on ideal-gas partial pressures ($f_i = p_i = y_i P$, matching the original VBF parameterization [1]), while Section 5.4 audits Peng–Robinson [13] ($k_{ij} = 0.0$) equilibrium/hydrodynamic ($K_\phi + Z$ only), full-fugacity ($f_i = \phi_i p_i$), and centerline-constrained re-optimized formulations:
$$r_{\text{MeOH}} = \eta_{\text{exo}} \frac{k_5'\, f_{\text{CO}_2}\, f_{\text{H}_2} \left[1 - \frac{1}{K_{\text{eq},1}} \frac{f_{\text{CH}_3\text{OH}} f_{\text{H}_2\text{O}}}{f_{\text{CO}_2} f_{\text{H}_2}^3}\right]}{\left(1 + K_{\text{ad},1} \frac{f_{\text{H}_2\text{O}}}{f_{\text{H}_2}} + K_{\text{ad},2} \sqrt{f_{\text{H}_2}} + K_{\text{ad},3} f_{\text{H}_2\text{O}}\right)^3} \tag{12}$$
$$r_{\text{RWGS}} = \eta_{\text{exo}} \frac{k_1'\, f_{\text{CO}_2} \left[1 - \frac{1}{K_{\text{eq},2}} \frac{f_{\text{CO}} f_{\text{H}_2\text{O}}}{f_{\text{CO}_2} f_{\text{H}_2}}\right]}{1 + K_{\text{ad},1} \frac{f_{\text{H}_2\text{O}}}{f_{\text{H}_2}} + K_{\text{ad},2} \sqrt{f_{\text{H}_2}} + K_{\text{ad},3} f_{\text{H}_2\text{O}}} \tag{13}$$
Baseline production optimizations apply a constant commercial pellet effectiveness factor of $\eta_{\text{exo}} = 0.35$ (reflecting intrapellet diffusion resistance in commercial $5.47\text{ mm}$ pellets [4], rather than an intrinsic constant from VBF [1]) identically across all CMR and TCR configurations; intrapellet diffusion is bounded both by the $\eta_{\text{exo}} \in [0.20, 1.00]$ sensitivity sweep (Section 5.5), dual-$\eta$ OTP ceilings ($\eta_{\text{exo}} = 0.35$ and $1.00$, Section 5.1), and diagnostic spherical Thiele modulus evaluation:
$$\Phi = R_p \sqrt{\frac{r_{\text{vol}}}{D_{\text{eff}}\, C_{\text{react}}}}, \qquad \eta(\Phi) = \frac{3}{\Phi}\left(\frac{1}{\tanh\Phi} - \frac{1}{\Phi}\right) \tag{14}$$
with commercial pore diffusivity $D_{\text{eff,tube}} = 5.5 \times 10^{-7}\text{ m}^2/\text{s}$ ($R_p = 2.735\text{ mm}$) [4] and mesoporous $\gamma\text{-Al}_2\text{O}_3$ Bosanquet diffusivity $D_{\text{eff,shell}} = 1.0 \times 10^{-7}\text{ m}^2/\text{s}$ ($R_p = 1.775\text{ mm}$).

#### Benchmark Exothermic Kinetics: Authentic Graaf et al. [2] & Exact 3-to-2 Stoichiometric Projection
To audit Khademi et al. [3], the benchmark module implements authentic 3-reaction Graaf et al. [2] kinetics over CO hydrogenation ($r_1$), RWGS ($r_2$), and $\text{CO}_2$ hydrogenation ($r_3$). Because CO hydrogenation ($\text{CO} + 2\text{H}_2 \rightleftharpoons \text{CH}_3\text{OH}$) is the exact linear difference $\text{R1} - \text{R2}$ from Eqs. (10)–(11), the 3-reaction rates map onto the 2-reaction independent VBF stoichiometric basis without loss of exactness via:
$$r_{\text{meoh}} = r_1 + r_3, \qquad r_{\text{rwgs}} = r_2 - r_1 \tag{15}$$
Equation (15) preserves every individual species production rate ($R_{\text{H}_2}, R_{\text{CO}_2}, R_{\text{CO}}, R_{\text{CH}_3\text{OH}}, R_{\text{H}_2\text{O}}$), C/H/O elemental conservation ($<10^{-14}$), and Hess's Law enthalpy release: $\Delta H_1 r_1 + \Delta H_2 r_2 + \Delta H_3 r_3 \equiv \Delta H_{\text{meoh}} r_{\text{meoh}} + \Delta H_{\text{rwgs}} r_{\text{rwgs}}$.

#### Endothermic Kinetics & NIST-Anchored Kirchhoff Thermodynamics
Cyclohexane dehydrogenation over $\text{Pt/Al}_2\text{O}_3$ ($\text{C}_6\text{H}_{12} \rightleftharpoons \text{C}_6\text{H}_6 + 3\text{H}_2$, $\Delta H_{298}^\circ = +206.07\text{ kJ/mol}$) follows the reversible Langmuir–Hinshelwood rate law of Itoh [6] and Khademi et al. [3] with microscopic reversibility guaranteed by evaluating $K_p(T)$ from exact Kirchhoff integration of NIST Chemistry WebBook [5] heat capacities and standard entropies ($\Delta S_{r,298}^\circ = S_{298,\text{C}_6\text{H}_6}^\circ + 3 S_{298,\text{H}_2}^\circ - S_{298,\text{C}_6\text{H}_{12}}^\circ = 362.96\text{ J/(mol}\cdot\text{K)}$):
$$\frac{d \ln K_p(T)}{dT} = \frac{\Delta H_r^\circ(T)}{R T^2}, \qquad r_{\text{CH}} = \eta_{\text{endo}} \frac{k(T) \left(p_{\text{CH}}\, p_{\text{H}_2}^3 - \frac{p_{\text{B}}\, p_{\text{H}_2}^6}{K_p(T)}\right)}{p_{\text{H}_2}^3 + K_B(T)\, p_{\text{B}}} \tag{16}$$
where the rationalized numerator–denominator form removes low-$p_{\text{H}_2}$ numerical singularities cleanly and enforces $r_{\text{CH}} = 0$ at $p_{\text{H}_2} = 0$, paired with $5\text{ mol}\%\ \text{H}_2$ co-feed in production to suppress industrial catalyst coking. Exact Kirchhoff consistency ($|R T^2 d\ln K_p / dT - \Delta H_r^\circ(T)| < 10^{-12}$) is verified across $300\text{--}650\text{ K}$ for all three reactions.

### 2.4 Governing Conservation Equations & Yield Definitions
The steady-state 1D pseudo-homogeneous mass and energy balances along the axial coordinate $z$ (paired with Eq. (7) for momentum) include exact Peng–Robinson mixture heat-capacity departure $C_p^{\text{dep}}$, partial molar enthalpy departures $\sum_i \nu_{i,j} \bar{H}_i^{\text{dep}}$, and isothermal Joule–Thomson pressure-work $F_{\text{tot}} (\partial H^{\text{dep}}/\partial P)_{T,\mathbf{y}} (dP/dz)$ whenever real-gas EOS is active ($H^{\text{dep}} = C_p^{\text{dep}} = 0$ in ideal-gas mode):
$$\frac{dF_{i,\text{tube}}}{dz} = A_{\text{tube}} \rho_{b,\text{exo}} \sum_{j} \nu_{i,j} r_{j,\text{exo}}, \qquad \frac{dF_{k,\text{shell}}}{dz} = \pm A_{\text{shell}} \rho_{b,\text{endo}} \sum_{m} \nu_{k,m} r_{m,\text{endo}} \tag{17}$$
$$\frac{dT_{\text{tube}}}{dz} = \frac{A_{\text{tube}} \rho_{b,\text{exo}} \sum (-\Delta H_{r,j}^{\text{eff}}) r_j - q'_{\text{wall}}(z) - F_{\text{tot,tube}} \left(\frac{\partial H^{\text{dep}}}{\partial P}\right)_{T,\mathbf{y}} \frac{dP_{\text{tube}}}{dz}}{\sum F_{i,\text{tube}} C_{p,i}(T) + F_{\text{tot,tube}} C_p^{\text{dep}}} \tag{18}$$
$$\frac{dT_{\text{shell}}}{dz} = \pm \frac{A_{\text{shell}} \rho_{b,\text{endo}} \sum (-\Delta H_{r,m}^{\text{eff}}) r_m + q'_{\text{wall}}(z)}{\sum F_{k,\text{shell}} C_{p,k}(T) + F_{\text{tot,shell}} C_p^{\text{dep}}} - \frac{F_{\text{tot,shell}} \left(\frac{\partial H^{\text{dep}}}{\partial P}\right)_{T,\mathbf{y}} \frac{dP_{\text{shell}}}{dz}}{\sum F_{k,\text{shell}} C_{p,k}(T) + F_{\text{tot,shell}} C_p^{\text{dep}}} \tag{19}$$
where $q'_{\text{wall}}(z) = U(z) a_H (T_{\text{tube}}(z) - T_{\text{shell}}(z))$ ($\text{W/m}$), $Q_{\text{wall}} = 10^{-6} \int_0^L q'_{\text{wall}}(z)\,dz$ ($\text{MW}_{\text{th}}$), and the $+$ / $-$ sign on the shell heat/mass source denotes co-current / counter-current shell flow.

To eliminate ambiguity when comparing against Khademi et al. [3], **both** methanol yield metrics are reported throughout this manuscript:
1. **Gross Methanol Yield (Eq. (28) of Khademi et al. [3])** (includes the $0.50\text{ mol}\%$ recycle methanol already entering in the feed, adding a constant $+0.0050 / (0.0940 + 0.0460) = +3.57\text{ pp}$ offset):
   $$\text{Yield}_{\text{MeOH,Eq.28}} = \frac{F_{\text{CH}_3\text{OH},\text{out}}}{F_{\text{CO}_2,\text{in}} + F_{\text{CO},\text{in}}} \times 100\% \tag{20}$$
2. **Net Carbon-Oxide Methanol Yield** (newly synthesized methanol per mole of entering $\text{CO}_x$):
   $$\text{Yield}_{\text{MeOH,net}} = \frac{F_{\text{CH}_3\text{OH},\text{out}} - F_{\text{CH}_3\text{OH},\text{in}}}{F_{\text{CO}_2,\text{in}} + F_{\text{CO},\text{in}}} \times 100\% \tag{21}$$

---

## 3. Numerical Solution Strategy & Counter-Current Stability Analysis

**Figure 1** illustrates the physical reactor geometries, stream configurations, heat-transfer coupling, and solver architecture contrasting the tube–shell TCR against the boiling-water CMR baseline.

![Figure 1: Coupled Reactor Schematic and Boiling-Water Baseline](figures/reactor_schematic.png)

*Figure 1.* Architectural comparison and numerical modeling boundaries: (a) Thermally coupled shell-and-tube reactor (TCR) pairing pressurized exothermic methanol synthesis with co-current or counter-current endothermic cyclohexane dehydrogenation across the ASME SA-213 T22 wall; (b) conventional boiling-water-cooled methanol reactor (CMR) recovering reaction enthalpy as exportable medium-pressure steam under identical syngas throughput ($F_{\text{exo},0} = 0.640\text{ mol/s}$) and $T_{\text{rad,max}} \le 535.0\text{ K}$ bounds.

### 3.1 Picard Fixed-Point Convergence & Counter-Current Regenerative Feedback ($\mathcal{C} = 0.340$)
Co-current and CMR initial-value problems (Eqs. (7) and (17)–(19)) are integrated via Radau IIA ($r_{\text{tol}} = 10^{-7}$, $a_{\text{tol}} = 10^{-9}$, $300$ axial nodes). Counter-current two-point boundary-value problems (BVPs) are solved via PCHIP-interpolated under-relaxed Picard iteration ($\alpha = 0.70$) enforcing triple convergence ($\max |\Delta T| < 10^{-3}\text{ K}$, $\max |\Delta F_i / F_i| < 10^{-6}$, $\max |\Delta P| < 1.0\text{ Pa}$), followed by a final unrelaxed pass and independent `solve_bvp` collocation verification. At the baseline operating point, under-relaxed Picard converges reliably in **$40$ iterations**.

Evaluating the baseline stream thermal capacity flow rates (from NIST heat-capacity polynomials [5] at inlet conditions) clarifies counter-current thermal feedback:
$$\dot{C}_{\text{tube}} = F_{\text{exo},0} C_{p,\text{tube}} = (0.640)(33.01) = 21.13\text{ W/K}, \qquad \dot{C}_{\text{shell}} = F_{\text{endo},0} C_{p,\text{shell}} = (0.040)(179.51) = 7.18\text{ W/K} \tag{22}$$
$$\mathcal{C} \equiv \frac{\dot{C}_{\text{shell}}}{\dot{C}_{\text{tube}}} = \frac{7.18}{21.13} = \mathbf{0.340} \ll 1.0 \tag{23}$$
Because $\mathcal{C} = 0.340 < 1.0$ in Eqs. (22)–(23), the counter-flowing shell stream heats up above the tube feed temperature ($503.15\text{ K}$) as it approaches $z = 0$, preheating the incoming syngas via counter-current regenerative thermal feedback analogous to Van Heerden autothermal heat feedback [21]. This shifts reaction ignition upstream and elevates the counter-current peak bulk temperature to $551.2\text{ K}$ (centerline $552.8\text{ K}$) compared with $531.5\text{ K}$ in co-current operation. Multi-start tests initialized from cold, linear, and hot shell temperature guesses at the baseline operating point converge to a **unique steady state**; establishing whether true Van Heerden [21] multiplicity or ignition/extinction bifurcation branches arise at other operating conditions would require formal arc-length continuation and is not claimed from baseline convergence alone.

Moreover, a structured design-box feasibility audit across **$17$ corner and interior operating points** ($T_{\text{exo},0} \in [490, 530]\text{ K}$, $T_{\text{endo},0} \in [460, 510]\text{ K}$, $F_{\text{endo},0} \in [0.025, 0.080]\text{ mol/s}$, $P_{\text{endo},0} \in [2.0, 3.0]\text{ bar}$) under counter-current flow reveals **`0/17` feasible designs**: `10` points converge to ignited profiles that exceed the $535.0\text{ K}$ catalyst sintering ceiling ($\min T_{\text{rad,max}} = 549.39\text{ K}$ across all ignited runs), while the remaining `7` high-flow/cool-shell corner points either suffer Ergun pressure collapse or fail Picard fixed-point convergence. Counter-current regenerative feedback inherently precludes feasible operation within this catalytic envelope, rigorously motivating our optimization focus on the co-current configuration.

### 3.2 Equal-Throughput Multi-Objective Optimization (NSGA-II) & OTP Formulation
To guarantee a fair, throughput-consistent comparison, all CMR and TCR optimizations lock $F_{\text{exo},0} = 0.640\text{ mol/s}$ per tube and a constant pellet effectiveness factor $\eta_{\text{exo}} = 0.35$. For CMR optimization, multi-start optimization (three starting points with Nelder–Mead + Powell polish and fine-grid backoff) over $(T_{\text{exo},0}, T_{\text{coolant}}) \in [490.0, 535.0]\text{ K}$ enforces the identical $535.0\text{ K}$ radial sintering ceiling ($T_{\text{rad,max}} \le 535.0\text{ K}$) used in TCR. Multi-objective optimization of the co-current TCR employs the elitist Nondominated Sorting Genetic Algorithm II (NSGA-II) [22] (population size $80$, $60$ generations across 3 independent random seeds), minimizing $[-\text{Yield}_{\text{MeOH,net}},\, -\dot{n}_{\text{Benzene}},\, T_{\text{max,exo}}]$ over $T_{\text{exo},0} \in [490, 530]\text{ K}$, $T_{\text{endo},0} \in [460, 510]\text{ K}$, $F_{\text{endo},0} \in [0.025, 0.080]\text{ mol/s}$, and $P_{\text{endo},0} \in [2.0, 3.0]\text{ bar}$, strictly rejecting any infeasible candidate ($T_{\text{rad,max}} > 535.0\text{ K}$ or $P_{\text{shell,out}} < 1.10\text{ bar}$; $P_{\text{shell,out}} \ge 1.15\text{ bar}$ at knee selection). Hypervolume convergence stabilizes cleanly at $\text{HV} = 21133.57$ with a final 10-generation relative change of only **$0.56\%$** (wall-clock runtime $702.9\text{ s}$).

Independently, the **Optimal Temperature Profile (OTP)** problem determines the theoretical upper bound on single-pass methanol yield achievable by *any* 5-node piecewise-linear axial temperature trajectory $T_{\text{exo}}(z) \in [480.0, 535.0]\text{ K}$ under identical tube geometry, pressure ($76.98\text{ bar}$), feed ($0.640\text{ mol/s}$), and VBF kinetics [1]. Both (i) an idealized bulk-temperature limit ($T_b(z) \le 535.0\text{ K}$, corresponding to infinite radial conductivity $k_{er} \to \infty$) and (ii) a physically realizable **centerline-constrained OTP** ($T_{\text{rad,max}}(z) \le 535.0\text{ K}$ evaluated with dynamic $k_{er}(z)$ from Eqs. (2)–(3)) are computed via L-BFGS-B alongside a fine $0.5\text{ K}$ grid plus bounded Brent search for the exact isothermal optimum $T_{\text{iso}}^*$.

---

## 4. Khademi et al. [3] Benchmark Forensics & Typo Proof

### 4.1 Forensic Audit of Printed Table 1 and Table 4 Typographical Errors
Direct inspection of Khademi et al. [3] reveals three critical discrepancies between their printed tables and thermodynamically/kinetically authentic equations:

1. **Kinetic Typos & Reaction Indexing (Khademi et al. [3], Table 1):** Khademi et al. [3] define Eq. (1) as CO hydrogenation ($k_1$), Eq. (2) as $\text{CO}_2$ hydrogenation ($k_2$), and Eq. (3) as RWGS ($k_3$), citing Graaf et al. [2]. Cross-checking their Table 1 against Graaf et al. [2] exposes two severe misprints:
   - **CO Hydrogenation ($k_1$ in [3], Table 1):** Printed as $A = 4.89 \times 10^7$, $B = -63{,}000\text{ J/mol}$, whereas authentic Graaf et al. [2] is $B = -113{,}000\text{ J/mol}$. At $503.15\text{ K}$, this $50\text{ kJ/mol}$ activation-energy typo inflates $k_1$ by $\exp(50000 / (8.31446 \times 503.15)) \approx 1.55 \times 10^5$.
   - **RWGS ($k_3$ in [3], Table 1; $r_2$ in Graaf et al. [2]):** Printed as $A = 9.64 \times 10^6$, $B = -152{,}900\text{ J/mol}$, whereas authentic Graaf et al. [2] is $A = 9.64 \times 10^{11}$—five orders of magnitude larger.
   - **$\text{CO}_2$ Hydrogenation ($k_2$ in [3], Table 1; $r_3$ in Graaf et al. [2]):** Printed accurately as $A = 1.09 \times 10^5$, $B = -87{,}500\text{ J/mol}$.
2. **Equilibrium Constant Typo Proof (Khademi et al. [3], Table 4):** Khademi et al. [3], Table 4 literally prints the cyclohexane dehydrogenation equilibrium constant in the form $K_p = A \exp(B/T)$ with $A = 4.89 \times 10^{35}\text{ Pa}^3$ and **positive** $B = +3190\text{ K}$ (missing the endothermic minus sign, which would imply an *exothermic* dehydrogenation reaction). Even when the endothermic minus sign is restored as $K_p = 4.89 \times 10^{35} \exp(-3190/T)$ (the sign-restored Table 4 sub-mode evaluated in Section 4.2), the apparent van 't Hoff slope is $-\Delta H_r / R = -3190.0\text{ K}$ ($\Delta H_{\text{app}} \approx +26.5\text{ kJ/mol}$), yielding $K_p \sim 10^{32}\text{ Pa}^3$ and completely eliminating the thermodynamic equilibrium ceiling. In reality, NIST-anchored Kirchhoff thermodynamics [5] for $\text{C}_6\text{H}_{12} \rightleftharpoons \text{C}_6\text{H}_6 + 3\text{H}_2$ ($\Delta H_{298}^\circ = +206.07\text{ kJ/mol}$, $\Delta S_{r,298}^\circ = 362.96\text{ J/(mol}\cdot\text{K)}$) mandates a true slope of $-\Delta H_r / R = -24703.9\text{ K}$—a factor of **$7.74\times$** steeper thermal sensitivity than printed in Khademi et al. [3], Table 4.

### 4.2 Exact Benchmark Reproduction (Gross Eq. 20 vs. Net $\text{CO}_x$ Yield)
Using exact shell geometry from Khademi et al. [3], Tables 7–8 ($D_{\text{shell}} = 0.060\text{ m}$, $A_{\text{shell}} = 1.44199 \times 10^{-3}\text{ m}^2$, $\varepsilon_{\text{shell}} = 0.39$), authentic Graaf et al. [2] kinetics ($\eta_{\text{exo}} = 1.0$) with the exact 3-to-2 stoichiometric projection of Eq. (15), industrial Lurgi CMR conditions ($T_0 = 503.15\text{ K}$, calibrated $T_{\text{cool}} = 515.0\text{ K}$ since Khademi et al. [3] do not print their shell boiling temperature explicitly), and DE-optimized OTCR conditions from Khademi et al. [3], Table 9 ($T_{\text{exo},0} = 527.8\text{ K}$, $T_{\text{endo},0} = 423.0\text{ K}$, $F_{\text{endo},0} = 0.111\text{ mol/s}$, $10\%\text{ C}_6\text{H}_{12}/90\%\text{ Ar}$ at constant isobaric $1.01325\text{ bar}$ matching their atmospheric shell specification), **Table 2** contrasts published literature values against thermodynamically consistent simulations.

**Table 2.** Benchmark comparison against Khademi et al. [3] (1D heterogeneous Dusty Gas Model [DGM] published values vs. authentic Graaf [2] 1D pseudo-homogeneous simulations with sign-restored Table 4 vs. Kirchhoff-consistent NIST equilibrium under isobaric $1.01325\text{ bar}$ shell).

| Benchmark Case | Model Basis & Shell $K_p$ | Gross Yield Eq. (20) (%) | Net $\text{CO}_x$ Yield (%) | $\text{CO}_2$ Conv. (%) | $\text{C}_6\text{H}_{12}$ Conv. (%) | Peak $T_{\text{max}}$ (K) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **Khademi et al. [3] Published CMR** | 1D heterogeneous DGM, Graaf [2], Lurgi | $38.83\%$ | — | — | — | — |
| **Khademi et al. [3] Published OTCR** | 1D heterogeneous DGM, [3] Table 4 & Table 9 | $40.02\%$ | — | — | $100.00\%$ | $531.0\text{ K}$ |
| **Simulated CMR (Benchmark Geometry)** | Authentic Graaf [2], $T_{\text{cool}}=515.0\text{ K}$, $\eta_{\text{exo}} = 1.0$ | $38.84\%$ | $35.27\%$ | $26.59\%$ | — | $523.1\text{ K}$ |
| **Simulated OTCR (Sign-Restored Table 4)** | Authentic Graaf [2] + $4.89\times 10^{35} e^{-3190/T}$ | $38.56\%$ | $34.98\%$ | $25.89\%$ | $98.52\%$ | $554.8\text{ K}$ |
| **Simulated OTCR (Kirchhoff-Consistent NIST)** | Authentic Graaf [2] + NIST Kirchhoff $K_p$ | $36.47\%$ | $32.90\%$ | $24.69\%$ | $77.38\%$ | $554.8\text{ K}$ |

The benchmark audit in **Table 2** exposes two decisive conclusions: (i) the $+3.57\text{ pp}$ gap between gross Eq. (20) yield ($38.84\%$) and true net yield ($35.27\%$) arises purely from feed recycle methanol, while the authentic Graaf CMR model ($38.84\%$ gross, $T_{\text{max}} = 523.1\text{ K}$) closely reproduces Khademi et al.'s published CMR yield ($38.83\%$), and (ii) under authentic Graaf [2] kinetics and exact operating conditions from Khademi et al. [3], Tables 7–9 ($10\%\text{ C}_6\text{H}_{12} / 90\%\text{ Ar}$ entering at $423.0\text{ K}$ and isobaric $1.01325\text{ bar}$), contrasting the two shell $K_p$ modes isolates the Table 4 artifact directly. Enforcing constant atmospheric shell pressure ($1.01325\text{ bar}$) avoids unmitigated Ergun vacuum collapse at $0.111\text{ mol/s}$; in the sign-restored Table 4 mode, $K_p \sim 10^{32}\text{ Pa}^3$ removes the thermodynamic equilibrium barrier entirely, driving cyclohexane conversion to $X_{\text{CH}} = 98.52\%$ ($T_{\text{max}} = 554.8\text{ K}$, gross yield $38.56\%$). Enforcing Kirchhoff-consistent NIST thermodynamics [5] still achieves high cyclohexane conversion under $90\%\text{ Ar}$ dilution at $1.01325\text{ bar}$ ($X_{\text{CH}} = 77.38\%$, $T_{\text{max}} = 554.8\text{ K}$), bounded below the sign-restored Table 4 case; meanwhile, under authentic Graaf kinetics, the elevated OTCR tube inlet temperature ($527.8\text{ K}$ vs. $503.15\text{ K}$ in CMR) shifts the methanol bed hotter ($T_{\text{max}} = 554.8\text{ K}$ vs. $523.1\text{ K}$), lowering equilibrium methanol driving forces and giving a relative yield change of $-6.09\%$ versus the simulated CMR rather than the published $+3.06\%$. Authentic Graaf-based Thiele diagnostics (Eq. (14)) at benchmark conditions yield tube-side $\bar{\eta}_{\text{tube}} = 0.965$ ($\eta_{\min} = 0.864$, $\Phi_{\max} = 1.59$) and mesoporous shell-side $\bar{\eta}_{\text{shell}} = 0.418$ ($\eta_{\min} = 0.367$, $\Phi_{\max} = 7.02$), confirming non-negligible intraparticle diffusion resistance in the $\text{Pt/Al}_2\text{O}_3$ shell catalyst even under atmospheric $90\%\text{ Ar}$ dilution.

---

## 5. Results & Thermodynamic Ceiling Analysis

### 5.1 Theoretical Methanol Yield Ceiling (OTP) vs. Optimized CMR & TCR
**Table 3** presents both the idealized bulk-temperature ($T_b \le 535.0\text{ K}$, $k_{er} \to \infty$) and physically realizable centerline-constrained ($T_{\text{rad,max}} \le 535.0\text{ K}$) 5-node L-BFGS-B Optimal Temperature Profile (OTP) ceilings, alongside the $0.5\text{ K}$ + Brent best isothermal tube benchmark under production VBF kinetics [1] ($L = 7.022\text{ m}$, $P_0 = 76.98\text{ bar}$, $F_0 = 0.640\text{ mol/s}$), the equal-throughput optimized CMR, and the NSGA-II TCR knee point.

**Table 3.** Theoretical 5-node Optimal Temperature Profile (OTP) methanol yield ceilings (bulk- vs. centerline-constrained) and best isothermal tube benchmarks versus equal-throughput optimized CMR and NSGA-II TCR knee point ($F_{\text{exo},0} = 0.640\text{ mol/s}$).

| Thermal Trajectory / Reactor Regime | Pellet $\eta_{\text{exo}}$ | Characteristic Temperature(s) | Net $\text{CO}_x$ Yield (%) | Gross Eq. (20) Yield (%) | Gap to Bulk OTP (pp) |
| :--- | :---: | :--- | :---: | :---: | :---: |
| **Best Isothermal Tube ($T_{\text{iso}}^*$)** | $0.35$ | $T_{\text{iso}}^* = 528.37\text{ K}$ | $31.05\%$ | $34.62\%$ | — |
| **5-Node OTP ($T_{\text{rad,max}} \le 535.0\text{ K}$)** | $0.35$ | Centerline-constrained ($T_{\text{cl,max}} = 534.95\text{ K}$) | **$31.09\%$** | **$34.67\%$** | — |
| **5-Node Bulk OTP ($T_b \le 535.0\text{ K}$, $k_{er}\to\infty$)** | $0.35$ | $T(z) = [535.0, 535.0, 529.3, 524.0, 523.6]\text{ K}$ | **$31.52\%$** | **$35.09\%$** | $0.00\text{ pp}$ |
| **Equal-Throughput Optimized CMR** | $0.35$ | $T_0 = 517.7\text{ K}$, $T_{\text{cool}} = 523.5\text{ K}$ | **$31.27\%$** | **$34.84\%$** | $0.25\text{ pp}$ |
| **Equal-Throughput NSGA-II TCR Knee** | $0.35$ | $T_{\text{exo},0} = 521.6\text{ K}$, $T_{\text{endo},0} = 478.3\text{ K}$ | **$30.68\%$** | **$34.26\%$** | $0.83\text{ pp}$ |
| **Best Isothermal Tube (Intrinsic Limit)** | $1.00$ | $T_{\text{iso}}^* = 518.15\text{ K}$ | $37.57\%$ | $41.14\%$ | — |
| **5-Node OTP ($T_{\text{rad,max}} \le 535.0\text{ K}$, Intrinsic)** | $1.00$ | Centerline-constrained ($T_{\text{cl,max}} = 534.95\text{ K}$) | **$37.56\%$** | **$41.13\%$** | — |
| **5-Node Bulk OTP ($T_b \le 535.0\text{ K}$, Intrinsic)** | $1.00$ | $T(z) = [535.0, 525.9, 517.4, 513.7, 512.5]\text{ K}$ | **$38.34\%$** | **$41.91\%$** | $0.00\text{ pp}$ |

This ceiling analysis (**Table 3** and **Figure 2**) establishes the central scientific finding of the paper: at commercial intrapellet diffusion resistance ($\eta_{\text{exo}} = 0.35$), the optimized boiling-water CMR already captures almost the entire thermodynamic and kinetic yield envelope—trailing the idealized infinite-$k_{er}$ bulk-temperature 5-node OTP trajectory by only **$0.25\text{ pp}$**, achieving **$+0.22\text{ pp}$ above the $528.37\text{ K}$ isothermal optimum**, and even exceeding the discrete 5-node centerline-constrained OTP by $+0.18\text{ pp}$ because its continuous boiling-jacket temperature profile tracks the optimal falling curve smoothly without piecewise-linear kinks. Consequently, **thermal coupling with cyclohexane dehydrogenation cannot be justified on the basis of superior methanol yield** (where the TCR knee point differs from the optimized CMR by $-0.59\text{ pp}$ net and sits $0.41\text{ pp}$ below centerline-constrained OTP), but must instead be evaluated candidly as a co-production trade-off between methanol output, benzene/hydrogen generation, lost boiling-water steam credit, and downstream azeotropic separation cost.

![Figure 2: OTP Theoretical Ceiling and PR-EOS Audit](figures/reactor_results.png)

*Figure 2.* (a) Piecewise-linear 5-node L-BFGS-B Optimal Temperature Profile trajectories $T^*(z)$ ($\eta_{\text{exo}} = 0.35$ and $\eta_{\text{exo}} = 1.00$) compared with realized axial bulk temperatures $T_{\text{exo}}(z)$ for the equal-throughput optimized CMR and NSGA-II TCR knee point. (b) Net $\text{CO}_x$ methanol yield ladder separating the Ideal-Gas kinetics basis (where optimized CMR trails bulk OTP by only $0.25\text{ pp}$) from centerline-constrained ($T_{\text{rad,max}} \le 535.0\text{ K}$) full-fugacity PR-EOS yields (TCR knee $33.31\%$ vs. constrained CMR $33.55\%$).

### 5.2 Equal-Throughput Comparison Across All Five Reactor Regimes
**Table 4** summarizes all five production reactor configurations evaluated at strictly locked syngas feed ($F_{\text{exo},0} = 0.640\text{ mol/s}$ per tube, $\eta_{\text{exo}} = 0.35$, $N_{\text{tubes}} = 2962$). Complete 6-panel axial multiphysics profiles across the optimized CMR, baseline TCR modes, and NSGA-II TCR knee point are presented in **Figure 3**.

**Table 4.** Equal-throughput comparison across all five production reactor configurations ($F_{\text{exo},0} = 0.640\text{ mol/s}$ per tube, $\eta_{\text{exo}} = 0.35$, $N_{\text{tubes}} = 2962$).

| Performance Indicator | CMR Baseline | CMR Optimized | TCR Co-Current Baseline | TCR Counter-Current Baseline | TCR NSGA-II Knee Point |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Tube Inlet Temp $T_{\text{exo},0}$ (K)** | $503.15\text{ K}$ | $517.7\text{ K}$ | $503.15\text{ K}$ | $503.15\text{ K}$ | $521.6\text{ K}$ |
| **Coolant / Shell Inlet Temp (K)** | $503.15\text{ K}$ | $523.5\text{ K}$ | $485.00\text{ K}$ | $485.00\text{ K}$ | $478.3\text{ K}$ |
| **Syngas Feed $F_{\text{exo},0}$ (mol/s·tube)** | $0.640$ | $0.640$ | $0.640$ | $0.640$ | $0.640$ |
| **Net MeOH Yield ($\text{CO}_x$, %)** | $20.77\%$ | $31.27\%$ | $29.17\%$ | $29.83\%$ | $30.68\%$ |
| **Gross MeOH Yield (Eq. 20, %)** | $24.34\%$ | $34.84\%$ | $32.75\%$ | $33.40\%$ | $34.26\%$ |
| **$\text{CO}_2$ Conversion (%)** | $15.12\%$ | $22.35\%$ | $22.28\%$ | $20.87\%$ | $21.64\%$ |
| **Total $\text{CO}_x$ Conversion (%)** | $20.77\%$ | $31.27\%$ | $29.17\%$ | $29.83\%$ | $30.68\%$ |
| **Methanol Production (mol/s)** | $55.12$ | $82.99$ | $77.43$ | $79.17$ | $81.43$ |
| **Methanol Output (t/d)** | $152.59$ | $229.76$ | $214.35$ | $219.16$ | $225.44$ |
| **Cyclohexane Conversion (%)** | $0.00\%$ | $0.00\%$ | $13.95\%$ | $19.67\%$ | $11.51\%$ |
| **Co-Produced Benzene (t/d)** | $0.00$ | $0.00$ | $105.95$ | $149.45$ | $156.67$ |
| **Coproduced $\text{H}_2$ in Reformate (t/d)** | $0.00$ | $0.00$ | $8.20$ | $11.57$ | $12.13$ |
| **Shell Outlet $y_{\text{CH}} / y_{\text{B}} / y_{\text{H}_2}$ (mol%)** | — | — | $64.62 / 10.47 / 32.02$ | $55.55 / 13.61 / 39.13$ | $68.98 / 8.97 / 28.46$ |
| **Peak Bulk Temp $T_{\text{max,exo}}$ (K)** | $507.1\text{ K}$ | $531.9\text{ K}$ | $531.5\text{ K}$ | $551.2\text{ K}$ | $528.6\text{ K}$ |
| **Peak Centerline Temp $T_{\text{cl,max}}$ (K)** | $508.6\text{ K}$ | $535.0\text{ K}$ | $532.4\text{ K}$ | $552.8\text{ K}$ | $530.1\text{ K}$ |
| **Mean Dynamic $k_{er}$ (W/(m·K))** | $8.59$ | $8.56$ | $8.59$ | $8.60$ | $8.57$ |
| **Tube Pressure Drop $\Delta P_{\text{tube}}$ (bar)** | $0.37$ | $0.38$ | $0.38$ | $0.39$ | $0.38$ |
| **Shell Pressure Drop $\Delta P_{\text{shell}}$ (bar)** | — | — | $0.54$ | $0.62$ | $1.73$ |
| **Shell Exit Pressure $P_{\text{shell,out}}$ (bar)** | — | — | $1.96$ | $1.88$ | $1.24$ |
| **Bed-Lifting Ratio $\Delta P_{\text{shell}}/P_{\text{bed}}$** | — | — | $0.73$ | $0.84$ | $2.33$ |
| **Hold-Down Grid Status ($\mathcal{R}_{\text{lift}} \ge 0.85$)** | — | — | Not required | Not required | Required |
| **Wall Heat Transfer $Q_{\text{wall}}$ (MW)** | $4.20\text{ MW}$ | $6.11\text{ MW}$ | $4.28\text{ MW}$ | $5.55\text{ MW}$ | $6.47\text{ MW}$ |
| **CMR Steam Generation Credit (MW)** | $4.20\text{ MW}$ | $6.11\text{ MW}$ | $0.00\text{ MW}$ | $0.00\text{ MW}$ | $0.00\text{ MW}$ |
| **Tube Enthalpy Closure Error (%)** | $0.0080\%$ | $0.0055\%$ | $0.0014\%$ | $0.0017\%$ | $0.0019\%$ |

*Note:* Hold-down grid status in **Table 4** is flagged as Required whenever $\mathcal{R}_{\text{lift}} = \Delta P_{\text{shell}} / P_{\text{bed}} \ge 0.85$ (Eq. (9)).

![Figure 3: Six-Panel Multiphysics Axial Profiles](figures/tcr_multiphysics_profiles.png)

*Figure 3.* Six-panel axial multiphysics profiles at locked syngas throughput ($F_{\text{exo},0} = 0.640\text{ mol/s}$ per tube): (a) tube and shell temperature profiles against the $535.0\text{ K}$ Cu sintering threshold; (b) axial net $\text{CO}_x$ methanol yield; (c) shell-side cyclohexane conversion; (d) local inter-stream wall heat flux $q''(z)$; (e) Ergun pressure drops $\Delta P(z)$ benchmarked against the static shell bed weight ($P_{\text{bed}} = 0.742\text{ bar}$); and (f) local overall heat transfer coefficient $U(z)$ elevated downstream by $\text{H}_2$ enrichment.

### 5.3 Engineering Audit, Centerline Safety, Shell Hydraulics & NSGA-II Pareto Trade-Offs
Simply optimizing the conventional reactor over $(T_{\text{exo},0}, T_{\text{coolant}})$ raises net methanol yield from $20.77\%$ to $31.27\%$ ($+50.6\%$ relative gain; gross Eq. (20) from $24.34\%$ to $34.84\%$, $+43.1\%$), with dynamic radial conductivity $k_{er,\text{mean}} = 8.56\text{ W/(m}\cdot\text{K)}$ yielding a radial centerline rise of $\Delta T_{\text{radial}} = 3.07\text{ K}$ and peak centerline temperature $T_{\text{cl,max}} = 535.0\text{ K}$.

At the NSGA-II TCR knee point ($T_{\text{exo},0} = 521.6\text{ K}$, $T_{\text{endo},0} = 478.3\text{ K}$, $F_{\text{endo},0} = 0.0717\text{ mol/s}$, $P_{\text{endo},0} = 2.97\text{ bar}$), **Figure 4** consolidates the First-Law energy, centerline thermal safety, and shell hydraulic stability audits:
- **Radial Centerline Safety & 1D Gradient Check (Figure 4b):** Unified dynamic Bauer–Schlünder radial dispersion ($k_{er,\text{mean}} = 8.56\text{ W/(m}\cdot\text{K)}$ in the optimized CMR and $8.57\text{ W/(m}\cdot\text{K)}$ at the TCR knee point) keeps radial centerline temperature gradients small ($\Delta T_{\text{radial}} = 3.07\text{ K}$ and $1.47\text{ K}$, respectively). Consequently, **both** optimized designs satisfy the 1D parabolic screening limit ($T_{\text{rad,max}} \le 535.0\text{ K}$)—reaching $T_{\text{cl,max}} = 535.0\text{ K}$ (bulk $531.9\text{ K}$) in the optimized CMR and $T_{\text{cl,max}} = 530.1\text{ K}$ (bulk $528.6\text{ K}$) at the TCR knee point. By contrast, the unoptimized counter-current baseline ($T_{\text{cl,max}} = 552.8\text{ K}$, bulk $551.2\text{ K}$) breaches the $535.0\text{ K}$ sintering threshold (while the unoptimized co-current baseline peaks near the ceiling at $T_{\text{cl,max}} = 532.4\text{ K}$, bulk $531.5\text{ K}$), illustrating why radial centerline screening must constrain optimization directly.
- **Shell Hydraulics & Bed-Lifting Engineering (Figure 4c):** Pressurizing the shell inlet to $2.97\text{ bar}$ guarantees positive effluent discharge at $P_{\text{shell,out}} = 1.24\text{ bar} \ge 1.15\text{ bar}$ ($\Delta P_{\text{shell}} = 1.73\text{ bar}$). Auditing $\Delta P_{\text{shell}}$ against the static $\text{Pt/Al}_2\text{O}_3$ bed weight ($P_{\text{bed}} = 0.742\text{ bar}$) yields a bed-lifting ratio of **$2.33$** (hold-down grid: Required; co-current baseline $\mathcal{R}_{\text{lift}} = 0.73$: Not required; counter-current baseline $\mathcal{R}_{\text{lift}} = 0.84$: Not required). Any vertical upward-flow implementation operating near or above $\mathcal{R}_{\text{lift}} = 0.85$ therefore requires either a mechanical top hold-down grid or downward shell-side gas flow. Quantifying annular wall-channeling sensitivity ($\varepsilon_{\text{shell}} = 0.45$ vs. $0.40$ bulk) at the knee point lowers $\Delta P_{\text{shell}}$ to $0.94\text{ bar}$ ($\mathcal{R}_{\text{lift}} = 1.27$ at fixed $\rho_b$ and **$1.38$** at fixed skeletal pellet density $\rho_p$), confirming that mechanical hold-down restraint remains mandatory even under near-wall voidage disruption.

![Figure 4: System-Level Engineering Audit of Energy, Centerline Safety, and Shell Hydraulics](figures/comparison_coupled_vs_conventional.png)

*Figure 4.* System-level engineering audit: (a) First-Law battery-limit thermal heating duties ($\text{MW}_{\text{th}}$) displaying both unpinched and Problem Table Algorithm (PTA) pinched net heating demands, with unpinched/pinched flash cooling ($\text{MW}_{\text{cw}}$) and isothermal/dry/wet $\text{H}_2$ PSA compression work ($\text{MW}_e$) reported separately by energy quality; (b) peak bulk vs. dynamic radial centerline temperatures against the $535.0\text{ K}$ Cu sintering ceiling; and (c) shell upward-flow bed-lifting ratios ($\Delta P_{\text{shell}} / P_{\text{bed}}$) relative to the $0.85$ hold-down grid threshold and $1.00$ fluidization boundary.

Across the broader co-current design space under locked syngas throughput ($0.640\text{ mol/s}$), the converged $80 \times 60$ multi-objective NSGA-II Pareto frontier (**Figure 5**) spans from low-temperature high-benzene-margin regimes to the maximum-methanol extreme ($31.19\%$ net / $34.76\%$ Eq. 20 yield, $X_{\text{CH}} = 12.64\%$, $\dot{n}_{\text{Benzene}} = 25.43\text{ mol/s}$, $T_{\text{rad,max}} = 534.98\text{ K}$)—demonstrating that **every** feasible co-current TCR operating point remains strictly bounded below both the optimized CMR yield ($31.27\%$) and the theoretical 5-node bulk OTP ceiling ($31.52\%$).

![Figure 5: NSGA-II Multi-Objective Pareto Frontier Under Thermodynamic Ceilings](figures/nsga2_pareto_front.png)

*Figure 5.* Converged $80 \times 60$ multi-objective NSGA-II optimization of co-current TCR operation ($F_{\text{exo},0} = 0.640\text{ mol/s}$, $\eta_{\text{exo}} = 0.35$, final HV $= 21133.57$): (a) 2D Pareto projection showing net $\text{CO}_x$ methanol yield vs. plant benzene production rate colored by $T_{\text{exo},0}$, highlighting the knee point ($30.68\%$ yield, $23.21\text{ mol/s}$ benzene) bounded strictly beneath the optimized CMR ($31.27\%$) and 5-node OTP ceiling ($31.52\%$); (b) 3D objective space mapping benzene production, net methanol yield, and peak tube temperature $T_{\max}$ (K) colored by shell inlet pressure $P_{\text{endo},0}$.

### 5.4 Dual Real-Gas Peng–Robinson EOS vs. Ideal-Gas Audit
To resolve high-pressure non-ideality at $76.98\text{ bar}$ transparently across both reactors, **Table 5** evaluates **both** the optimized CMR ($T_0 = 517.72\text{ K}$, $T_{\text{cool}} = 523.50\text{ K}$) and the NSGA-II TCR knee point ($T_{\text{exo},0} = 521.6\text{ K}$, $T_{\text{endo},0} = 478.3\text{ K}$) at $\eta_{\text{exo}} = 0.35$ using Peng–Robinson [13] van der Waals mixing rules ($k_{ij} = 0.0$) with complete mixture departure enthalpies ($H^{\text{dep}}, C_p^{\text{dep}}, \bar{H}_i^{\text{dep}}, (\partial H^{\text{dep}}/\partial P)_{T,\mathbf{y}}$) in both tube and shell ODE energy balances (closing stream enthalpy errors to $<0.01\%$): (a) Ideal Gas ($p_i = y_i P$, $\phi_i \equiv 1$, $Z \equiv 1$); (b) PR-EOS Equilibrium/Hydrodynamic Only ($K_\phi$-corrected $K_{\text{eq}}$ and $Z$-corrected Ergun $\Delta P$, ideal $p_i$ in rate numerator/denominator); (c) PR-EOS Full Fugacity ($f_i = \phi_i p_i$ substituted into all numerator, denominator, and driving-force terms of Eqs. (12)–(13) at fixed inlet conditions); and (d) Centerline-Constrained ($T_{\text{rad,max}} \le 535.0\text{ K}$) PR-EOS Full-Fugacity CMR Re-Optimization ($T_0 = 512.20\text{ K}$, $T_{\text{cool}} = 522.83\text{ K}$).

**Table 5.** Dual Peng–Robinson equation-of-state (PR-EOS, $k_{ij} = 0.0$) sensitivity audit across optimized CMR (fixed and $535.0\text{ K}$-constrained re-optimized) and NSGA-II TCR knee operating points ($\eta_{\text{exo}} = 0.35$).

| Reactor & Thermodynamic State Formulation | Characteristic Inlet Temps (K) | Net $\text{CO}_x$ Methanol Yield (%) | Peak Bulk / Radial Temp (K) | Shift vs. Ideal Gas (pp) |
| :--- | :---: | :---: | :---: | :---: |
| **CMR Opt. — Ideal Gas ($p_i = y_i P$)** | $517.72\text{ / }523.50\text{ K}$ | $31.27\%$ | $531.9\text{ / }535.0\text{ K}$ | $0.00\text{ pp}$ |
| **CMR Opt. — PR-EOS ($K_\phi + Z$ Only)** | $517.72\text{ / }523.50\text{ K}$ | $31.77\%$ | $531.6\text{ K}$ (bulk) | $+0.50\text{ pp}$ |
| **CMR Opt. — PR-EOS Full Fugacity (Fixed)** | $517.72\text{ / }523.50\text{ K}$ | $33.66\%$ | $532.8\text{ / }536.16\text{ K}$ | $+2.39\text{ pp}$ |
| **CMR Opt. — PR-EOS Full Fugacity ($T_{\text{rad,max}} \le 535.0\text{ K}$)** | $512.20\text{ / }522.83\text{ K}$ | **$33.55\%$** | $531.7\text{ / }534.95\text{ K}$ | **$+2.28\text{ pp}$** |
| **TCR Knee — Ideal Gas ($p_i = y_i P$)** | $521.6\text{ / }478.3\text{ K}$ | $30.68\%$ | $528.6\text{ / }530.1\text{ K}$ | $0.00\text{ pp}$ |
| **TCR Knee — PR-EOS ($K_\phi + Z$ Only)** | $521.6\text{ / }478.3\text{ K}$ | $30.93\%$ | $528.3\text{ K}$ (bulk) | $+0.24\text{ pp}$ |
| **TCR Knee — PR-EOS Full Fugacity ($T_{\text{rad,max}} \le 535.0\text{ K}$)** | $521.6\text{ / }478.3\text{ K}$ | **$33.31\%$** | $532.7\text{ / }534.38\text{ K}$ | **$+2.63\text{ pp}$** |

At the CMR hotspot ($K_{\phi,1} = 0.794$, $K_{\phi,2} = 0.927$; $\phi_{\text{CH}_3\text{OH}} = 0.919$, $\phi_{\text{H}_2\text{O}} = 0.908$, $\phi_{\text{H}_2} = 1.024$), equilibrium/hydrodynamic correction alone ($K_\phi + Z$) yields a near-zero shift of $+0.50\text{ pp}$ on CMR ($+0.24\text{ pp}$ on TCR knee; $K_{\phi,1} = 0.781$, $K_{\phi,2} = 0.922$). By contrast, substituting $f_i = \phi_i p_i$ into the cubic VBF adsorption denominator relieves water inhibition ($\phi_{\text{H}_2\text{O}} < 1$), boosting fixed-inlet CMR yield by $+2.39\text{ pp}$ (while raising radial peak temperature above $535\text{ K}$ to $536.16\text{ K}$). Re-optimizing the CMR back inside the $535.0\text{ K}$ centerline limit ($T_{\text{rad,max}} = 534.95\text{ K}$) achieves **$33.55\%$** ($+2.28\text{ pp}$), strictly preserving parity over the constrained PR-EOS TCR knee (**$33.31\%$** at $T_{\text{cl,max}} = 534.38\text{ K}$, **Table 5**).

### 5.5 Parametric Sensitivity: Effectiveness Factor ($\eta_{\text{exo}}$), $\text{H}_2$ Co-Feed & Shell Heat Transfer ($h_{o,\text{eff}}$)
Sensitivity sweeps (**Figure 6**) under a constant effectiveness factor isolate the governing role of catalyst pellet effectiveness factor $\eta_{\text{exo}} \in [0.20, 1.00]$ on co-current TCR performance (**Table 6**), alongside the effect of $5\text{ mol}\%\ \text{H}_2$ co-feed on shell conversion (**Table 7**). Furthermore, because the low-pressure annular shell gas exhibits substantially lower convective conductance than the high-pressure $\text{H}_2$-rich tube syngas, shell-side heat transfer accounts for **$64.2\text{--}69.4\%$ of total wall thermal resistance** ($1/U$, Eq. (6)) at the NSGA-II TCR knee point (and $73.4\text{--}78.0\%$ in the baseline co-current configuration). To quantify epistemic uncertainty in empirical annular packed-bed heat transfer ($Nu_{w,o}$ and $L_{\text{eff,ann}}$), **Table 8** reports a $\pm 30\%$ perturbation sweep multiplying the shell-side effective heat-transfer coefficient $h_{o,\text{eff}}$ ($0.70\times, 1.00\times, 1.30\times$) evaluated directly at the NSGA-II TCR knee point ($F_{\text{exo},0} = 0.640\text{ mol/s}$, $\eta_{\text{exo}} = 0.35$).

**Table 6.** Parametric sensitivity of co-current TCR performance to tube catalyst effectiveness factor $\eta_{\text{exo}}$ (constant effectiveness factor mode, $F_{\text{exo},0} = 0.640\text{ mol/s}$).

| Pellet Effectiveness $\eta_{\text{exo}}$ (-) | $\text{CO}_2$ Conversion (%) | $\text{C}_6\text{H}_{12}$ Conversion (%) | Net MeOH Yield (%) | Peak Bulk Temp $T_{\text{max,exo}}$ (K) |
| :---: | :---: | :---: | :---: | :---: |
| $0.20$ | $15.11\%$ | $7.78\%$ | $16.10\%$ | $514.0\text{ K}$ |
| $0.35$ | $22.28\%$ | $13.95\%$ | $29.17\%$ | $531.5\text{ K}$ |
| $0.50$ | $23.53\%$ | $16.05\%$ | $31.73\%$ | $536.7\text{ K}$ |
| $0.70$ | $23.98\%$ | $16.87\%$ | $32.64\%$ | $541.4\text{ K}$ |
| $1.00$ | $24.23\%$ | $17.30\%$ | $33.12\%$ | $545.6\text{ K}$ |

**Table 7.** Effect of $5\text{ mol}\%$ $\text{H}_2$ shell co-feed on co-current TCR conversion and thermal profile.

| Shell Feed Specification | $\text{C}_6\text{H}_{12}$ Conversion (%) | Net MeOH Yield (%) | Peak Bulk Temp $T_{\text{max,exo}}$ (K) |
| :--- | :---: | :---: | :---: |
| **Pure Cyclohexane ($y_{\text{H}_2,0} = 0.00$)** | $13.67\%$ | $28.78\%$ | $528.6\text{ K}$ |
| **Production Co-Feed ($95\%\text{ C}_6\text{H}_{12} / 5\%\text{ H}_2$)** | $13.95\%$ | $29.17\%$ | $531.5\text{ K}$ |

**Table 8.** Sensitivity of the NSGA-II TCR knee point to $\pm 30\%$ scaling perturbations on the overall shell-side effective heat-transfer coefficient $h_{o,\text{eff}}$ ($F_{\text{exo},0} = 0.640\text{ mol/s}$, constant effectiveness factor $\eta_{\text{exo}} = 0.35$).

| Shell $h_{o,\text{eff}}$ Scaling Factor | Mean $\bar{U}$ ($\text{W/(m}^2\cdot\text{K)}$) | Wall Heat $Q_{\text{wall}}$ ($\text{MW}_{\text{th}}$) | Net MeOH Yield (%) | $\text{C}_6\text{H}_{12}$ Conv. (%) | Peak Bulk $T_{\text{max,exo}}$ (K) | Peak Centerline $T_{\text{cl,max}}$ (K) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.70\times$ | $195.5$ | $6.45\text{ MW}_{\text{th}}$ | $31.02\%$ | $11.48\%$ | $532.3\text{ K}$ | $533.9\text{ K}$ |
| $1.00\times$ (baseline) | $250.8$ | $6.47\text{ MW}_{\text{th}}$ | $30.68\%$ | $11.51\%$ | $528.6\text{ K}$ | $530.1\text{ K}$ |
| $1.30\times$ | $295.7$ | $6.44\text{ MW}_{\text{th}}$ | $30.33\%$ | $11.44\%$ | $526.5\text{ K}$ | $528.3\text{ K}$ |

**Table 8** demonstrates that while $\pm 30\%$ variations scaling $h_{o,\text{eff}}$ noticeably shift $\bar{U}$, coupled wall heat transfer $Q_{\text{wall}}$, peak catalyst temperature ($T_{\text{max,exo}}$, $T_{\text{cl,max}}$), and endothermic cyclohexane conversion $X_{\text{CH}}$, the single-pass methanol yield remains tightly bounded below both the optimized CMR and the OTP ceiling established in Section 5.1—confirming that our central thermodynamic-ceiling and process-energy conclusions are robust against shell-side heat transfer correlation uncertainty.

![Figure 6: Four-Panel Parametric Sensitivity Analysis](figures/sensitivity_analysis.png)

*Figure 6.* Four-panel parametric sensitivity analysis (constant effectiveness factor mode, $F_{\text{exo},0} = 0.640\text{ mol/s}$): (a) tube inlet temperature $T_{\text{exo},0}$ sweep; (b) shell feed flow rate $F_{\text{endo},0}$ sweep; (c) pellet effectiveness factor $\eta_{\text{exo}} \in [0.20, 1.00]$ sweep; and (d) $\pm 30\%$ scaling perturbation on the overall shell-side effective heat-transfer coefficient $h_{o,\text{eff}}$ at the NSGA-II knee point showing net methanol yield vs. peak bulk temperature $T_{\text{max,exo}}$ relative to the optimized CMR yield ($31.27\%$) and $535.0\text{ K}$ Cu sintering ceiling.

---

## 6. Plant Battery-Limit Energy, Separation Accounting & Industrial Operability

A rigorous First-Law process-energy comparison must evaluate **all** energy streams crossing the plant battery limits while strictly preserving thermodynamic energy-quality boundaries: **external heating duties ($\text{MW}_{\text{th}}$)**, **cooling-water heat rejection ($\text{MW}_{\text{cw}}$)**, and **electrical shaft work ($\text{MW}_e$)** are reported in separate sections of **Table 9** (and visualized in **Figure 4a**) and are **never** summed across distinct energy qualities.

**Table 9.** First-Law battery-limit energy, Problem Table Algorithm (PTA) FEHE pinch integration ($\Delta T_{\min} = 15\text{ K}$) [14], cooling-water, and electrical shaft work audit comparing the optimized CMR and the NSGA-II TCR knee point.

| Battery-Limit Energy / Utility Stream (First-Law Grade) | Optimized CMR | TCR NSGA-II Knee Point | Engineering Basis & Impact |
| :--- | :---: | :---: | :--- |
| **External Heating & Steam-Credit Streams ($\text{MW}_{\text{th}}$)** | | | *Consistent thermal-heating basis only* |
| **Syngas Sensible Preheating ($298.15\text{ K} \to T_{\text{exo},0}$)** | $13.28\text{ MW}_{\text{th}}$ | $13.53\text{ MW}_{\text{th}}$ | High-pressure syngas feed preheating |
| **Cyclohexane Vaporization & Preheating** | $0.00\text{ MW}_{\text{th}}$ | $11.47\text{ MW}_{\text{th}}$ | Mixture $T_{\text{bp}}/T_{\text{dew}} = 394.4/392.3\text{ K}$ at $P_{\text{endo},0}$; Watson $\Delta H_{\text{vap}} = 27.76\text{ kJ/mol}$ |
| **Total Upstream Feed Conditioning Duty** | **$13.28\text{ MW}_{\text{th}}$** | **$25.00\text{ MW}_{\text{th}}$** | External feed heating input (baseline TCR: $18.95\text{ MW}_{\text{th}}$) |
| **Downstream Extractive Distillation Reboiler** | $0.00\text{ MW}_{\text{th}}$ | **$31.09\text{ MW}_{\text{th}}$** | Total $\text{C}_6$ feed ($\text{C}_6\text{H}_6 + \text{C}_6\text{H}_{12}$) at $2.0\text{ MJ/kg}_{\text{C}_6}$ benchmark [7,8] |
| **CMR Boiling-Water Steam Generation Credit** | **$-6.11\text{ MW}_{\text{th}}$** | $0.00\text{ MW}_{\text{th}}$ | Exportable MP steam at $40.00\text{ bar}$ (baseline CMR: $4.20\text{ MW}_{\text{th}}$) |
| **Net External Heating Duty (Unpinched)** | **$7.17\text{ MW}_{\text{th}}$** | **$56.08\text{ MW}_{\text{th}}$** | Unpinched TCR heating penalty vs. CMR: **$+48.91\text{ MW}_{\text{th}}$** |
| **PTA FEHE Pinch Heat Recovery ($\Delta T_{\min} = 15\text{ K}$)** | $-12.19\text{ MW}_{\text{th}}$ | $-18.63\text{ MW}_{\text{th}}$ | Coupled hot-vs-cold PTA cascade (avoids heat–cold double-counting) |
| **Pinched Net External Heating Duty** | **$-5.02\text{ MW}_{\text{th}}$** | **$37.45\text{ MW}_{\text{th}}$** | Pinched TCR heating penalty vs. pinched CMR: **$+42.48\text{ MW}_{\text{th}}$** |
| **Internal Wall Transfer & Cooling-Water Duties ($\text{MW}_{\text{cw}}$)** | | | *Not summed into $\text{MW}_{\text{th}}$ heating duty* |
| **Reaction-Zone Wall Heat Transfer / Cooling** | $6.11\text{ MW}_{\text{th}}$ (boiling jacket) | **$0.0\text{ kW}$** ($6.47\text{ MW}_{\text{th}}$ *in situ*) | Core heat transfer across $2962$ tube walls |
| **Downstream Flash Condenser CW (Unpinched)** | $17.37\text{ MW}_{\text{cw}}$ | Tube $17.07$ / Shell $12.38\text{ MW}_{\text{cw}}$ | Total unpinched cooling to $308.15\text{ K}$ |
| **First-Law Pinched Net Flash Cooling CW (PTA)** | **$5.18\text{ MW}_{\text{cw}}$** | **$10.82\text{ MW}_{\text{cw}}$** | Exact cold-utility minimum after FEHE cascade ($\Delta H_{\text{hot}} - Q_{\text{FEHE}}$) |
| **Electrical Shaft Work ($\text{MW}_e$)** | | | *High-grade work; not summed into $\text{MW}_{\text{th}}$* |
| **Hydrogen PSA Compression Work (Isothermal Pure-$\text{H}_2$)** | $0.00\text{ MW}_e$ | **$0.67\text{ MW}_e$** | Isothermal compression of net produced $\text{H}_2$ ($P_{\text{shell,out}} \to 20\text{ bar}$, $313.15\text{ K}$, $\eta_{\text{iso}} = 0.75$) |
| **Hydrogen PSA Compression Work (3-Stage Adiabatic)** | $0.00\text{ MW}_e$ | **$0.89$ dry / $1.06\text{ MW}_e$ wet** | 3-stage adiabatic ($\gamma = 1.405$, $\eta_{\text{isen}} = 0.75$) on total $\text{H}_2$ vs. wet $\text{C}_6$-slip stream ($7.67\%$ slip) |

### 6.1 Candid First-Law Process-Energy and Engineering Framing
1. **The Steam-Credit vs. Azeotrope Penalty:** Notably, the *in situ* coupled wall heat transferred inside the TCR ($6.47\text{ MW}_{\text{th}}$) approximately matches the foregone CMR boiling-water steam credit ($6.11\text{ MW}_{\text{th}}$), so the unpinched net external heating penalty ($+48.91\text{ MW}_{\text{th}}$ in **Table 9**) arises fundamentally from cyclohexane vaporization/preheating and downstream benzene–cyclohexane extractive distillation. Because shell discharge pressure ($P_{\text{shell,out}} = 1.24\text{ bar}$ at $\sim 515.8\text{ K}$) corresponds to an equilibrium conversion bound near $19.7\%$ whereas the required $P_{\text{endo},0} = 2.97\text{ bar}$ inlet pressure (forced to overcome the $1.73\text{ bar}$ Ergun drop) suppresses early Le Chatelier equilibrium driving forces ($2.0\%$ equilibrium limit at $478.3\text{ K}$), the shell reaches only $X_{\text{CH}} = 11.51\%$ exit conversion under coupled heat-transfer and kinetic limits—leaving **$88.49\%$** of the cyclohexane feed unconverted. Breaking the close-boiling benzene–cyclohexane azeotrope ($\Delta T_{\text{bp}} = 0.6\text{ K}$) requires extractive distillation plus solvent recovery. While Qin et al. [7] investigate control and design of benzene–cyclohexane extractive distillation using sulfolane as entrainer and Sun et al. [8] develop extractive dividing-wall column configurations for benzene–cyclohexane separation using furfural as entrainer, we adopt **$2.0\text{ MJ/kg}_{\text{C}_6}$** ($1.5\text{--}2.5\text{ MJ/kg}_{\text{C}_6}$ sensitivity range) as a transparent engineering process benchmark on the **total $\text{C}_6$ liquid mixture mass flow** entering separation, yielding $31.09\text{ MW}_{\text{th}}$ (range $23.32\text{--}38.86\text{ MW}_{\text{th}}$), alongside $11.47\text{ MW}_{\text{th}}$ of pressure-dependent cyclohexane vaporization/preheating ($T_{\text{bp}} = 394.4\text{ K}$, $T_{\text{dew}} = 392.3\text{ K}$ from PR-EOS VLE, Watson $\Delta H_{\text{vap}} = 27.76\text{ kJ/mol}$). Applying formal PTA cascade integration ($\Delta T_{\min} = 15\text{ K}$) recovers $12.19\text{ MW}_{\text{th}}$ on CMR (making CMR a net external heat exporter at $-5.02\text{ MW}_{\text{th}}$ with $5.18\text{ MW}_{\text{cw}}$ residual cooling) and $18.63\text{ MW}_{\text{th}}$ on TCR (reducing flash cooling from $29.45$ to $10.82\text{ MW}_{\text{cw}}$ while retaining $37.45\text{ MW}_{\text{th}}$ external heating demand—a **$+42.48\text{ MW}_{\text{th}}$ pinched heating penalty**). Furthermore, Raoult's Law flash equilibrium at $308.15\text{ K}$ and $1.24\text{ bar}$ gives $7.67\%$ $\text{C}_6$ vapor slip in the off-gas, increasing 3-stage adiabatic PSA compression ($P_{\text{shell,out}} \to 20.0\text{ bar}$) from $0.67\text{ MW}_e$ (pure-$\text{H}_2$ isothermal bound) to $0.89\text{ MW}_e$ (dry co-feed $\text{H}_2$) and $1.06\text{ MW}_e$ (wet $\text{C}_6$-laden off-gas).
2. **Co-Product Valuation Requirement:** Consequently, methanol–cyclohexane thermal coupling is financially viable *only* when the market premium for co-produced benzene ($156.67\text{ t/d}$) and reformate-derived hydrogen ($12.13\text{ t/d}$ within an $\text{H}_2$-rich reformate stream containing $28.46\text{ mol}\%\ \text{H}_2$) outweighs the lost steam credit, extractive distillation opex/capex, and added shell-and-tube mechanical complexity. Note that this coproduct hydrogen originates from hydrocarbon dehydrogenation and represents fossil/LOHC-carrier hydrogen rather than renewable electrolytic hydrogen unless bio-derived cyclohexane is sourced.

### 6.2 Industrial Operability, Model Validity, and Scope Limitations
Beyond steady-state First-Law energy accounting, commercial deployment of a methanol–cyclohexane TCR faces decisive mechanical, operational, and modeling constraints:

1. **Catalyst Turnaround & Precious-Metal CAPEX:** Filling the $2962$ triangular-pitch annular shell unit cells ($A_{\text{shell}} = 1.2566 \times 10^{-3}\text{ m}^2$, $L = 7.022\text{ m}$, assumed $\rho_{b,\text{endo}} = 1077.0\text{ kg/m}^3$) requires a dynamic shell $\text{Pt/Al}_2\text{O}_3$ catalyst charge of **$28.15\text{ tonnes}$**. At commercial dehydrogenation loadings of $0.3\text{--}1.0\text{ wt}\%\text{ Pt}$, this corresponds to **$84.4\text{--}281.5\text{ kg}$ of metallic platinum** locked inside a single reactor shell—representing a multi-million-dollar precious-metal working-capital inventory absent in boiling-water CMRs. Moreover, commercial $\text{Cu/ZnO/Al}_2\text{O}_3$ (typical 3–5 year life) and $\text{Pt/Al}_2\text{O}_3$ (periodic oxidative decoking/regeneration) exhibit mismatched deactivation schedules, necessitating complex mechanical tube-bundle unloading, vacuum catalyst extraction, and shell repacking without inducing packing maldistribution.
2. **Process Control, Startup Sequencing & High-$\Delta P$ Safety Interlocks:** Unlike a boiling-water Lurgi jacket—whose saturation temperature is self-regulating via steam-drum pressure—a TCR couples two chemically and economically distinct production loops without an independent reaction-zone heat sink. Startup requires synchronized preheating of both streams and careful light-off sequencing to prevent copper thermal runaway if endothermic shell flow trips or loses vaporization feed. Equally critical, the $\sim 75\text{ bar}$ tube-to-shell differential pressure creates an acute process-safety and catalyst-integrity hazard: even a minor tube-wall pinhole leak injects high-pressure $\text{CO}$-bearing syngas directly into the low-pressure shell, instantaneously poisoning the $\text{Pt/Al}_2\text{O}_3$ bed via strong $\text{CO}$ chemisorption and risking rapid shell over-pressurization unless protected by fast-acting pressure-relief headers and emergency isolation interlocks.
3. **Model Validity and Scope Boundaries:** Four deliberate modeling boundaries bound the interpretation of these results:
   - *(i) Constant lumped effectiveness factor vs. 2D dusty-gas pellet transport:* Production runs apply a constant lumped $\eta_{\text{exo}} = 0.35$ rather than solving coupled non-isothermal Stefan–Maxwell/dusty-gas pellet equations at every axial node. While our $\eta_{\text{exo}} \in [0.20, 1.00]$ sensitivity sweep (**Table 6**), dual-$\eta$ OTP ceilings ($\eta = 0.35, 1.00$, **Table 3**), and dynamic Thiele diagnostics bracket the full kinetic envelope, spatially varying intrapellet concentration gradients in a 2D heterogeneous model could slightly shift local hotspot shapes.
   - *(ii) Itoh [6] shell kinetic extrapolation:* The Itoh [6] dehydrogenation rate parameters were originally fitted near $423\text{--}523\text{ K}$ and $101.3\text{ kPa}$; applying them at $2.0\text{--}3.0\text{ bar}$ and up to $\sim 535\text{ K}$ extrapolates beyond the original experimental pressure–temperature envelope, although thermodynamic reversibility is strictly preserved via NIST-anchored Kirchhoff $K_p(T)$ [5].
   - *(iii) Annular wall-channeling voidage effect on Ergun $\Delta P_{\text{shell}}$:* In the narrow triangular-pitch annular gap ($D_{h,\text{ann}} / d_p = 4.5$), geometric wall-packing disruption elevates near-wall voidage toward $\varepsilon \approx 0.45$, lowering $\mathcal{R}_{\text{lift}}$ from $2.33$ to $1.38$ (at fixed skeletal pellet density $\rho_p$)—confirming hold-down grids remain required.
   - *(iv) Single-pass fixed-inlet scope vs. closed recycle loop & plant-data validation:* This study benchmarks single-pass reactors at strictly fixed syngas inlet conditions ($F_{\text{exo},0} = 0.640\text{ mol/s}$) rather than a closed methanol synthesis recycle loop ($3:1\text{--}5:1$ recycle ratio). Likewise, kinetic parameters follow published VBF [1] and Graaf et al. [2] models rather than parameters refitted to proprietary commercial plant data.

---

## 7. Conclusions

1. **Benchmark Forensics Resolve Published Discrepancies:** Re-examining Khademi et al. [3] uncovers critical typographical errors in their printed Table 1 methanol kinetic parameters ($E_{a,1}$ off by $50\text{ kJ/mol}$, RWGS pre-exponential off by $10^5$) and Table 4 cyclohexane equilibrium temperature sensitivity (printed $B = +3190\text{ K}$ vs. NIST-anchored van 't Hoff slope $-24703.9\text{ K}$), alongside a $+3.57\text{ pp}$ gross-yield offset in Eq. (20). Transparent dual reporting of gross and net $\text{CO}_x$ yields alongside authentic Graaf Thiele effectiveness diagnostics ($\bar{\eta}_{\text{tube}} = 0.965$, $\bar{\eta}_{\text{shell}} = 0.418$) is essential for reproducible benchmarking.
2. **Optimized Conventional Reactors Already Match the $535\text{ K}$ OTP Ceilings:** Under commercial intrapellet diffusion resistance ($\eta_{\text{exo}} = 0.35$) and equal throughput ($0.640\text{ mol/s}$), the 5-node L-BFGS-B Optimal Temperature Profile establishes single-pass net yield ceilings of $31.09\%$ (centerline-constrained) and $31.52\%$ (bulk-constrained). A properly optimized boiling-water CMR already achieves $31.27\%$ net yield ($229.76\text{ t/d}$)—trailing bulk OTP by $0.25\text{ pp}$ and beating the $528.37\text{ K}$ isothermal tube by $+0.22\text{ pp}$. Meanwhile, converged $80 \times 60$ NSGA-II co-current TCR optimization achieves $30.68\%$ at the knee (max-MeOH extreme $31.19\%$), and counter-current TCR yields $0/17$ feasible points inside the design box ($\min T_{\text{rad,max}} = 549.39\text{ K}$).
3. **First-Law Battery-Limit Accounting & PTA Pinch Overturn "Zero-Utility" Claims:** Separating heating duties ($\text{MW}_{\text{th}}$), cooling-water rejection ($\text{MW}_{\text{cw}}$), and electrical shaft work ($\text{MW}_e$) reveals that *in situ* coupled wall heat ($6.47\text{ MW}_{\text{th}}$) approximately offsets the CMR's MP steam credit ($6.11\text{ MW}_{\text{th}}$ at $40.00\text{ bar}$). After PTA FEHE pinch integration ($\Delta T_{\min} = 15\text{ K}$), the CMR becomes a net heat exporter (**$-5.02\text{ MW}_{\text{th}}$**, $5.18\text{ MW}_{\text{cw}}$) whereas the TCR retains **$37.45\text{ MW}_{\text{th}}$** external heating ($+42.48\text{ MW}_{\text{th}}$ penalty, $10.82\text{ MW}_{\text{cw}}$), $0.89\text{--}1.06\text{ MW}_e$ adiabatic PSA work, and $84.4\text{--}281.5\text{ kg}$ Pt inventory.
4. **Radial Centerline Screening & Shell Bed-Lifting Hydraulics:** Dynamic Bauer–Schlünder dispersion ($k_{er,\text{mean}} = 8.56\text{ W/(m}\cdot\text{K)}$ in CMR; $8.57\text{ W/(m}\cdot\text{K)}$ in TCR knee) satisfies the $535.0\text{ K}$ 1D radial screening limit in both optimized designs, while ASME SA-213 T22 operating hoop stresses stay safely compliant ($37.08\text{ MPa}$ operating / $76.16\text{ MPa}$ upset CMR; $75.5\text{ MPa}$ TCR knee). Shell hydraulic auditing against static bed weight ($P_{\text{bed}} = 0.742\text{ bar}$) gives $\mathcal{R}_{\text{lift}} = 2.33$ at bulk $\varepsilon = 0.40$ and **$1.38$** under fixed-$\rho_p$ wall-channeling ($\varepsilon = 0.45$), requiring hold-down grids or downflow shells.
5. **Dual Real-Gas Peng–Robinson EOS Audit:** Evaluating full-fugacity PR-EOS ($f_i = \phi_i p_i$, $k_{ij} = 0.0$) with complete departure-enthalpy and pressure-work closure boosts yields via water-inhibition relief across both CMR and TCR; constrained back inside $T_{\text{rad,max}} \le 535.0\text{ K}$, CMR reaches **$33.55\%$** ($+2.28\text{ pp}$) versus **$33.31\%$** ($T_{\text{cl,max}} = 534.38\text{ K}$) for the TCR knee, strictly preserving CMR parity.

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
2. Graaf, G. H., Stamhuis, E. J., & Beenackers, A. A. C. M. (1988). Kinetics of low-pressure methanol synthesis. *Chemical Engineering Science*, 43(12), 3185–3195.
3. Khademi, M. H., Setoodeh, P., Rahimpour, M. R., & Jahanmiri, A. (2009). Optimization of methanol synthesis and cyclohexane dehydrogenation in a thermally coupled reactor using differential evolution (DE) method. *International Journal of Hydrogen Energy*, 34(16), 6930–6944.
4. Froment, G. F., Bischoff, K. B., & De Wilde, J. (2011). *Chemical Reactor Analysis and Design* (3rd ed.). John Wiley & Sons.
5. NIST Chemistry WebBook, NIST Standard Reference Database Number 69. National Institute of Standards and Technology, Gaithersburg, MD.
6. Itoh, N. (1987). A membrane reactor using palladium. *AIChE Journal*, 33(9), 1576–1578.
7. Qin, J., Ye, Q., Xiong, X., & Li, N. (2013). Control of benzene–cyclohexane separation system via extractive distillation using sulfolane as entrainer. *Industrial & Engineering Chemistry Research*, 52(31), 10754–10766.
8. Sun, L., Wang, Q., Li, L., Zhai, J., & Liu, Y. (2014). Design and control of extractive dividing wall column for separating benzene/cyclohexane mixtures. *Industrial & Engineering Chemistry Research*, 53(19), 8120–8131.
9. Bauer, R., & Schlünder, E. U. (1978). Effective radial thermal conductivity of packings in gas flow. Part I & II. *International Chemical Engineering*, 18(1–2), 181–204.
10. Dixon, A. G. (1996). An improved equation for the overall heat transfer coefficient in packed beds. *Chemical Engineering and Processing: Process Intensification*, 35(4/5), 323–331.
11. Ergun, S. (1952). Fluid flow through packed columns. *Chemical Engineering Progress*, 48, 89–94.
12. Eisfeld, B., & Schnitzlein, K. (2001). The influence of confining walls on the pressure drop in packed beds. *Chemical Engineering Science*, 56(14), 4321–4329.
13. Peng, D.-Y., & Robinson, D. B. (1976). A new two-constant equation of state. *Industrial & Engineering Chemistry Fundamentals*, 15(1), 59–64.
14. Linnhoff, B., Townsend, D. W., Boland, D., Hewitt, G. F., Thomas, B. E. A., Guy, A. R., & Marsland, R. H. (1982). *A User Guide on Process Integration for the Efficient Use of Energy*. Institution of Chemical Engineers, Rugby.
15. American Society of Mechanical Engineers (ASME). (2021). *Boiler and Pressure Vessel Code, Section VIII, Division 1 & Section II, Part D*.
16. Wagner, W., & Pruß, A. (2002). The IAPWS formulation 1995 for the thermodynamic properties of ordinary water substance for general and scientific use. *Journal of Physical and Chemical Reference Data*, 31(2), 387–535.
17. Wassiljewa, A. (1904). Wärmeleitung in Gasgemischen. *Physikalische Zeitschrift*, 5, 737–742.
18. Mason, E. A., & Saxena, S. C. (1958). Approximate formula for the thermal conductivity of gas mixtures. *The Physics of Fluids*, 1(5), 361–369.
19. Wilke, C. R. (1950). A viscosity equation for gas mixtures. *The Journal of Chemical Physics*, 18(4), 517–519.
20. Li, C.-H., & Finlayson, B. A. (1977). Heat transfer in packed beds—a reevaluation. *Chemical Engineering Science*, 32(9), 1055–1066.
21. Van Heerden, C. (1953). Autothermic processes: Properties and reactor design. *Industrial & Engineering Chemistry*, 45(6), 1242–1247.
22. Deb, K., Pratap, A., Agarwal, S., & Meyarivan, T. (2002). A fast and elitist multiobjective genetic algorithm: NSGA-II. *IEEE Transactions on Evolutionary Computation*, 6(2), 182–197.
