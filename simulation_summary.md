# Thermally Coupled Reactor (TCR) Simulation Performance Summary

Generated directly from `simulation_results.json` via the `tcr/` package.

| Performance Indicator | CMR Baseline | CMR Optimized | TCR Co-Current | TCR Counter-Current | TCR NSGA-II Optimum |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Gross MeOH Yield Eq. (28) (%)** | 24.34% | 34.84% | 32.75% | 33.40% | **34.26%** |
| **Net COx MeOH Yield (%)** | 20.77% | 31.27% | 29.17% | 29.83% | **30.68%** |
| **Methanol Production (mol/s)** | 55.12 | 82.99 | 77.43 | 79.17 | **81.43** |
| **Methanol Production (ton/day)** | 152.59 | 229.76 | 214.35 | 219.16 | **225.44** |
| **CO₂ Conversion (%)** | 15.12% | 22.35% | 22.28% | 20.87% | **21.64%** |
| **Total COx Conversion (%)** | 20.77% | 31.27% | 29.17% | 29.83% | **30.68%** |
| **Cyclohexane Conversion (%)** | N/A | N/A | 13.95% | 19.67% | **11.51%** |
| **Benzene Production (mol/s)** | 0.00 | 0.00 | 15.70 | 22.14 | **23.21** |
| **Benzene Production (ton/day)** | 0.00 | 0.00 | 105.95 | 149.45 | **156.67** |
| **Coproduced H₂ Rate (mol/s)** | 0.00 | 0.00 | 47.10 | 66.43 | **69.64** |
| **Coproduced H₂ Rate (ton/day)** | 0.00 | 0.00 | 8.20 | 11.57 | **12.13** |
| **Peak Bulk Temperature (K)** | 507.14 | 531.92 | 531.55 | 551.23 | **528.63** |
| **Peak Centerline Temperature (K)** | 508.60 | 534.98 | 532.39 | 552.75 | **530.11** |
| **Tube Pressure Drop (bar)** | 0.37 | 0.38 | 0.38 | 0.39 | **0.38** |
| **Shell Pressure Drop (bar)** | N/A | N/A | 0.54 | 0.62 | **1.73** |
| **Shell Exit Pressure (bar)** | N/A | N/A | 1.96 | 1.88 | **1.24** |
| **Bed-Lifting Ratio (dP_shell/P_bed)** | N/A | N/A | 0.73 | 0.84 | **2.33** |
| **Syngas Feed Rate (mol/s)** | 0.640 | 0.640 | 0.640 | 0.640 | **0.640** |
| **Reaction Cooling Utility Required** | Boiling Water (4.20 MW) | Boiling Water (6.11 MW) | **0.0 kW (Autothermal)** | **0.0 kW (Autothermal)** | **0.0 kW (Autothermal)** |
