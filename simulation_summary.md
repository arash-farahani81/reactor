# Thermally Coupled Reactor (TCR) Simulation Performance Summary

Generated from Single Source of Truth architecture (`tcr/` package).

| Performance Indicator | CMR Baseline | CMR Optimized | TCR Co-Current | TCR Counter-Current | TCR NSGA-II Optimum |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Methanol Single-Pass Yield (%)** | 24.44% | 34.26% | 32.41% | 32.27% | **33.41%** |
| **Methanol Production (mol/s)** | 55.39 | 81.45 | 76.53 | 76.16 | **79.19** |
| **Methanol Production (ton/day)** | 153.35 | 225.49 | 211.86 | 210.84 | **219.23** |
| **CO₂ Conversion (%)** | 15.19% | 21.59% | 22.70% | 21.29% | **21.98%** |
| **Total COx Conversion (%)** | 20.87% | 30.69% | 28.83% | 28.70% | **29.84%** |
| **Cyclohexane Conversion (%)** | N/A | N/A | 12.22% | 16.31% | **9.74%** |
| **Benzene Production (mol/s)** | 0.00 | 0.00 | 13.75 | 18.36 | **18.25** |
| **Benzene Production (ton/day)** | 0.00 | 0.00 | 92.81 | 123.89 | **123.18** |
| **Coproduced H₂ Rate (mol/s)** | 0.00 | 0.00 | 41.25 | 55.07 | **54.76** |
| **Coproduced H₂ Rate (ton/day)** | 0.00 | 0.00 | 7.19 | 9.59 | **9.54** |
| **Peak Bed Temperature (K)** | 507.06 | 530.00 | 535.89 | 553.44 | **530.07** |
| **Tube Pressure Drop (bar)** | 0.46 | 0.46 | 0.47 | 0.48 | **0.46** |
| **Shell Pressure Drop (bar)** | N/A | N/A | 0.66 | 0.75 | **1.76** |
| **Shell Exit Pressure (bar)** | N/A | N/A | 1.84 | 1.75 | **1.23** |
| **Syngas Feed Rate (mol/s)** | 0.640 | 0.640 | 0.640 | 0.640 | **0.640** |
| **Reaction Cooling Utility Required** | Boiling Water (4.21 MW) | Boiling Water (6.98 MW) | **0.0 kW (Autothermal)** | **0.0 kW (Autothermal)** | **0.0 kW (Autothermal)** |
