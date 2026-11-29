# Thermally Coupled Reactor (TCR) Simulation Performance Summary

Generated from Single Source of Truth architecture (`tcr/` package).

| Performance Indicator | CMR Baseline | CMR Optimized | TCR Co-Current | TCR Counter-Current | TCR NSGA-II Optimum |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Methanol Gross Yield (Eq. 28, %)** | 24.34% | 34.84% | 32.94% | 33.18% | **33.78%** |
| **Methanol Net COx Yield (%)** | 20.77% | 31.27% | 29.37% | 29.61% | **30.21%** |
| **Methanol Production (mol/s)** | 55.12 | 82.99 | 77.95 | 78.59 | **80.18** |
| **Methanol Production (ton/day)** | 152.59 | 229.76 | 215.79 | 217.57 | **221.96** |
| **CO₂ Conversion (%)** | 15.12% | 22.35% | 22.54% | 21.17% | **21.68%** |
| **Total COx Conversion (%)** | 20.77% | 31.27% | 29.37% | 29.61% | **30.21%** |
| **Cyclohexane Conversion (%)** | N/A | N/A | 13.79% | 18.41% | **11.12%** |
| **Benzene Production (mol/s)** | 0.00 | 0.00 | 15.53 | 20.72 | **20.91** |
| **Benzene Production (ton/day)** | 0.00 | 0.00 | 104.78 | 139.82 | **141.11** |
| **Coproduced H₂ Rate (mol/s)** | 0.00 | 0.00 | 46.58 | 62.15 | **62.72** |
| **Coproduced H₂ Rate (ton/day)** | 0.00 | 0.00 | 8.11 | 10.83 | **10.92** |
| **Peak Bulk Temperature (K)** | 507.14 | 531.92 | 533.45 | 551.46 | **528.32** |
| **Peak Centerline Temperature (K)** | 508.60 | 534.99 | 534.36 | 552.87 | **529.57** |
| **Tube Pressure Drop (bar)** | 0.37 | 0.38 | 0.38 | 0.39 | **0.38** |
| **Shell Pressure Drop (bar)** | N/A | N/A | 0.54 | 0.61 | **1.50** |
| **Shell Exit Pressure (bar)** | N/A | N/A | 1.96 | 1.89 | **1.34** |
| **Bed-Lifting Ratio (dP_shell/P_bed)** | N/A | N/A | 0.73 | 0.82 | **2.03** |
| **Syngas Feed Rate (mol/s)** | 0.640 | 0.640 | 0.640 | 0.640 | **0.640** |
| **Reaction Cooling Utility Required** | Boiling Water (4.20 MW) | Boiling Water (6.13 MW) | **0.0 kW (Autothermal)** | **0.0 kW (Autothermal)** | **0.0 kW (Autothermal)** |
