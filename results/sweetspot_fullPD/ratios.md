# Seed-matched ratios of PD - healthy raw beta profiles, full PD vs reduced state
(results/sweetspot_fullPD/analyze_fullPD.py; same definitions as results/sweetspot/ratio_analysis.py)

R_s(x) = Delta_num,s(x) / Delta_den,s(x), Delta = PD - healthy raw beta cross-power profile (kernel sigma 0.12), seed matched. Rate ratio = PD rate profile ratio. x = 1 is labelled dorsolateral (an assumption).

| ratio | state | seeds | max (x) | seed maxima | ventral end -> dorsal end (mean) | ends per seed | min-max | dorsal/ventral (seeds) | rate ratio d/v | corr(beta ratio, rate ratio) mean profile (seeds) |
|---|---|---|---|---|---|---|---|---|---|---|
| topography F-P / F-PT1 (Pvalb) | reduced | 3 | 0.95 | 0.95, 0.95, 0.95 | 1.12 -> 5.87 | 1.09->6.13; 1.09->5.83; 1.17->5.66 | 1.12-5.87 | 5.26 (5.60, 5.37, 4.85) | 1.35 | 1.00 (1.00, 1.00, 1.00) |
| topography F-P / F-PT1 (Pvalb) | full PD | 3 | 0.95 | 0.95, 0.95, 0.95 | 0.99 -> 5.64 | 1.02->6.18; 1.13->4.87; 0.84->5.88 | 0.99-5.64 | 5.67 (6.08, 4.31, 7.00) | 1.09 | 0.99 (0.97, 1.00, 0.99) |
| composition F-P / F-U (T3b 180) | reduced | 3 | 0.90 | 0.85, 0.80, 0.95 | 0.95 -> 1.05 | 0.90->1.04; 1.00->1.04; 0.94->1.08 | 0.95-1.05 | 1.11 (1.15, 1.04, 1.14) | 1.11 | 0.99 (0.90, 0.94, 0.97) |
| composition F-P / F-U (T3b 180) | full PD | 3 | 0.50 | 0.95, 0.40, 0.60 | 0.93 -> 1.00 | 0.99->1.00; 1.02->1.00; 0.79->1.01 | 0.91-1.03 | 1.08 (1.01, 0.98, 1.28) | 1.05 | 0.76 (0.43, -0.36, 0.82) |

## Profiles (seed mean)

| ratio | state | 0.05 | 0.10 | 0.15 | 0.20 | 0.25 | 0.30 | 0.35 | 0.40 | 0.45 | 0.50 | 0.55 | 0.60 | 0.65 | 0.70 | 0.75 | 0.80 | 0.85 | 0.90 | 0.95 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| topography F-P / F-PT1 (Pvalb) | reduced | 1.12 | 1.16 | 1.23 | 1.32 | 1.44 | 1.60 | 1.82 | 2.10 | 2.45 | 2.86 | 3.33 | 3.81 | 4.27 | 4.68 | 5.03 | 5.32 | 5.55 | 5.73 | 5.87 |
| topography F-P / F-PT1 (Pvalb), rate ratio | reduced | 1.03 | 1.03 | 1.04 | 1.05 | 1.06 | 1.07 | 1.10 | 1.12 | 1.15 | 1.18 | 1.21 | 1.25 | 1.28 | 1.30 | 1.33 | 1.35 | 1.37 | 1.38 | 1.39 |
| topography F-P / F-PT1 (Pvalb) | full PD | 0.99 | 1.01 | 1.04 | 1.09 | 1.17 | 1.29 | 1.46 | 1.70 | 1.98 | 2.33 | 2.71 | 3.12 | 3.54 | 3.94 | 4.33 | 4.69 | 5.03 | 5.34 | 5.64 |
| topography F-P / F-PT1 (Pvalb), rate ratio | full PD | 1.01 | 1.01 | 1.01 | 1.01 | 1.02 | 1.02 | 1.03 | 1.03 | 1.04 | 1.05 | 1.06 | 1.07 | 1.08 | 1.09 | 1.09 | 1.10 | 1.10 | 1.11 | 1.11 |
| composition F-P / F-U (T3b 180) | reduced | 0.95 | 0.96 | 0.97 | 0.98 | 0.99 | 0.99 | 1.00 | 1.01 | 1.01 | 1.02 | 1.02 | 1.03 | 1.03 | 1.04 | 1.04 | 1.05 | 1.05 | 1.05 | 1.05 |
| composition F-P / F-U (T3b 180), rate ratio | reduced | 0.94 | 0.94 | 0.95 | 0.95 | 0.96 | 0.97 | 0.98 | 0.99 | 1.00 | 1.01 | 1.02 | 1.02 | 1.03 | 1.03 | 1.03 | 1.04 | 1.04 | 1.04 | 1.04 |
| composition F-P / F-U (T3b 180) | full PD | 0.93 | 0.92 | 0.91 | 0.92 | 0.93 | 0.96 | 0.98 | 1.01 | 1.02 | 1.03 | 1.02 | 1.01 | 1.00 | 0.99 | 0.98 | 0.98 | 0.99 | 0.99 | 1.00 |
| composition F-P / F-U (T3b 180), rate ratio | full PD | 0.97 | 0.97 | 0.98 | 0.98 | 0.98 | 0.99 | 0.99 | 1.00 | 1.00 | 1.00 | 1.01 | 1.01 | 1.01 | 1.02 | 1.02 | 1.02 | 1.02 | 1.02 | 1.01 |
