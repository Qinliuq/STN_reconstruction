# LFP proxy: beta (15-30 Hz) along the model axis (results/sweetspot/lfp_analysis.py)

LFP PROXY: NetPyNE line-source LFP of a 2-D model; dendrites not anatomically oriented. Contacts at 0.1 spacing; bipolar = adjacent difference at the midpoint. PV+ density peak 0.70 (measured Pvalb). Spike raw beta = 13-30 Hz pairwise cross-power, kernel sigma 0.12, same runs.

| condition | signal | row | max (model x) | rel. PV+ peak | seed maxima | max/mean | dorsal/ventral | max excl. end positions (seeds) | its height / overall max |
|---|---|---|---|---|---|---|---|---|---|
| S2-LFP (measured Pvalb, T1) | spike raw beta, PD - healthy | - | 0.50 (interior) | -0.20 | 0.50, 0.55, 0.50 | 1.09 | 1.11 | 0.50 (0.50, 0.55, 0.50) | 1.00 |
| S2-LFP (measured Pvalb, T1) | monopolar LFP beta, PD - healthy | mid | 0.70 (interior) | +0.00 | 0.60, 0.30, 0.70 | 1.60 | 4.29 | 0.70 (0.60, 0.30, 0.70) | 1.00 |
| S2-LFP (measured Pvalb, T1) | bipolar LFP beta, PD - healthy | mid | 0.95 (edge) | +0.25 | 0.15, 0.95, 0.95 | 2.47 | 1.38 | 0.15 (0.15, 0.15, 0.15) | 0.91 |
| S2-LFP (measured Pvalb, T1) | monopolar LFP beta, PD - healthy | above | 0.70 (interior) | +0.00 | 0.70, 0.70, 0.70 | 1.75 | 32.18 | 0.70 (0.70, 0.70, 0.70) | 1.00 |
| S2-LFP (measured Pvalb, T1) | bipolar LFP beta, PD - healthy | above | 0.95 (edge) | +0.25 | 0.15, 0.95, 0.95 | 2.49 | 1.29 | 0.15 (0.15, 0.15, 0.15) | 0.92 |
| T3b (Pvalb, motor-cortical beta) | spike raw beta, PD - healthy | - | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.05 | 1.64 | 1.05 | 0.10 (0.90, 0.90, 0.10) | 0.95 |
| T3b (Pvalb, motor-cortical beta) | monopolar LFP beta, PD - healthy | mid | 0.70 (interior) | +0.00 | 0.80, 0.70, 0.70 | 2.91 | 13.02 | 0.70 (0.80, 0.70, 0.70) | 1.00 |
| T3b (Pvalb, motor-cortical beta) | bipolar LFP beta, PD - healthy | mid | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 3.16 | 6.53 | 0.65 (0.85, 0.65, 0.65) | 0.46 |
| T3b (Pvalb, motor-cortical beta) | monopolar LFP beta, PD - healthy | above | 0.80 (interior) | +0.10 | 0.80, 0.80, 0.80 | 2.89 | 15.13 | 0.80 (0.80, 0.80, 0.80) | 1.00 |
| T3b (Pvalb, motor-cortical beta) | bipolar LFP beta, PD - healthy | above | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 2.70 | 8.19 | 0.55 (0.55, 0.55, 0.55) | 0.62 |

| condition | row | bipolar/monopolar beta (PD, mean) | cancellation 1 - P_bip/(P_k + P_k+1), PD mean |
|---|---|---|---|
| S2-LFP (measured Pvalb, T1) | mid | 0.22 | 0.81 |
| S2-LFP (measured Pvalb, T1) | above | 0.09 | 0.88 |
| T3b (Pvalb, motor-cortical beta) | mid | 0.24 | 0.80 |
| T3b (Pvalb, motor-cortical beta) | above | 0.16 | 0.87 |
