# LFP proxy: beta (15-30 Hz) along the model axis (results/sweetspot/lfp_analysis.py)

LFP PROXY: NetPyNE line-source LFP of a 2-D model; dendrites not anatomically oriented. Contacts at 0.1 spacing; bipolar = adjacent difference at the midpoint. PV+ density peak 0.70 (measured Pvalb). Spike raw beta = 13-30 Hz pairwise cross-power, kernel sigma 0.12, same runs.

| condition | signal | row | max (model x) | rel. PV+ peak | seed maxima | max/mean | dorsal/ventral |
|---|---|---|---|---|---|---|---|
| S2-LFP (measured Pvalb, T1) | spike raw beta, PD - healthy | - | 0.50 (interior) | -0.20 | 0.50, 0.55 | 1.09 | 1.10 |
| S2-LFP (measured Pvalb, T1) | monopolar LFP beta, PD - healthy | mid | 0.30 (interior) | -0.40 | 0.60, 0.30 | 1.61 | 4.22 |
| S2-LFP (measured Pvalb, T1) | bipolar LFP beta, PD - healthy | mid | 0.95 (edge) | +0.25 | 0.15, 0.95 | 2.38 | 1.46 |
| S2-LFP (measured Pvalb, T1) | monopolar LFP beta, PD - healthy | above | 0.70 (interior) | +0.00 | 0.70, 0.70 | 1.74 | 30.54 |
| S2-LFP (measured Pvalb, T1) | bipolar LFP beta, PD - healthy | above | 0.95 (edge) | +0.25 | 0.15, 0.95 | 2.40 | 1.24 |
| T3b (Pvalb, motor-cortical beta) | spike raw beta, PD - healthy | - | 0.95 (edge) | +0.25 | 0.95, 0.95 | 1.68 | 1.11 |
| T3b (Pvalb, motor-cortical beta) | monopolar LFP beta, PD - healthy | mid | 0.80 (interior) | +0.10 | 0.80, 0.70 | 2.87 | 14.28 |
| T3b (Pvalb, motor-cortical beta) | bipolar LFP beta, PD - healthy | mid | 0.95 (edge) | +0.25 | 0.95, 0.95 | 3.06 | 7.03 |
| T3b (Pvalb, motor-cortical beta) | monopolar LFP beta, PD - healthy | above | 0.80 (interior) | +0.10 | 0.80, 0.80 | 2.90 | 15.94 |
| T3b (Pvalb, motor-cortical beta) | bipolar LFP beta, PD - healthy | above | 0.95 (edge) | +0.25 | 0.95, 0.95 | 2.70 | 8.51 |

| condition | row | bipolar/monopolar beta (PD, mean) | cancellation 1 - P_bip/(P_k + P_k+1), PD mean |
|---|---|---|---|
| S2-LFP (measured Pvalb, T1) | mid | 0.22 | 0.81 |
| S2-LFP (measured Pvalb, T1) | above | 0.09 | 0.88 |
| T3b (Pvalb, motor-cortical beta) | mid | 0.24 | 0.80 |
| T3b (Pvalb, motor-cortical beta) | above | 0.16 | 0.87 |
