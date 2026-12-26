# 603-cell confirmation

**No new runs: the picked package (c = 0.2, σ_j = 0) is the current full PD state, and σ_j = 0 reproduces it exactly.** A comparison of old against new would compare the same runs, so there are no holds / weakens / fails labels to give. The sweet-spot and cell-type results stand as published for this state. **They have not been tested with jitter.**

The values below were recomputed from the existing 603-cell runs (`N600_PD_pvalb_T3b_p180_full_lfp`, 3 seeds, measured Pvalb, T3b at 180 deg) with `analyze_confirm.py --baseline-only`, and match `results/sweetspot_fullPD/` and `results/celltype_fullPD/`. `sweeps/burst_jitter_603.py` and `analyze_confirm.py` are ready for any jittered package picked later.

### Directions (healthy -> PD, seed mean; PD/healthy per seed)

| check | current full state |
|---|---|
| rate (Hz) | 12.6 -> 21.1 (x1.68: 1.67, 1.69, 1.67) |
| burst rate (/s) | 0.214 -> 2.44 (x11.38: 10.9, 11.9, 11.4) |
| burst fraction | 0.0558 -> 0.38 (x6.82: 6.5, 7.14, 6.84) |
| normalised beta | 0.00364 -> 0.116 (x31.76: 64.9, 13.5, 209) |
| synchrony | 0.00146 -> 0.0458 (x31.45: 47.8, 15.4, 93.8) |
| CV | 0.783 -> 1.08 (x1.38: 1.38, 1.37, 1.38) |
| intraburst rate (Hz) | 76 -> 126 (x1.66: 1.68, 1.66, 1.64) |
| PD cells below 1 Hz (3 seeds) | 0 |

### Sweet spot, spikes (maximum on the model axis, 1 = dorsolateral; d/v = dorsal/ventral end; per seed)

| check | current full state |
|---|---|
| raw beta, PD - healthy | max 0.95 (0.95, 0.95, 0.95); d/v 4.86 (4.34, 4.75, 5.61) |
| raw beta, PD | max 0.95 (0.95, 0.95, 0.95); d/v 4.77 (4.33, 4.6, 5.5) |
| nu*m, PD | max 0.95 (0.95, 0.95, 0.95); d/v 2.18 (2.05, 2.16, 2.35) |
| normalised beta, PD | max 0.95 (0.95, 0.95, 0.95); d/v 3.60 (3.25, 3.58, 4.07) |
| PPC, PD | max 0.95 (0.95, 0.95, 0.95); d/v 3.60 (3.27, 3.43, 4.17) |
| rate, PD | max 0.80 (0.85, 0.7, 0.85); d/v 1.15 (1.15, 1.13, 1.16) |

### Bipolar LFP, PD - healthy (15-30 Hz)

| check | current full state |
|---|---|
| mid row | max pair 0.95, dorsal end (0.95, 0.95, 0.95); dorsal end/interior 2.51 (2.66, 2.43, 2.1) |
| above row | max pair 0.95, dorsal end (0.95, 0.95, 0.95); dorsal end/interior 1.95 (2.02, 2.13, 1.76) |

### Cell types, per spike (PV- / PV+)

| check | current full state |
|---|---|
| normalised beta | PV+ 0.130, PV- 0.113; ratio 0.87 (0.892, 0.857, 0.856) |
| PPC | PV+ 0.132, PV- 0.115; ratio 0.87 (0.873, 0.823, 0.907) |
