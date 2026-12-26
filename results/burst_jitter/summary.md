# Volley jitter in the full PD state: does it reduce the burst overshoot?

**No. The pick rule selects σ_j = 0, c = 0.2, which is the current full PD state. Jitter does not lower the burst fraction in any package that keeps the rate.**

- At c = 0.2, burst fraction goes 0.371 → 0.374 → 0.399 → 0.410 for σ_j = 0, 2, 5, 10 ms. σ_j = 5 and 10 are above σ_j = 0 in 5/5 seeds.
- CV rises too: 1.08 → 1.09 → 1.12 → 1.16. Intraburst rate stays at 122-128 Hz.
- Only σ_j = 20 ms lowers the burst fraction (0.325), and there the firing rate falls below healthy (×0.70, 0/5 seeds up), so the PD rate direction is lost.
- c = 0.3 behaves the same way, with more bursting throughout.

![PD/healthy burst fraction and rate against jitter](fig_jitter.png)

## Sweep (58 cells, 3 s, 5 seeds, matched healthy)

PD/healthy ratio of seed means (seeds up). Healthy PPC is a null reference near zero, so PPC is given as its PD value. No PD cell was below 1 Hz in any package.

| c | σ_j (ms) | rate | burst rate | burst fraction | intraburst rate | CV | norm. beta | synchrony | PPC (PD value) | SD of cortical g | passes |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.2 | 0 | ×1.60 (5/5) | ×11.08 (5/5) | ×6.86 (5/5) | ×1.66 (5/5) | ×1.38 (5/5) | ×5.78 (5/5) | ×4.31 (5/5) | 0.121 (5/5) | ×3.20 (4.36 nS) | yes, **picked** |
| 0.2 | 2 | ×1.54 (5/5) | ×10.77 (5/5) | ×6.92 (5/5) | ×1.67 (5/5) | ×1.39 (5/5) | ×5.82 (5/5) | ×4.26 (5/5) | 0.124 (5/5) | ×2.83 (3.86 nS) | yes |
| 0.2 | 5 | ×1.38 (5/5) | ×10.27 (5/5) | ×7.38 (5/5) | ×1.68 (5/5) | ×1.42 (5/5) | ×6.08 (5/5) | ×4.01 (5/5) | 0.127 (5/5) | ×2.32 (3.17 nS) | no: rate < 1.4 |
| 0.2 | 10 | ×1.10 (5/5) | ×8.28 (5/5) | ×7.57 (5/5) | ×1.60 (5/5) | ×1.48 (5/5) | ×6.41 (5/5) | ×3.48 (5/5) | 0.135 (5/5) | ×1.84 (2.51 nS) | no: rate < 1.4 |
| 0.2 | 20 | ×0.70 (0/5) | ×4.16 (5/5) | ×6.00 (5/5) | ×1.44 (5/5) | ×1.47 (5/5) | ×6.81 (5/5) | ×2.31 (5/5) | 0.145 (5/5) | ×1.42 (1.93 nS) | no: rate down |
| 0.3 | 0 | ×1.90 (5/5) | ×14.82 (5/5) | ×7.96 (5/5) | ×1.69 (5/5) | ×1.41 (5/5) | ×4.11 (5/5) | ×3.56 (5/5) | 0.085 (5/5) | ×3.88 (5.29 nS) | yes |
| 0.3 | 2 | ×1.83 (5/5) | ×14.59 (5/5) | ×8.07 (5/5) | ×1.71 (5/5) | ×1.42 (5/5) | ×4.24 (5/5) | ×3.43 (5/5) | 0.088 (5/5) | ×3.43 (4.68 nS) | yes |
| 0.3 | 5 | ×1.64 (5/5) | ×14.27 (5/5) | ×8.82 (5/5) | ×1.71 (5/5) | ×1.48 (5/5) | ×4.72 (5/5) | ×3.45 (5/5) | 0.099 (5/5) | ×2.80 (3.82 nS) | yes |
| 0.3 | 10 | ×1.34 (5/5) | ×11.75 (5/5) | ×9.00 (5/5) | ×1.65 (5/5) | ×1.53 (5/5) | ×5.17 (5/5) | ×3.27 (5/5) | 0.106 (5/5) | ×2.20 (3.00 nS) | no: rate < 1.4 |
| 0.3 | 20 | ×0.88 (0/5) | ×6.14 (5/5) | ×7.36 (5/5) | ×1.49 (5/5) | ×1.55 (5/5) | ×6.02 (5/5) | ×2.41 (5/5) | 0.120 (5/5) | ×1.66 (2.26 nS) | no: rate down |

Pick rule, written into `analyze_sweep.py` and committed before the sweep results: rate, burst rate, burst fraction, normalised beta and synchrony up in 5/5 seeds; no cell below 1 Hz; rate PD/healthy >= 1.4; then the smallest PD/healthy burst fraction. Five packages pass (c 0.2 at 0 and 2 ms; c 0.3 at 0, 2 and 5 ms).

## Why jitter does not help

| package | rate (Hz) | spikes in bursts (/s) | spikes outside bursts (/s) | burst fraction | CV | intraburst (Hz) | ISIs < 10 ms |
|---|---|---|---|---|---|---|---|
| healthy | 13.1 | 0.7 | 12.3 | 0.054 | 0.79 | 76 | 2% |
| c 0.2, σ_j 0 | 20.9 | 7.8 | 13.2 | 0.371 | 1.08 | 127 | 39% |
| c 0.2, σ_j 2 | 20.1 | 7.5 | 12.6 | 0.374 | 1.09 | 128 | 40% |
| c 0.2, σ_j 5 | 18.0 | 7.2 | 10.8 | 0.399 | 1.12 | 128 | 40% |
| c 0.2, σ_j 10 | 14.3 | 5.9 | 8.5 | 0.410 | 1.16 | 122 | 37% |
| c 0.2, σ_j 20 | 9.2 | 3.0 | 6.2 | 0.325 | 1.15 | 110 | 27% |

- **The volleys do get softer.** The SD of a cell's cortical conductance falls from 4.36 to 2.51 nS at 10 ms, at unchanged mean input.
- **Jitter removes isolated spikes faster than burst spikes.** From 0 to 10 ms, spikes outside bursts drop 36% and burst spikes drop 24%. The rate falls, so the bursting *share* goes up.
- **The detector is not the cause.** The share of ISIs under 10 ms, which needs no burst detector, is 37-40% from 0 to 10 ms (healthy 2%).
- **The correlation itself makes the bursts, not its millisecond sharpness.** Without it the burst fraction is 0.029, and it grows with c: 0.259, 0.371, 0.473 at c = 0.1, 0.2, 0.4 (`results/pd_direction`). A likely reading is that a volley spread over 5-10 ms still sums within the 5 ms synaptic decay and the cell's own burst response.

## Checks

- σ_j = 0 gives the same spikes, one for one, as the code before this change (seed 1: 3,635 PD and 2,496 healthy spikes), and all readouts match `results/pd_direction/per_seed.csv`. Seeds 2-5 at c = 0.2 match as well.
- The jitter keeps every train's spike count exactly; the realised shift SD is 5.00 ms for a requested 5 ms.
- Sweep file: `sweeps/burst_jitter.py`. Switch: `cfg.ctx_corr['jitter_ms']`, off by default. Healthy and all other parameters are unchanged.

## 603-cell confirmation

The picked package is the current full state, so no new 603-cell runs were made; see `confirm.md`.
