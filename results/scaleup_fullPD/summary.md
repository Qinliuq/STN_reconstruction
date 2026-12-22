# Scale-up in the full PD state (58 / 603 / 1206 cells)

**Setup.**
- The full PD state is G1+G2+G3+C2+C1 at c = 0.2, with cortical beta T3b at 180° (`results/pd_direction`). Nothing was retuned.
- 1206 cells, 3 s, seeds 1–3, no LFP (`sweeps/scaleup_fullPD.py`).
- The 58-cell column is from `results/pd_direction/per_seed.csv` (5 seeds) and the 603-cell column from `results/sweetspot_fullPD/per_seed.csv` (3 seeds, F-P).
- Readouts are those of `results/scaleup/directions.csv`, plus burst rate (bursts per second per cell) and PPC to the cortical beta.

Files:
- `summary_tables.md`, with every table;
- `directions.csv` (healthy and PD seed means, ratio, seeds up, and whether the sign matches the reduced-state expectation);
- `per_run.csv`, `hcheck.md`;
- `fig1_directions.png`, with the reduced state from `results/scaleup` as grey italic text.

## 1. Reusing the 1206-cell healthy runs: exact reproduction

The original 1206 healthy run folders no longer exist; only their cached readouts do (`results/scaleup/per_run/N1200_healthy_s*.json`). All three seeds were rerun and compared key by key at full precision. The rerun was needed anyway, because burst rate needs the spike trains.

| seed | readouts compared | readouts different | rate, old run (Hz) | rate, rerun (Hz) |
|---|---|---|---|---|
| 1 | 33 | 0 | 12.57 | 12.57 |
| 2 | 33 | 0 | 12.65 | 12.65 |
| 3 | 33 | 0 | 12.47 | 12.47 |

All three seeds are identical, so the old healthy runs and the reruns are the same runs.

No 1206 run, healthy or PD, has a silent cell or a cell below 1 Hz.

## 2. Full PD vs healthy at 58, 603 and 1206 cells

Each cell shows seeds where PD > healthy, then the seed means, healthy → PD.

| readout | reduced state expected | 58 cells | 603 cells | 1206 cells |
|---|---|---|---|---|
| rate (Hz) | up | 5/5 up (13.1 → 20.9) | 3/3 up (12.6 → 21.1) | 3/3 up (12.6 → 20.9) |
| normalised beta | up | 5/5 up (0.0202 → 0.117) | 3/3 up (0.0036 → 0.116) | 3/3 up (0.00071 → 0.120) |
| synchrony | up | 5/5 up (0.0109 → 0.047) | 3/3 up (0.0015 → 0.046) | 3/3 up (0.00049 → 0.046) |
| CV | **down** | 5/5 **up** (0.786 → 1.08) | 3/3 **up** (0.783 → 1.08) | 3/3 **up** (0.780 → 1.07) |
| burst fraction | up | 5/5 up (0.054 → 0.371) | 3/3 up (0.056 → 0.380) | 3/3 up (0.056 → 0.374) |
| burst rate (/s/cell) | not measured | 5/5 up (0.214 → 2.37) | 3/3 up (0.214 → 2.44) | 3/3 up (0.215 → 2.38) |
| beta fraction | up | 5/5 up (0.229 → 0.705) | 3/3 up (0.275 → 0.902) | 3/3 up (0.197 → 0.933) |
| PPC | PD only | 5/5 up (−0.0014 → 0.121) | 3/3 up (−0.0007 → 0.118) | 3/3 up (−0.0001 → 0.119) |

For reference, here are the reduced-state PD values (`results/scaleup`, ×1.0, seed means) at 58 / 600 / 1200 cells:

| readout | 58 | 600 | 1200 |
|---|---|---|---|
| rate (Hz) | 25.1 | 24.6 | 24.5 |
| normalised beta | 0.180 | 0.167 | 0.173 |
| synchrony | 0.108 | 0.098 | 0.098 |
| CV | 0.709 | 0.718 | 0.716 |
| burst fraction | 0.080 | 0.076 | 0.075 |
| beta fraction | 0.730 | 0.895 | 0.926 |
| PPC | 0.163 | 0.166 | 0.168 |

## 3. What this shows

- **The full PD state is size-stable.** The PD values barely move between 58 and 1206 cells:
  - rate 20.9 / 21.1 / 20.9 Hz;
  - burst rate 2.37 / 2.44 / 2.38;
  - normalised beta 0.117 / 0.116 / 0.120;
  - PPC 0.121 / 0.118 / 0.119.

  Every readout points the same way in every seed at every size (5/5, 3/3, 3/3).
- **Healthy per-spike beta and synchrony shrink with size; PD's don't.** In the asynchronous healthy state, normalised beta and synchrony fall roughly as 1/N (0.020 → 0.0036 → 0.0007), while PD stays near 0.12. So the PD/healthy ratio grows with size (normalised beta ×6, ×96, ×179). That pattern matches the reduced state.
- **CV rises in PD at every size, against the reduced-state expectation.** The reduced state lowered CV (0.78 → 0.72). The full state raises it (0.78 → 1.07), because its spikes come in bursts (burst fraction 0.37 vs 0.08 in the reduced state). This is consistent at all three sizes, so it belongs to the state itself and doesn't shrink with size.
- **Compared with the reduced state, the full state is slower but much burstier**:
  - rate about 21 vs 24.5 Hz;
  - burst fraction 0.37 vs 0.08;
  - roughly two-thirds the normalised beta and PPC;
  - half the synchrony.

## 4. Caveats

- **Placement:** 58 and 1206 cells use the skew-normal PV+ placement (the F3b default, needed to reuse the 1206 healthy runs). 603 cells uses measured Pvalb, as in the sweet-spot runs. The composition test (`results/sweetspot_fullPD/composition`) found no measurable placement effect in the full state, and the 603 column sits between the other two on every readout.
- **Seed counts:** 3 seeds at 603 and 1206 cells, 5 at 58. The signs are unanimous, but the means at the larger sizes rest on 3 runs each.
