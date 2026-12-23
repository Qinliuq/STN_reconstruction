# Interventions in the full PD state

**Setup.**
- The full PD state is G1+G2+G3+C2+C1 at c = 0.2, with cortical beta T3b at 180° (`results/pd_direction`), and measured Pvalb PV+ placement. Nothing was retuned.
- **A1** (`sweeps/interventions_fullPD_A1.py`): 58 cells, 3 s, seeds 1–5. The 14 interventions and channel scalings of the F3b survey (`sweeps/gpe_F3b_survey.py`) are applied to all STN cells. Untreated full PD and healthy use the same seeds.
- **A2** (`sweeps/interventions_fullPD_A2.py`): 603 cells, 3 s, seeds 1–3, LFP recorded with the sweet-spot contacts.
  - Interventions: HCN ×0.5 and Kv3.1 ×1.3, plus the two that A1 showed close the most of the rate and bursting gap: Kv3.1 ×1.5 and CaT ×0.9 + Kv3.1 ×1.3 (`A2_pick.txt`).
  - Untreated and healthy at 603 are the sweet-spot runs (`N600_PD_pvalb_T3b_p180_full_lfp`, `N600_healthy_pvalb_T1_lfp`), with the same contacts and seeds.

**How to read the tables.**
- Per seed, d = intervention − untreated PD.
- "Toward" means toward healthy: the number of seeds where d has the sign of (healthy − PD). For PPC, lower counts as toward, since healthy has none.
- "Gap closed" = mean d / mean(healthy − PD): 1 means the intervention reaches healthy, and a negative value means it moves away.
- In the full state, healthy differs from PD in the same direction on every readout: rate, burst rate, burst fraction, CV, normalised beta, PPC, synchrony, beta fraction, ν·m and raw beta are all lower in healthy. So "toward healthy" means "down" on every readout.

**Fails.** Not one of the 92 intervention runs (80 at 58 cells, 12 at 603) has a silent cell or a cell below 1 Hz.

Two A2 runs, HCN ×0.5 seed 1 and Kv3.1 ×1.3 seed 1, first stopped on a NEURON watchdog timeout. Free memory had dropped below 2 GB while they ran alongside the 1206-cell scale-up. Both were rerun with identical configs and finished normally.

Files:
- `summary_tables.md`, with every table;
- `scores.csv` (all readouts: d, sign, seeds toward, gap, for both sizes);
- `signs.csv`, `rule.csv`, `absolute_ranking_N58.csv`, `absolute_ranking_N600.csv`, `consistency.csv`, `sweetspot.csv`, `A2_pick.csv`, `per_run.csv`;
- figures: `fig3_interventions.png` (gap closed per readout, reduced state as faint grey bars), `fig_signs.png`, `fig_sweetspot.png`.

## Q1. Does the reduced-state rule still hold?

The rule from the reduced state is that interventions that lower rate raise per-spike beta, and vice versa.

The sign table below shows the sign of d at 58 cells as reduced / full. The reduced state is the F3b survey: GPe change only, ×1.45, skew-normal PV+, 5 seeds. FLIP marks a sign change. Burst rate and ν·m were not measured in the reduced survey (n/a).

| intervention | rate change, full | rate | burst rate | burst fraction | CV | normalised beta | PPC | synchrony | beta fraction | ν·m | raw beta |
|---|---|---|---|---|---|---|---|---|---|---|---|
| HCN ×0.75 | +1.3% | +/+ | n/a/+ | +/+ | +/+ | −/− | −/− | −/− | −/+ **FLIP** | n/a/+ | −/+ **FLIP** |
| HCN ×0.5 | +2.5% | +/+ | n/a/+ | +/+ | +/+ | −/− | −/− | +/− **FLIP** | +/+ | n/a/+ | +/+ |
| HCN ×0 | +4.4% | +/+ | n/a/+ | +/+ | +/+ | −/− | −/− | −/− | +/+ | n/a/+ | +/+ |
| Kir ×0.8 | +1.2% | +/+ | n/a/− | −/− | −/− | −/+ **FLIP** | +/+ | +/+ | +/+ | n/a/+ | +/+ |
| Kir ×0.5 | +3.1% | +/+ | n/a/− | −/− | −/− | −/+ **FLIP** | +/+ | +/+ | +/+ | n/a/+ | +/+ |
| Kir ×0 | +6.9% | +/+ | n/a/+ | −/− | −/− | −/+ **FLIP** | −/+ **FLIP** | +/+ | +/+ | n/a/+ | +/+ |
| CaT ×0.9 | −8.9% | −/− | n/a/− | −/− | −/+ **FLIP** | +/+ | +/+ | −/− | −/+ **FLIP** | n/a/− | −/− |
| CaT ×0.8 | −18.5% | −/− | n/a/− | −/− | −/− | +/+ | +/+ | −/− | −/− | n/a/− | −/− |
| Kv3.1 ×1.1 | −5.1% | −/− | n/a/− | −/− | −/− | +/+ | +/+ | −/+ **FLIP** | −/+ **FLIP** | n/a/− | −/− |
| Kv3.1 ×1.3 | −13.5% | −/− | n/a/− | −/− | −/− | +/+ | +/+ | −/− | −/− | n/a/− | −/− |
| Kv3.1 ×1.5 | −20.9% | −/− | n/a/− | −/− | −/− | +/+ | +/+ | −/− | −/− | n/a/− | −/− |
| HCN ×0.5 + Kv3.1 ×1.3 | −10.9% | −/− | n/a/− | −/− | −/− | +/+ | +/+ | −/− | −/− | n/a/− | −/− |
| CaT ×0.9 + Kv3.1 ×1.3 | −22.2% | −/− | n/a/− | −/− | −/− | +/+ | +/+ | −/− | −/− | n/a/− | −/− |
| Kir ×0.8 + Kv3.1 ×1.3 | −12.3% | −/− | n/a/− | −/− | −/− | +/+ | +/+ | −/+ **FLIP** | −/− | n/a/− | −/− |

12 of the 112 comparable signs flip. Every flip is a small effect: at most 6.5% of the PD–healthy gap, and most under 3%. The table below gives each flip with its full-state seed count.

| intervention | readout | gap closed, full | seeds toward healthy, full | sign consistent across seeds (≥4/5)? |
|---|---|---|---|---|
| HCN ×0.75 | beta fraction | −0.005 | 1/5 | yes, but tiny |
| HCN ×0.75 | raw beta | −0.018 | 0/5 | yes |
| HCN ×0.5 | synchrony | +0.014 | 2/5 | no |
| Kir ×0.8 | normalised beta | −0.017 | 1/5 | yes |
| Kir ×0.5 | normalised beta | −0.022 | 2/5 | no |
| Kir ×0 | normalised beta | −0.065 | 1/5 | yes |
| Kir ×0 | PPC | −0.042 | 1/5 | yes |
| CaT ×0.9 | CV | −0.002 | 3/5 | no |
| CaT ×0.9 | beta fraction | −0.004 | 3/5 | no |
| Kv3.1 ×1.1 | synchrony | −0.027 | 1/5 | yes |
| Kv3.1 ×1.1 | beta fraction | −0.023 | 0/5 | yes |
| Kir ×0.8 + Kv3.1 ×1.3 | synchrony | −0.013 | 2/5 | no |

The rule itself is checked in `rule.csv`. It "holds" when rate and per-spike beta move in opposite directions.

| | normalised beta | PPC |
|---|---|---|
| reduced state | holds 14/14 | holds 12/14 (breaks for Kir ×0.8, Kir ×0.5) |
| full state | holds 11/14 (breaks for Kir ×0.8, ×0.5, ×0) | holds 11/14 (breaks for Kir ×0.8, ×0.5, ×0) |

**Answer:**
- The rule still holds for all 11 HCN, CaT and Kv3.1 interventions, alone or combined.
- It now breaks for Kir block. In the full state, Kir block raises rate slightly (+1 to +7%) and also raises per-spike beta and PPC (consistent in 4/5 seeds for ×0.8 and ×0).
- The rate-lowering interventions all trade per-spike beta for rate exactly as before: normalised beta and PPC go up in 5/5 seeds for each of them.

## Q2. Absolute beta output: which interventions move toward healthy?

Absolute beta output is ν·m (rate × modulation depth, population mean) and the population raw spike beta. In the full state, untreated PD has much more of both than healthy (ν·m 1.9 → 7.3, raw beta 3.6 → 53.8 at 58 cells), so toward healthy means down.

Ranking at 58 cells (5 seeds) and 603 cells (3 seeds), by the mean gap closed of ν·m and raw beta:

| rank | intervention | rate change | gap closed, ν·m (seeds toward), 58 | gap closed, raw beta (seeds toward), 58 | mean, 58 | mean, 603 (ν·m, raw beta seeds toward) | normalised beta, gap closed (seeds toward), 58 |
|---|---|---|---|---|---|---|---|
| 1 | CaT ×0.9 + Kv3.1 ×1.3 | −22% | 0.18 (5/5) | 0.26 (5/5) | 0.22 | 0.20 (3/3, 3/3) | −0.30 (0/5) |
| 2 | Kv3.1 ×1.5 | −21% | 0.17 (5/5) | 0.25 (5/5) | 0.21 | 0.19 (3/3, 3/3) | −0.27 (0/5) |
| 3 | CaT ×0.8 | −19% | 0.16 (5/5) | 0.24 (5/5) | 0.20 | not run | −0.19 (0/5) |
| 4 | Kv3.1 ×1.3 | −14% | 0.10 (5/5) | 0.15 (5/5) | 0.13 | 0.12 (3/3, 3/3) | −0.18 (0/5) |
| 5 | HCN ×0.5 + Kv3.1 ×1.3 | −11% | 0.09 (5/5) | 0.14 (5/5) | 0.12 | not run | −0.11 (0/5) |
| 6 | Kir ×0.8 + Kv3.1 ×1.3 | −12% | 0.08 (5/5) | 0.12 (5/5) | 0.10 | not run | −0.19 (0/5) |
| 7 | CaT ×0.9 | −9% | 0.07 (5/5) | 0.11 (5/5) | 0.09 | not run | −0.10 (0/5) |
| 8 | Kv3.1 ×1.1 | −5% | 0.02 (5/5) | 0.04 (5/5) | 0.03 | not run | −0.09 (0/5) |
| 9 | HCN ×0.75 | +1% | −0.01 (0/5) | −0.02 (0/5) | −0.01 | not run | +0.01 (3/5) |
| 10 | HCN ×0 | +4% | −0.01 (1/5) | −0.02 (1/5) | −0.02 | not run | +0.08 (5/5) |
| 11 | HCN ×0.5 | +3% | −0.02 (0/5) | −0.03 (0/5) | −0.02 | −0.01 (0/3, 0/3) | +0.03 (4/5) |
| 12 | Kir ×0.8 | +1% | −0.02 (0/5) | −0.04 (0/5) | −0.03 | not run | −0.02 (1/5) |
| 13 | Kir ×0.5 | +3% | −0.05 (0/5) | −0.09 (0/5) | −0.07 | not run | −0.02 (2/5) |
| 14 | Kir ×0 | +7% | −0.13 (0/5) | −0.21 (0/5) | −0.17 | not run | −0.07 (1/5) |

**Answer:**
- Yes, rate-lowering drugs come out ahead on absolute beta output. All 8 rate-lowering interventions move ν·m and raw beta toward healthy in every seed at 58 cells, and in every seed at 603 for the three that were run. They are the only interventions that do.
- HCN and Kir block raise rate and move absolute output away.
- The effect is partial. The best, CaT ×0.9 + Kv3.1 ×1.3 and Kv3.1 ×1.5, close about a fifth of the absolute-beta gap (0.20–0.22) for a 21–22% rate cut.
- Per-spike beta moves away by a similar fraction at the same time. That is the reduced-state trade-off, and the absolute measure comes out on the rate side of it.

### Rate and bursting (the A2 pick), 58 cells

| intervention | gap closed: rate | burst rate | burst fraction | mean |
|---|---|---|---|---|
| Kv3.1 ×1.5 | 0.55 | 0.65 | 0.58 | 0.59 |
| CaT ×0.9 + Kv3.1 ×1.3 | 0.58 | 0.62 | 0.54 | 0.58 |
| Kir ×0.8 + Kv3.1 ×1.3 | 0.32 | 0.45 | 0.41 | 0.39 |
| CaT ×0.8 | 0.48 | 0.41 | 0.28 | 0.39 |
| HCN ×0.5 + Kv3.1 ×1.3 | 0.28 | 0.40 | 0.35 | 0.35 |
| Kv3.1 ×1.3 | 0.35 | 0.46 | 0.40 | 0.40 (fixed in A2) |

(Full list in `A2_pick.csv`. HCN ×0.5 and Kv3.1 ×1.3 were excluded from the pick because they are in A2 anyway.)

The A2 interventions at 603 cells close nearly the same fractions as at 58:

| intervention | rate change | rate | burst rate | burst fraction | CV | normalised beta | PPC | ν·m | raw beta |
|---|---|---|---|---|---|---|---|---|---|
| HCN ×0.5 | +2.2% | −0.05 (0/3) | −0.07 (0/3) | −0.05 (0/3) | −0.02 (0/3) | +0.03 (3/3) | +0.03 (3/3) | −0.01 (0/3) | −0.01 (0/3) |
| Kv3.1 ×1.3 | −13.4% | 0.33 (3/3) | 0.47 (3/3) | 0.42 (3/3) | 0.21 (3/3) | −0.14 (0/3) | −0.14 (0/3) | 0.08 (3/3) | 0.15 (3/3) |
| Kv3.1 ×1.5 | −20.6% | 0.51 (3/3) | 0.64 (3/3) | 0.58 (3/3) | 0.31 (3/3) | −0.22 (0/3) | −0.21 (0/3) | 0.14 (3/3) | 0.23 (3/3) |
| CaT ×0.9 + Kv3.1 ×1.3 | −21.7% | 0.54 (3/3) | 0.59 (3/3) | 0.51 (3/3) | 0.22 (3/3) | −0.23 (0/3) | −0.22 (0/3) | 0.15 (3/3) | 0.25 (3/3) |

Each cell gives the gap closed and the seeds toward healthy.

## Q3. Do HCN ×0.5 and Kv3.1 ×1.3 stay consistent from 58 to 603 cells?

| intervention | readout | sign, 58 | sign, 603 | gap closed, 58 | gap closed, 603 | seeds toward, 58 / 603 |
|---|---|---|---|---|---|---|
| HCN ×0.5 | rate | + | + | −0.065 | −0.055 | 0/5, 0/3 |
| HCN ×0.5 | burst rate | + | + | −0.068 | −0.070 | 0/5, 0/3 |
| HCN ×0.5 | burst fraction | + | + | −0.048 | −0.049 | 0/5, 0/3 |
| HCN ×0.5 | CV | + | + | −0.027 | −0.023 | 0/5, 0/3 |
| HCN ×0.5 | normalised beta | − | − | 0.033 | 0.033 | 4/5, 3/3 |
| HCN ×0.5 | PPC | − | − | 0.030 | 0.030 | 5/5, 3/3 |
| HCN ×0.5 | synchrony | − | − | 0.014 | 0.011 | 2/5, 3/3 |
| HCN ×0.5 | beta fraction | + | − **FLIP** | −0.018 | 0.0003 | 1/5, 2/3 |
| HCN ×0.5 | ν·m | + | + | −0.017 | −0.006 | 0/5, 0/3 |
| HCN ×0.5 | raw beta | + | + | −0.028 | −0.011 | 0/5, 0/3 |
| Kv3.1 ×1.3 | rate | − | − | 0.35 | 0.33 | 5/5, 3/3 |
| Kv3.1 ×1.3 | burst rate | − | − | 0.46 | 0.47 | 5/5, 3/3 |
| Kv3.1 ×1.3 | burst fraction | − | − | 0.40 | 0.42 | 5/5, 3/3 |
| Kv3.1 ×1.3 | CV | − | − | 0.19 | 0.21 | 5/5, 3/3 |
| Kv3.1 ×1.3 | normalised beta | + | + | −0.18 | −0.14 | 0/5, 0/3 |
| Kv3.1 ×1.3 | PPC | + | + | −0.15 | −0.14 | 0/5, 0/3 |
| Kv3.1 ×1.3 | synchrony | − | − | 0.023 | 0.006 | 3/5, 2/3 |
| Kv3.1 ×1.3 | beta fraction | − | − | 0.007 | 0.007 | 3/5, 3/3 |
| Kv3.1 ×1.3 | ν·m | − | − | 0.10 | 0.08 | 5/5, 3/3 |
| Kv3.1 ×1.3 | raw beta | − | − | 0.15 | 0.15 | 5/5, 3/3 |

**Answer:** yes.
- 19 of 20 signs match between 58 and 603 cells, and the gap fractions agree closely, within 0.04 on every readout.
- The single flip is HCN ×0.5 on beta fraction, an effect that is essentially zero at both sizes (gap −0.018 and +0.0003).
- Every readout with a seed-consistent sign at 58 cells keeps it at 603.

Compared with the reduced state (`results/scaleup`, ×1.0, 58 and 600 cells), these two interventions keep their signs on rate, burst fraction, normalised beta, PPC and synchrony. Two things change:
- **Kv3.1 ×1.3 on CV:** it was + in the reduced state and is − in the full state, a decrease toward healthy. In the full state, PD's higher CV comes from bursting, and Kv3.1 removes bursts.
- **HCN ×0.5 on beta fraction:** + at 58 cells and − at 600 in the reduced state, so it was already unstable.

## Q4. Does any intervention move the sweet spot?

At 603 cells, the PD − healthy profiles along the model axis (1 = dorsolateral, assumed), seed means:

| condition | spike raw-beta maximum (per seed) | dorsal/ventral ratio (per seed) | bipolar max pair, mid row | dorsal-end / interior, mid row | bipolar max pair, upper row | dorsal-end / interior, upper row | size vs untreated | shift > 0.1? |
|---|---|---|---|---|---|---|---|---|
| untreated full PD | 0.95 (0.95, 0.95, 0.95) | 4.86 (4.34, 4.75, 5.61) | 0.95, dorsal end (3/3) | 2.51 | 0.95, dorsal end (3/3) | 1.95 | 1.00 | — |
| HCN ×0.5 | 0.95 (0.95, 0.95, 0.95) | 4.86 (4.32, 4.80, 5.57) | 0.95, dorsal end (3/3) | 2.52 | 0.95, dorsal end (3/3) | 1.94 | 1.01 | no |
| Kv3.1 ×1.3 | 0.95 (0.95, 0.95, 0.95) | 4.91 (4.45, 4.77, 5.61) | 0.95, dorsal end (3/3) | 2.40 | 0.95, dorsal end (3/3) | 2.01 | 0.86 | no |
| Kv3.1 ×1.5 | 0.95 (0.95, 0.95, 0.95) | 4.76 (4.31, 4.62, 5.44) | 0.95, dorsal end (3/3) | 2.31 | 0.95, dorsal end (3/3) | 1.95 | 0.77 | no |
| CaT ×0.9 + Kv3.1 ×1.3 | 0.95 (0.95, 0.95, 0.95) | 4.86 (4.34, 4.89, 5.46) | 0.95, dorsal end (3/3) | 2.36 | 0.95, dorsal end (3/3) | 1.93 | 0.76 | no |

("Size vs untreated" is the peak of the spike raw-beta PD − healthy profile relative to untreated.)

**Answer: no.**
- No intervention moves the spike raw-beta maximum or the bipolar edge peak: all shifts are 0, against the 0.1 threshold.
- The dorsal/ventral ratio and the dorsal-end/interior ratios change by at most 8%.
- The rate-lowering interventions shrink the PD − healthy beta contrast by up to a quarter (×0.76) without changing its shape. The normalised profiles in `fig_sweetspot.png` (middle panel) overlie each other.

One near-tie is worth noting. In the upper contact row, the interior of the bipolar profile has two secondary bumps of almost equal height, at 0.55 and 0.85 (0.47 and 0.51 of the edge peak in untreated PD). With Kv3.1, the two swap order in 2 of 3 seeds (0.50–0.52 vs 0.47–0.49), so the "interior maximum" position jumps from 0.85 to 0.55. That jump is a tie flip, not a movement of the sweet spot. The normalised profile changes by less than 0.05 at every pair, and the edge peak and its ratio are unchanged.

## Caveats

- **Placement and state differ from the reduced survey.** The reduced-state survey used skew-normal PV+ placement at ×1.45, while A1 uses measured Pvalb in the full state. So the sign table compares across a placement change as well as the state change. The composition test (`results/sweetspot_fullPD/composition`) found no measurable placement effect on beta in the full state.
- **Untreated PD now fires faster than healthy** (21 vs 13 Hz; in the F3b survey untreated PD was about 8.6 Hz, below healthy). That is why "rate-lowering" now means "toward healthy" on rate, and it is the main reason the toward/away verdicts differ from the reduced survey even where the signs of d agree.
- **A2 has 3 seeds per intervention.** The signs at 603 cells are unanimous across seeds, but the means rest on 3 runs.
