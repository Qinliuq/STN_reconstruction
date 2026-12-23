# Configuration F2c: recalibrated healthy state, data-derived convergence, PD grid (2026-12-09)

F2c = F2 (F + 95 independent GP-TI trains per STN cell, healthy total GPe conductance per cell unchanged, two beta duty levels) with **one** recalibration: cortical conductance per arrival × 0.82 (`cfg.ctx_drive_scale`), applied identically in healthy and PD. Everything else is fixed: GPe rates (33.7 / 14.1 Hz), locked fraction 0.82, convergence, synapse ×1.45 in PD, intrinsic properties. Feedback, cortical PD changes and K_ATP are off.

Runs: 8 input seeds each. Healthy 3 s; PD 10 s; F2c_healthy20 20 s (PPC only). Analysis from 0.5 s. Paired z = mean(PD − healthy)/SE over seeds (n = 8). Outputs in `main_F2c/`. Recalibration details: [recalibration_F2c.md](recalibration_F2c.md); criterion fit: `coherence_criterion.*`.

## 1. Healthy recalibration (target: Mallet 2008a controls, 13.8–14.6 Hz)

Knob: **conductance per cortical arrival** (arrival rates unchanged). Scan on seeds 1–4 (95 trains): ×0.80 → 13.65 Hz, ×0.85 → 14.84, ×0.90 → 16.04, ×0.95 → 17.37, ×1.00 → 18.65. Chosen **×0.82**.

| healthy state | PV+ (Hz) | PV− (Hz) | all (Hz) | in 13.8–14.6? | cells < 5 Hz |
|---|---|---|---|---|---|
| F (reference) | 40.58 | 18.93 | 23.41 ± 0.30 | no | 0 |
| F2, unretuned (95 trains) | 35.08 | 14.57 | 18.81 ± 0.38 | no | 0 |
| **F2c, 95 trains** | 29.95 | 10.18 | **14.27 ± 0.30** | **yes** | 0 |
| F2c, 57 trains | 30.29 | 10.35 | 14.48 ± 0.35 | yes | 0 |
| F2c, 130 trains | 30.15 | 10.23 | 14.35 ± 0.32 | yes | 0 |

No silent or near-silent cells: none below 1 Hz or 5 Hz in 464 cell-runs per state; lowest PV− cell 5.6 Hz, PV− 5th percentile 7.2 Hz. The PV− cells carry most of the drop (−46 % vs F; PV+ −26 %).

## 2. Coherence criterion and depth

- Mallet's rule as written (Hanning, 1 Hz bins, 15–30 Hz, ≥ 2 consecutive bins at p < 0.05) gives **9.7 %** coherent pairs between independent healthy trains (Mallet: ~0.6 %), because the Hanning window correlates adjacent bins.
- Fitted per-bin α = **0.0074** (two consecutive bins still required): healthy false positives **0.62 %** (held-out trains 0.66 %). Alternatives tried: Bonferroni 0.05/16 → 0.14 %; two bins ≥ 3 apart → 13.2 %.
- Refit at f = 0.82, sustained beta: depth **0.549** → 48.1 ± 3.5 % coherent pairs on check (target 44.2 %). Full depth (1.0) → 68.8 % (sensitivity bound). The same depth under patient episodes gives only **1.9 %**, because beta is present 28 % of the time.

## 3. PD/healthy rate ratio vs Mallet 2008a (out-of-sample: nothing was tuned to it)

| condition | PV+ | PV− | all |
|---|---|---|---|
| **N95 sustained (main)** | 1.31 ± 0.02 | 1.66 ± 0.02 | **1.51 ± 0.02** |
| N95 patient episodes (main) | 1.31 | 1.65 | 1.50 ± 0.02 |
| N57 sustained | 1.30 | 1.64 | 1.49 ± 0.02 |
| N130 sustained | 1.30 | 1.64 | 1.49 ± 0.02 |
| N95 sustained, depth 1.0 (bound) | 1.31 | 1.68 | 1.52 ± 0.02 |
| F (reference) | 1.18 | 1.36 | 1.30 ± 0.01 |

Mallet 2008a: ratio 2.0–2.5. **The ratio rose from 1.30 to 1.51 but remains below the data range in every condition.** Rate z-scores are large (all-cell z 68 for the main condition), so direction and size are well determined. The ratio barely depends on N, duty or depth: it is set by the fall in mean GPe inhibition (×0.61), not by the beta structure.

## 4. PD rates and CV vs the 45 lesioned rat units

Rat: rate median 29.0 Hz [20.0, 42.3], CV median 1.32.

| label | type | n | rate median | rat percentile | p (rate) | CV median | AUC (CV) |
|---|---|---|---|---|---|---|---|
| F2c_PD_sustained | all | 464 | 17.5 | 22 | < 1e-4 | 0.59 | 0.05 |
| F2c_PD_sustained | PV+ | 96 | 39.2 | 71 | 2e-4 | 0.37 | 0.02 |
| F2c_PD_sustained | PV− | 368 | 16.0 | 18 | < 1e-4 | 0.60 | 0.05 |
| F2c_PD_episodes | all | 464 | 17.2 | 22 | < 1e-4 | 0.59 | 0.05 |
| F2c_N57 / N130 sustained | all | 464 | 17.4 / 17.4 | 22 | < 1e-4 | 0.59 | 0.05 |
| F2c_PD_sustained_fulldepth | all | 464 | 17.6 | 22 | < 1e-4 | 0.58 | 0.04 |
| F_PD (reference) | all | 464 | 26.7 | 47 | 0.92 | 0.64 | 0.07 |

**This undermines an earlier result.** F's PD rates matched the rat units (p = 0.92) only because F's healthy state was too fast. With the healthy state on Mallet's controls, PD rates sit at the rats' 22nd percentile (p < 1e-4). CV falls in PD (0.63 → 0.59) and stays far below the rats' 1.32 in every condition.

## 5. Bursting (fraction of spikes in bursts)

| condition | healthy | PD | change | z | PV+ z | PV− z |
|---|---|---|---|---|---|---|
| **N95 sustained** | 0.0113 | 0.0083 | −27 % | −1.4 | −3.1 (−78 %) | −0.2 (−6 %) |
| **N95 episodes** | 0.0113 | 0.0085 | −24 % | −1.2 | −3.1 (−77 %) | −0.1 (−4 %) |
| N57 sustained | 0.0131 | 0.0096 | −27 % | −3.2 | −4.4 (−82 %) | −0.2 (−3 %) |
| N130 sustained | 0.0127 | 0.0082 | −35 % | −4.7 | −3.9 (−82 %) | −1.2 (−14 %) |
| depth 1.0 bound | 0.0113 | 0.0085 | −25 % | −1.3 | −3.3 (−82 %) | −0.1 (−2 %) |

References: F healthy 0.058, F PD 0.037; unretuned F2 healthy 0.023. Converging 95 trains made the healthy input tonic (conductance CV 0.76 → 0.13) and cut healthy bursting by about 60 % before any PD change; the cortical recalibration halved it again.

**Plain statement: data-like convergent, beta-coherent GPe volleys do not raise bursting.** Bursting falls in PD in every condition. The fall is significant for PV+ cells in all five conditions and for the population in the two bracket conditions. It is not reversed by sustained beta, by convergence from 57 to 130 trains, or by full modulation depth.

## 6. Volley readout, pauses and rebounds (N95 sustained unless stated)

Summed GPe conductance per cell (1 ms bins, all cells, nS):

| readout | healthy | PD sustained | PD episodes | depth 1.0 |
|---|---|---|---|---|
| mean | 1.12 | 0.68 (×0.61) | 0.68 | 0.68 |
| SD | 0.140 | 0.162 (+16 %, z 50) | 0.142 (+1 %) | 0.217 (+55 %) |
| 99th percentile (peak volley) | 1.46 | 1.09 (−26 %) | 1.04 (−29 %) | 1.20 (−18 %) |
| p99 / mean | 1.30 | 1.60 (+23 %) | 1.53 (+17 %) | 1.76 (+35 %) |

Volleys become more peaked *relative to* the mean, but **peak volley size in absolute terms falls**, because total inhibition drops to ×0.61. N57 / N130: p99/mean +25 % / +22 %; p99 −24 % / −26 %. Delivered input: 3200 → 1340 arrivals/s per cell; conductance PV+ 108 → 66, PV− 83 → 51 nS/s.

Pauses (ISI > max(2 × median ISI, 50 ms)) and rebounds (≥ 3 spikes within 30 ms of the pause end, first ISI < ½ median). These definitions are mine, not from data.

| | healthy | PD sustained | z | PD episodes | depth 1.0 |
|---|---|---|---|---|---|
| pauses /s, all | 1.34 | 1.62 (+20 %) | 6.3 | 1.63 | 1.64 |
| pauses /s, PV+ | 2.01 | 0.75 (−63 %) | −11.8 | 0.78 | 0.76 |
| pauses /s, PV− | 1.17 | 1.85 (+58 %) | 13.1 | 1.85 | 1.85 |
| rebounds /s, all | 0.0069 | 0.0088 | 0.4 | 0.0082 | 0.0091 |
| rebounds per pause, all | 0.004 | 0.005 | 0.4 | 0.005 | 0.005 |

PV− cells pause more often in PD, but pauses almost never end in rebound bursts (under 1 per 100 s in either state); no condition changes rebounds significantly.

## 7. Per-spike separation, PD vs healthy (z, SE units)

| readout | N95 sustained | N95 episodes | N57 sust. | N130 sust. | depth 1.0 |
|---|---|---|---|---|---|
| normalised β | **2.3** (+50 %) | −0.1 | 3.9 | 1.6 | 9.7 (+180 %) |
| PPC (healthy 20 s, scored on the PD phase series) | **6.3** | 2.0 | 9.9 | 9.0 | 14.1 |
| PPC, PD absolute | 0.0063 | 0.0034 | 0.0059 | 0.0052 | 0.0199 |
| β fraction | **5.9** (+31 %) | 1.4 | 6.5 | 5.2 | 21.3 (+75 %) |
| synchrony | **2.4** (+29 %) | 1.3 | 3.2 | 1.9 | 7.3 (+81 %) |

Per type, N95 sustained: normalised β PV+ −0.6, PV− +2.4; β fraction PV+ −2.5, PV− +7.8; synchrony PV+ 0.6, PV− 2.2; PPC PV+ 6.7, PV− 6.0. The separation comes from PV− cells; PV+ cells lose β fraction.

Rate-driven, comparison only: ν·m z 6.5 (+96 %) sustained, 4.2 episodes.

Profile bins with n_eff < 8: 2 of 19 in every profile (norm, num, PPC, raw) of every pair; flagged in each `profiles.png`.

**Reading.** At Mallet-calibrated depth with sustained beta, per-spike β separates modestly on all four readouts (z 2.3–6.3), mainly through PV− cells, which F did not achieve. Absolute locking stays small: PPC 0.006, about an order of magnitude below the configuration-E PD runs (0.03–0.08). Under patient episodes, only PPC separates (z 2.0). At full depth all readouts separate strongly, but that input overshoots Mallet's coherence (69 % vs 44 %).

## 8. Phase validation (not an input)

STN spikes fall 275–282° after the GP-TI rate peak in all conditions (across-seed consistency 0.98–1.00; within-seed vector length 0.05–0.08, 0.10–0.15 at full depth). Mallet 2008b: 207°. Off by about 70°, as in F.

## Plain statements

1. **The healthy state is now on Mallet's controls** (14.27 Hz), using one cortical scalar (conductance per arrival × 0.82), with no silent cells.
2. **The out-of-sample rate ratio is ×1.51 (range 1.49–1.52 across conditions), below Mallet's ×2.0–2.5.** It improves on F (×1.30) but does not reach the data.
3. **PD rates no longer match the lesioned rat units** (median 17.5 vs 29.0 Hz, p < 1e-4). F's earlier match (p 0.92) depended on its too-fast healthy state. CV remains far too low (0.59 vs 1.32).
4. **Data-like convergent, beta-coherent volleys do not raise bursting.** Bursting falls in every condition, strongly in PV+ cells. Peak volley size falls in absolute terms. Rebounds are rare and unchanged.
5. Per-spike β separates modestly under sustained beta at the calibrated depth (z 2.3–6.3, PV−-driven), weakly under patient episodes (PPC only), and strongly only at the over-coherent full depth.

## Caveats

- Durations differ: PD 10 s; healthy 3 s (rates, β, bursts) and 20 s (PPC, scored over the first 10 s against each PD run's phase series).
- The N57 and N130 brackets use the N95 healthy 20 s runs for PPC (no bracket-specific 20 s runs were made). Their other readouts are paired with their own healthy runs.
- PPC fix: under sustained duty the run is one continuous in-beta block, so PPC (which pairs spikes from *different* episodes) was NaN. `network_metrics.beta_ppc` now also starts a new episode at each reset of the common phase. Episode-duty results are unchanged byte for byte (no resets occur inside episodes), so F's PPC values stand.
- Depth check gave 48.1 ± 3.5 % coherent pairs (target 44.2 %). Patient episodes at the same depth give 1.9 %.
- Mallet's segment length is not stated (1 s inferred). The criterion α 0.0074 is fitted to Mallet's ~0.6 % false-positive rate, not taken from the paper.
- Pause and rebound definitions are mine.
- Convergence (95; bracket 57–130) is derived from Baufreton 2009 numbers, not reported directly.
- Episode statistics are from patients (Tinkhauser 2017); no rat duty-cycle number was found.

## Held, pending review

Phase D, cortical add-on, feedback add-on, K_ATP.
