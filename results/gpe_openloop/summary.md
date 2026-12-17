# Configuration F: open-loop, GPe-driven PD model (2026-12-03)

Configuration F = E + hard-coded GP-TI input (`input_version 4`, `src/gpe_openloop.py`) + healthy T1 cortex in both states + no STN→GPe feedback + K_ATP off. PD is selected by `cfg.gpe_state`. Parameters and sources: [parameters.md](parameters.md). Decisions: healthy GP-TI rate 33.7 Hz (pooled control GP, Mallet 2008b); PD runs 10 s.

Runs: 8 input seeds each. F_healthy 3 s, F_PD 10 s, F_healthy20 20 s (PPC only). Analysis from 0.5 s. Paired z = mean(PD − healthy)/SE over seeds (n = 8). Outputs in `main/`.

## 1. Healthy check (F vs E, same seeds, 3 s)

| type | E (Hz) | F (Hz) | change |
|---|---|---|---|
| PV+ | 40.59 | 40.58 | −0.0 % |
| PV− | 19.67 | 18.93 | −3.7 % |
| all | 24.00 | 23.41 | −2.4 % |

GPe 31.7 → 33.7 Hz. The 10 % stop rule was not triggered. No retuning.

## 2. PD/healthy STN rate ratio vs Mallet 2008a

| type | healthy (Hz) | PD (Hz) | ratio (mean ± SE) |
|---|---|---|---|
| PV+ | 40.58 | 47.78 | 1.178 ± 0.010 |
| PV− | 18.93 | 25.79 | 1.363 ± 0.014 |
| all | 23.41 | 30.34 | 1.297 ± 0.012 |

Mallet 2008a (cortical activation): control 13.8–14.6 Hz, lesioned 29.5–34.0 Hz, ratio 2.0–2.5. **The direction is right, the size is about half.** The model's PD rate (30.3 Hz) is in the lesioned range, but its healthy rate (23.4 Hz) is well above the control range; the healthy state was not retuned.

## 3. Per-spike separation, PD vs healthy (SE units)

| readout | healthy | PD | z | change |
|---|---|---|---|---|
| normalised β | 0.00680 | 0.00652 | **−0.51** | −4 % |
| PPC (healthy 20 s, scored on the PD phase series) | −0.0013 | 0.0060 | **3.27** | |
| β fraction | 0.159 | 0.173 | **1.96** | +9 % |
| synchrony | 0.0128 | 0.0137 | **0.59** | +7 % |

Per type: normalised β PV+ +0.65, PV− −0.54; PPC PV+ 1.04, PV− 2.43; β fraction PV+ −2.46, PV− +2.83; synchrony PV+ 0.83, PV− 0.31.

Rate-driven, comparison only: ν·m z 5.5 (+27 %), raw β power z 6.8 (+37 %), raw pairwise z 5.8.

Profile bins with n_eff < 8: 2 of 19 in each F_PD profile (norm, num, PPC, raw); flagged in `profiles.png`.

**Reading.** Only PPC separates (z 3.3), and its absolute value is very small: PD PPC 0.006, about an order of magnitude below the configuration-E PD runs (0.03–0.08). STN spikes do lock weakly to the GP-TI beta when it is present, but this does not show in normalised β, β fraction or synchrony.

## 4. Bursting

| | healthy | PD | z | change |
|---|---|---|---|---|
| all | 0.0580 | 0.0369 | **−10.2** | −36 % |
| PV+ | 0.0343 | 0.0088 | −10.5 | −74 % |
| PV− | 0.0713 | 0.0505 | −8.0 | −29 % |

**Data-like GPe input does not increase bursting. It decreases it, strongly and in both types.** Less GPe inhibition means fewer pauses and rebound events; the PD cells fire faster and more regularly.

## 5. Rate and ISI CV vs the 45 held-out rat units

Rat: rate median 29.0 Hz [20.0, 42.3], CV median 1.32.

| label | type | n | rate median | rat percentile | p (rate) | CV median | p (CV) | AUC (CV) |
|---|---|---|---|---|---|---|---|---|
| F_healthy | all | 464 | 19.6 | 22 | 7e-4 | 0.69 | <1e-6 | 0.11 |
| F_PD | all | 464 | 26.7 | 47 | **0.92** | 0.64 | <1e-6 | 0.07 |
| F_PD | PV+ | 96 | 47.8 | 80 | <1e-4 | 0.43 | <1e-6 | 0.02 |
| F_PD | PV− | 368 | 24.9 | 42 | 0.12 | 0.65 | <1e-6 | 0.08 |

PD rates match the rat population (p = 0.92). CV gets further from the data in PD (0.69 → 0.64; rat 1.32). Caveat: PD CV comes from 9.5 s windows, healthy from 2.5 s.

## 6. Phase validation (not an input)

STN spikes inside episodes fall 269° (PV+) / 270° (PV−) after the GP-TI rate peak; across-seed consistency 0.93 / 0.98; within-seed vector length about 0.06. Mallet 2008b: 207°. Off by about 60°, and the locking is weak.

## 7. Delivered input (checks the drive, not a result)

- GPe arrivals per cell: PV+ 99.4 → 41.5 /s, PV− 95.2 → 39.7 /s (×0.42).
- GPe conductance: PV+ 109 → 66 nS/s, PV− 84 → 51 nS/s (×0.60, = ×0.42 × 1.45).
- Time in episodes 24.5 % (per seed 6–41 %; 3–10 episodes per 10 s), expected 28 %.
- Locked trains per cell 2.32 of 3.05.

## Plain statements

1. **Bursting decreases in PD (z −10.2).** The premise that data-like GPe input produces parkinsonian bursting is not supported by this model.
2. **Per-spike β does not separate** on normalised β (z −0.5), β fraction (z 2.0) or synchrony (z 0.6). PPC separates (z 3.3) but at an absolute level of 0.006.
3. **The rate ratio is ×1.30, not ×2.0–2.5.** This is the first PD state in the project with the data's direction of rate change (all Phase C states lowered STN rates).
4. Rates rise, so rate-dependent measures (raw β power, ν·m) rise; they are not per-spike evidence.

## Possible reason (arithmetic, not tested)

The beta part of the drive is small. Per cell: about 2.3 locked trains at 14.1 Hz × depth 1 × synapse 1.45 ≈ 17 Hz-equivalent of modulated inhibition, present 28 % of the time. Configuration E PD had uniform modulation 0.5 of a 30 Hz rate × synapse 2.0 ≈ 30, about 80 % of the time. Convergence is sparse (about 3 GP-TI trains per STN cell), and total inhibition falls to ×0.6.

## Caveats

- Durations differ: PD 10 s, healthy 3 s (rates, β, bursts) and 20 s (PPC).
- Episode statistics are from patients (Tinkhauser 2017); no rat numbers were found.
- The healthy GP-TI rate is the pooled control GP rate; the control GP-TI rate is not reported.
- The locked fraction depends on Mallet's unstated segment length: 0.70–1.0 (0.82 used).
- No spatial topography in the drive (as specified).

## Held, pending review

Phase D, cortical add-on, feedback add-on, K_ATP.
