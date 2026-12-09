# F3 combined corner: data GPe→STN strength + depression + anatomical placement (2026-12-09)

Run under the new working rule: one change set, 5 seeds, directions scored per seed (consistent = ≥ 4 of 5).
> **Correction (later instruction):** bursting should not have been a direction criterion (there is no
> activated-state burst target), CV ↓ is weak (one qualitative statement), and F3's healthy CV and bursting are
> not interpretable while each cortical arrival is 120× quantal. The stop below is superseded by F3b
> (`summary_F3b.md`): near-quantal cortical trains, with only normalised beta, PPC and synchrony as required directions.
>
> **Attribution:** F3 ran only the combined corner (data strength + depression + anatomical placement). It cannot
> attribute the beta gain or the rate reversal to strength, depression or placement; that is left for later and is
> not needed for the survey.

**Result: stop condition met.** PD fails the expected direction on two core features other than rate (CV, bursting),
and the CV direction reverses the F2c result. The intervention survey (`sweeps/gpe_F3_survey.py`) is specified but **not run**.

## Model (config `F3` in `src/configs.py`; values and sources in `parameters.md`)

- GPe→STN: per-connection Exp2SynD, unitary 6.82 nS (Baufreton 2009), × 1.45 in PD, Atherton kinetics
  (0.4 / 7.7 ms, −84 mV), depression U 0.037 / τ_rec 17.3 s (fit to Atherton 2013), 95 trains per cell.
  No PV+/PV− GABA factor (the dropped 1.13 / 0.87 split came from Jeon Fig. 7I mRNA ratios, weak for a conductance).
- Placement: GPe 31 % soma / 39 % proximal / 30 % distal (Smith 1990); cortex 100 % distal (Bevan 1995 via Chu 2017).
  The reversed PV+ placement (GPe on 71 % distal dendrite, PV− soma-only) is gone: both types use the anatomical mix.
- PD: Mallet GP-TI rate (14.1 Hz), sustained beta at the F2c depth 0.549, GP trains unchanged from F2c, so the
  coherent-pair fraction is unchanged at 44.2 % (inside 30–60 %): no depth refit.

## 1. Healthy recalibration (cortical scalar only)

`sweeps/gpe_F3_scan.py`, 2 seeds, 3 s, all-cell mean rate:

| scale | nS per arrival | × quantal (0.16 nS) | × compound (6.1 nS) | rate (Hz) | PV+ / PV− (Hz) |
|---|---|---|---|---|---|
| 1.5 | 1.2 | 7.5 | 0.20 | 4.0 | 8.4 / 2.9 |
| 2.5 | 2.0 | 12.5 | 0.33 | 4.9 | 8.3 / 4.0 |
| 4 | 3.2 | 20 | 0.52 | 5.2 | 8.0 / 4.4 |
| 6 | 4.8 | 30 | 0.79 | 6.0 | 8.9 / 5.2 |
| 10 | 8.0 | 50 | 1.3 | 7.3 | 10.6 / 6.5 |
| 16 | 12.8 | 80 | 2.1 | 9.05 | 12.4 / 8.2 |
| **24 (used)** | **19.2** | **120** | **3.1** | **10.8** (5 seeds) | 14.5 / 9.9 |

- Distal cortical input saturates: about +2 Hz per doubling. Within the measured EPSC range (≤ 6.1 nS) healthy
  reaches only ~6 Hz. **The ~10 Hz floor needs 19 nS per arrival, about 3× the compound and 120× the quantal
  cortico-STN EPSC (Chu 2017, mouse). This exceeds the data.**
- No cell was silent at any scale.

## 2. Conductance state (mean synaptic conductance, 5 seeds; resting G_in ≈ 12 nS)

| | GPe delivered (after depression) | cortex | total / resting |
|---|---|---|---|
| F3 healthy | 8.8 nS | 11.4 nS | **1.7×** |
| F3 PD | 12.0 nS | 11.5 nS | **2.0×** |
| F2c healthy | 1.1 nS | 0.4 nS | 0.13× |
| F2c PD | 0.7 nS | 0.4 nS | 0.09× |

- Delivered GPe conductance is logged per step from the depression state (`gpe_delivered_w_cell`). It matches the
  prediction: 8.8 / 12.0 nS, PD ×1.37.
- F3 is a high-conductance state, more than 10× F2c. The PD inhibition increase is real, as predicted.

## 3. PD vs healthy (5 seeds, paired d = PD − healthy)

| feature | expected | F3 healthy → PD | seeds in expected direction | F2c (seeds 1–5) |
|---|---|---|---|---|
| rate (all cells) | + | 10.8 → 8.1 Hz (−26 %) | **0/5** | 14.1 → 21.4, 5/5 |
| normalised beta | + | 0.006 → 0.096 | 5/5 | 0.008 → 0.016, 5/5 |
| PPC (healthy20 on the PD phase) | + | −0.0004 → 0.090 | 5/5 | 0.0006 → 0.0068, 5/5 |
| synchrony (10 ms) | + | 0.0099 → 0.018 | 5/5 | 0.013 → 0.016, 3/5 |
| ISI CV | − | 1.08 → 1.12 | **1/5** (rises in PV+ 4/5, PV− 4/5) | 0.64 → 0.56, 5/5 |
| bursting (fraction of spikes) | + | 0.325 → 0.323 | **3/5** (PV+ 2/5, PV− 3/5 down) | 0.012 → 0.009, 2/5 |
| beta fraction (descriptive) | + | 0.16 → 0.40 | 5/5 | 0.18 → 0.24, 5/5 |

- **Ratio PD/healthy 0.74 vs 2.24** (Mallet 2008a, activated state). **PD rate 8.1 Hz vs 32.1 Hz.** The rate falls,
  as anticipated from the ×1.37 PD inhibition under depression. Reported, not tuned.
- **CV direction: wrong.** CV rises in PD, against Mallet 2008b (CV falls in lesioned rats in the activated state).
  This reverses F2c's matching CV direction.
- **Per-spike separation is much stronger than F2c.** Normalised beta d = 0.091 ± 0.004 (z ≈ 21; F2c 0.007).
  PPC d = 0.090 ± 0.002 (z ≈ 41; F2c 0.006). Synchrony d = 0.0085 ± 0.0024 (z ≈ 3.5). Locking to the GP beta is
  about 13× stronger. Profiles: 2 of 19 bins flagged n_eff < 8 (edges).
- **Firing pattern.** Healthy F3 is already very irregular and bursty: CV 1.08 and 33 % of spikes in bursts, against
  F2c's 0.64 and 1 %. That is a large shift in the baseline firing pattern, not only in the PD change.
- Note: applied to F2c seeds 1–5, the same ≥ 4/5 rule also fails synchrony (3/5) and bursting (2/5). The
  bursting failure is not new to F3. The CV failure and the rate reversal are new.

## Stop

Two stop criteria are met:
1. PD fails ≥ 2 core features other than rate: CV (1/5) and bursting (3/5).
2. A result reverses an earlier claim: the CV direction (F2c: CV ↓ in PD, matching Mallet 2008b).

No cells are silent or in depolarisation block (0 silent, 0 below 1 Hz in all runs). There is only one corner
(combined), so this run cannot say which ingredient does the work. Beta/locking gains and the rate/CV reversal come
from the same change set.

## Files

- `analyze_F3.py`: `main` (this report) and `survey` (ready; not run).
- `main/F3/`, `main/F2c/`: per-seed readouts (`per_seed_all.csv`), paired outputs, conductance/rate tables;
  `main/directions.csv`.
- Runs: `sweeps/out/gpe_F3_scan/`, `sweeps/out/gpe_F3/` (specs `sweeps/gpe_F3_scan.py`, `sweeps/gpe_F3.py`).
