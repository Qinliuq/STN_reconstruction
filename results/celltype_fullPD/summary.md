# PV+ vs PV− beta locking and beta-modulated output: reduced vs full PD state

**Question.** In the reduced state, PV− locked more tightly to beta per spike than PV+. Does that still hold in the full PD state? And which type carries more beta-modulated output per cell?

**Runs.** Spike files of PD and healthy runs at three sizes. Seed means are shown; per-seed values are in `per_run.csv`.

| state | 58 cells | 603 cells | 1206 cells |
|---|---|---|---|
| reduced (F3b, GPe→STN ×1.0, skew-normal PV+; `results/scaleup`) | `sweeps/out/scaleup/N58_*`, 3 seeds (regenerated, see checks) | sweet-spot S1 `N600_*_skew_T1`, 3 seeds | sweet-spot S1 `N1200_*_skew_T1`, 3 seeds |
| full (G1+G2+G3+C2+C1, c = 0.2, T3b 180°) | `results/pd_direction` step 1, 5 seeds, skew-normal PV+ | `results/sweetspot_fullPD` F-P, 3 seeds, measured Pvalb | `results/scaleup_fullPD`, 3 seeds, skew-normal PV+ |

**Estimators.** These are the existing functions, unchanged (`analyze_celltype.py`).
- **Normalised beta** (`results/scaleup/analyze_scaleup.analyse_run`): pairwise 13–30 Hz cross-power of rate-normalised 1 ms trains. Within-type pairs; mean over at most 5000 random active pairs. The exact all-pairs value agrees (`summary_tables.md`).
- **PPC** to the pallidal (imposed GPe) beta phase, per type (`network_metrics.beta_ppc`, as in `results/scaleup`). Healthy runs have no pallidal beta episodes. Their PPC is computed against the seed-matched PD run's pallidal phase, as in `results/pd_direction`, and is a null reference near 0.
- **ν·m** (`results/sweetspot/analyze_sweetspot.analyse_run`): per-cell rate × beta loading m, averaged over the type. m is the cell's beta cross-power with the rest of the population, scaled so that m ≈ √(normalised beta).

**Checks** (`checks.md`).
- The reduced 58-cell run folders no longer existed. The six runs were regenerated with the `sweeps/scaleup.py` configs and seeds (`sweeps/scaleup_regen58.py`). All six are identical to the cached readouts, 36/36 keys.
- The reduced 603/1206 sweet-spot runs match `results/scaleup/per_run.csv` per-type values to within that file's rounding (max relative difference 4.4e−5), so they are the same runs.
- No run has a silent cell or a cell below 1 Hz.

## PD, per type: reduced vs full

Each cell shows PV+ / PV−, then the ratio PV−/PV+ and the number of seeds where PV− > PV+.

### Normalised beta (per spike)

| cells | reduced: PV+ / PV− | reduced: PV−/PV+ (seeds PV− > PV+) | full: PV+ / PV− | full: PV−/PV+ (seeds PV− > PV+) |
|---|---|---|---|---|
| 58 | 0.117 / 0.199 | **1.69** (3/3) | 0.158 / 0.107 | **0.68** (0/5) |
| 603 | 0.114 / 0.181 | **1.59** (3/3) | 0.130 / 0.113 | **0.87** (0/3) |
| 1206 | 0.118 / 0.190 | **1.61** (3/3) | 0.168 / 0.109 | **0.65** (0/3) |

### PPC to the pallidal phase

| cells | reduced: PV+ / PV− | reduced: PV−/PV+ (seeds PV− > PV+) | full: PV+ / PV− | full: PV−/PV+ (seeds PV− > PV+) |
|---|---|---|---|---|
| 58 | 0.105 / 0.178 | **1.70** (3/3) | 0.151 / 0.114 | **0.75** (0/5) |
| 603 | 0.114 / 0.178 | **1.56** (3/3) | 0.132 / 0.115 | **0.87** (0/3) |
| 1206 | 0.113 / 0.181 | **1.61** (3/3) | 0.155 / 0.110 | **0.71** (0/3) |

### ν·m (beta-modulated output per cell, Hz × √normalised beta)

| cells | reduced: PV+ / PV− | reduced: PV−/PV+ (seeds PV− > PV+) | full: PV+ / PV− | full: PV−/PV+ (seeds PV− > PV+) |
|---|---|---|---|---|
| 58 | 12.1 / 9.97 | 0.82 (0/3) | 10.3 / 6.54 | **0.64** (0/5) |
| 603 | 11.7 / 9.39 | 0.80 (0/3) | 9.25 / 6.74 | **0.73** (0/3) |
| 1206 | 11.9 / 9.55 | 0.80 (0/3) | 10.5 / 6.61 | **0.63** (0/3) |

### The two factors of ν·m: rate and beta loading m

| cells | rate (Hz), reduced: PV+ / PV− | rate (Hz), full: PV+ / PV− | m, reduced: PV+ / PV− (PV−/PV+) | m, full: PV+ / PV− (PV−/PV+) |
|---|---|---|---|---|
| 58 | 35.7 / 22.4 | 25.8 / 19.6 | 0.342 / 0.446 (1.30) | 0.399 / 0.327 (0.82) |
| 603 | 34.8 / 22.1 | 25.6 / 19.9 | 0.337 / 0.426 (1.26) | 0.360 / 0.335 (0.93) |
| 1206 | 35.0 / 21.9 | 25.8 / 19.7 | 0.341 / 0.436 (1.28) | 0.407 / 0.332 (0.82) |

The PV−/PV+ ratio of ν·m is the product of the rate ratio and the m ratio: reduced 0.63 × 1.28 ≈ 0.80, full 0.76 × 0.82 ≈ 0.63.

## Healthy, per type (same in both states)

In both states, healthy has PV−/PV+ > 1 on normalised beta in most seeds, as it should for the same healthy network. All the values are tiny. At 1206 cells the reduced and full healthy runs are the same runs, and their values are identical.

| cells | normalised beta, PV+ / PV− (reduced runs; full runs) | PPC (null reference), PV+ / PV− | ν·m, PV+ / PV− |
|---|---|---|---|
| 58 | 0.012 / 0.025; 0.011 / 0.023 | ≈0 / ≈0 (\|PPC\| ≤ 0.004) | 2.4 / 1.7; 2.4 / 1.6 |
| 603 | 0.0011 / 0.0042; 0.0030 / 0.0035 | ≈0 / ≈0 (\|PPC\| ≤ 0.001) | 0.89 / 0.50; 0.93 / 0.57 |
| 1206 | 0.0002 / −0.0016 (exact: 0.0002 / 0.0009) | ≈0 / ≈0 (\|PPC\| ≤ 0.001) | 0.30 / 0.30 |

Healthy ν·m is mostly the noise floor of the m estimator. With essentially no shared beta, m is tiny and its type ordering is not meaningful.

## Answers

**1. Does PV− still lock more tightly per spike than PV+? No: the ordering reverses in the full state.**
- In the reduced state, PV− locks about 1.6× more tightly than PV+ on normalised beta (1.59–1.69) and PPC (1.56–1.70), in every seed at every size.
- In the full state, PV+ locks more tightly at every size and in every seed (0/5, 0/3, 0/3 with PV− > PV+): PV−/PV+ is 0.65–0.87 on normalised beta and 0.71–0.87 on PPC.
- The reversal comes from both types moving:
  - **PV− locks much less:** PPC 0.18 → 0.11, normalised beta 0.19 → 0.11, a drop of about 40%.
  - **PV+ locks somewhat more:** PPC 0.11 → 0.13–0.16, normalised beta 0.12 → 0.13–0.17.
- PPC (locking to the pallidal phase) and normalised beta (pairwise, network-shared beta) give the same answer, so this isn't specific to one estimator.

**2. Which type carries more beta-modulated output per cell? PV+, by a wider margin than before.**
- PV+ has the larger ν·m in every run of both states.
- **Reduced state:** PV+ led on rate alone (rate ratio 0.63), partly offset by PV−'s tighter locking (m ratio 1.28), giving PV−/PV+ ≈ 0.80.
- **Full state:** PV+ leads on both factors. It fires faster (rate ratio 0.76) and locks more tightly (m ratio 0.82–0.93), so PV−/PV+ falls to 0.63–0.73. PV+ cells now carry about 1.4–1.6× the beta-modulated output of PV− cells, against 1.25× in the reduced state.
- In absolute terms, both types carry less per cell in the full state. PV− falls more (9.4–10.0 → 6.5–6.7) than PV+ (11.7–12.1 → 9.3–10.5).
- PV+ is about 20% of cells, so PV− still carries most of the population's total ν·m: PV+'s share is 0.26–0.29 in the full state, against 0.24 in the reduced state.

## Caveats

- **Placement differs at 603 cells.** In the full state, 603 cells uses measured Pvalb while 58 and 1206 use skew-normal PV+. PV+ locking is lowest at 603 (normalised beta 0.130 vs 0.158 and 0.168; PPC 0.132 vs 0.151 and 0.155), which looks like a placement effect on PV+ under the dorsal T3b input. The reversal holds under both placements. The earlier composition test found no measurable effect on the population beta profile; with PV+ at 20% of cells, a type-level difference of this size is consistent with that.
- **58 cells.** The reduced state has 3 seeds there and the full state 5. The type contrasts are unanimous across seeds at every size, so the seed counts don't affect the answer.
- **Healthy PPC** is computed against the seed-matched PD pallidal phase. It is a null reference, not a measurement of healthy locking.
