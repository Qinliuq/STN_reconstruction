# Phase C: PD intrinsic and synaptic changes on configuration E (stop for review), 2026-12-02

**Setup**
- Configuration E, input seeds 1–5, 3 s runs (analysis from 0.5 s).
- GPe→STN synaptic scale 1.45 in every PD state.
- Depth is uniform 0.5 or graded.
- Healthy reference: E_healthy, unchanged. Identity check: rerunning the current code with the new switches off reproduces the stored E_healthy and E_P0_uniform05 spike trains bit-identically.
- PPC is paired per seed against E_healthy20 (20 s, same inputs).
- Spec: `sweeps/pd_state_E_C.py`. Analysis: `analyze.py` (paired.csv, per_seed.csv, profiles.*, delivered.csv) and `phaseC.py` (vs_P0.csv, rat_comparison.csv, stop_rules.csv, phaseC.txt).

**States**

| state | change vs P0 (PD only) | source |
|---|---|---|
| P0 | PD inputs, GPe→STN ×1.45 | Chu 2015 |
| P1 | + K_ATP 6.5e-6 S/cm² in both types | McIver 2019. **Fallback:** no lognormal fits both targets, see `../katp_lognormal/README.md`. In isolation this silences every PV− cell. |
| P2 | + cortical conductance ×0.34 | Chu 2017, asynchronous f×A |
| P2s | P2 with ×0.26 (sensitivity bound) | Chu 2017, evoked EPSC |
| P3 | P1 + P2 | |
| P0m | P0 + GPe baseline 4.3 Hz → realised GPe 13.7 Hz | Mallet 2008, ×0.43 in the activated state; baseline from a seed-1 calibration (6 → 15.1 Hz, 12 → 19.9 Hz) |

## 1. Stop rules: one fired

| label | mean STN (Hz) | PV+ | PV− | silent cells | block proxy | outside rat range? |
|---|---|---|---|---|---|---|
| healthy | 23.8 | 40.3 | 19.5 | 0 | 0 | no |
| P0 u / g | 21.3 / 21.5 | 37.5 / 37.8 | 17.0 / 17.2 | 0 | 0 | no |
| P1 u / g | 17.6 / 17.6 | 31.5 / 31.4 | 14.0 / 14.0 | 0 | 0 | no |
| P2 u / g | 12.0 / 11.9 | 25.5 / 25.7 | 8.5 / 8.3 | 0 | 0 | no, but 42–47 % of PV− cells are below 7.9 Hz |
| **P2s u / g** | 11.1 / 11.1 | 23.8 / 23.9 | **7.8 / 7.7** | 0 | 0 | **yes: PV− mean below the rat minimum (7.9 Hz)** |
| **P3 u / g** | 9.1 / 9.4 | 19.8 / 20.2 | **6.3 / 6.6** | 0 | 1 (u) | **yes: PV− mean below the rat minimum; 78 % of PV− cells below it** |
| P0m u / g | 29.7 / 29.7 | 46.4 / 46.5 | 25.3 / 25.4 | 0 | 0 | no |

- No mean rate falls below 2 Hz and no cell type enters depolarisation block.
- The one block-proxy cell (P3 uniform, seed 3, PV− gid 56) fired 9 spikes and then stayed silent for the last 1 s. At about 6 Hz that is a plausible stochastic pause. Without Vm it cannot be confirmed as block.
- **P2s and P3 trigger the "PD rates outside the held-out range" stop.**

## 2. PD − healthy separation (paired z, n = 5; PPC n = 4–5)

| state | norm β | PPC | β fraction | synchrony | bursts | PV+ rate | PV− rate | ν·m |
|---|---|---|---|---|---|---|---|---|
| P0 uniform 0.5 | 3.4 | 3.2 | 4.0 | 2.3 | 6.2 | −7.0 | −16.0 | 2.9 |
| P0 graded | 3.7 | 4.2 | 5.5 | 2.8 | 8.8 | −11.9 | −10.3 | 4.4 |
| P1 uniform 0.5 | 3.4 | 3.0 | 2.7 | 2.3 | 8.5 | −21.9 | −31.5 | 1.6 |
| P1 graded | 5.1 | 2.5 | 3.6 | 2.6 | 6.3 | −23.1 | −18.9 | 2.4 |
| P2 uniform 0.5 | 0.1 | 2.2 | −0.4 | −1.8 | 10.5 | −35.7 | −35.0 | −3.6 |
| P2 graded | 0.6 | 5.2 | 0.2 | −2.3 | 4.1 | −44.3 | −41.5 | −3.7 |
| P2s uniform 0.5 | 2.0 | 1.1 | 0.1 | −3.3 | 3.7 | −35.9 | −37.2 | −6.9 |
| P2s graded | 0.5 | 2.3 | 0.4 | −1.9 | 3.5 | −39.9 | −40.3 | −3.9 |
| P3 uniform 0.5 | 0.6 | 1.1 | −2.6 | −1.8 | 6.4 | −35.4 | −35.5 | −4.4 |
| P3 graded | 1.5 | 3.8 | −0.8 | −2.2 | 10.2 | −42.0 | −38.0 | −8.6 |
| P0m uniform 0.5 | **14.3** | 0.8 | **13.5** | 6.4 | **−5.4** | **+16.7** | **+36.0** | 19.2 |
| P0m graded | 5.4 | 2.3 | 6.5 | 3.2 | −5.2 | +13.0 | +32.0 | 9.2 |

Healthy values: norm β 0.0083, PPC −0.0002, β fraction 0.174, synchrony 0.0136, bursts 0.058, ν·m 3.03. Raw power is in paired.csv (comparison only).

**Scale 1.45 vs the Phase A bridge (2.0, uniform 0.5, 8 seeds)**
- Bursting separates much less: z 6.2 vs 20.5; graded 8.8 vs 19.5.
- The PD rate drop is smaller: PV+ −7.0 vs −22.7.
- Normalised β falls from 4.9 to 3.4. PPC is unchanged (3.2 vs 3.3).
- So at 1.45, P0 still separates from healthy under uniform depth on all five entrainment/pattern readouts, with z 2.3–6.2.

**The cortical loss (P2, P2s, P3) removes the β separation.**
- Normalised β, β fraction and synchrony return to healthy levels. Synchrony goes *below* healthy (z −1.8 to −3.3).
- Only PPC and bursts still separate.
- Likely mechanism: the PD cortical input carries its own β modulation (depth 0.20, `cortical_arrivals_v2`). Scaling its conductance by 0.34 removes that shared β and a large part of the excitatory drive.
- As ν falls, more PPC profile bins have n_eff < 8 under uniform depth: 2/19 in P0, 4 in P1, 6 in P2, 11 in P2s and P3. Population values use all 58 cells.

## 3. Per-spike entrainment vs P0 (paired z, n = 5): the prediction is not supported

| state | norm β | norm β PV+ | norm β PV− | PPC | PPC PV+ | PPC PV− |
|---|---|---|---|---|---|---|
| P1 uniform 0.5 | −1.1 (−8 %) | −0.8 | −0.6 | +0.3 (+7 %) | −0.5 | +0.6 |
| P1 graded | −1.5 (−21 %) | −0.5 | −1.4 | **−3.1 (−58 %)** | +0.1 | **−3.3** |
| P2 uniform 0.5 | −2.0 (−65 %) | −0.3 | −2.1 | −0.4 | 0.0 | −0.4 |
| P2 graded | −2.1 (−65 %) | −0.4 | −1.9 | −0.3 | +0.7 | −0.4 |
| P3 uniform 0.5 | −1.6 (−53 %) | −0.4 | −1.5 | −2.7 (−73 %) | −0.7 | −1.5 |
| P3 graded | −2.8 (−63 %) | **−4.1** | **−3.1** | −1.3 | −1.4 | −0.9 |
| P0m uniform 0.5 | −1.1 | **−6.1** | −0.5 | −1.3 (−69 %) | −1.4 | −1.1 |
| P0m graded | −2.5 | **−11.2** | −1.8 | −3.1 (−79 %) | **−14.0** | −2.7 |

- **No PD change raises per-spike entrainment to the imposed GPe β in either cell type relative to P0.**
- K_ATP (P1) is neutral under uniform depth and lowers PV− PPC under graded depth.
- The cortical loss lowers normalised β, mostly in PV−. That is consistent with cortical β being part of what normalised β measures.
- Within this model, then, the PD intrinsic and synaptic changes do not amplify pallidal β per spike. Their effect runs through rate.
- Caveat: K_ATP is the uniform fallback. It does not silence PV− in the network, where synaptic drive dominates (rate ×0.82, not ×0.29), but it is not the per-cell heterogeneity you asked for.

## 4. Held-out rat 6-OHDA STN units (45 distinct, urethane; rate and ISI CV only)

Model cells are pooled over 5 seeds (290 cells, 60 PV+ and 230 PV−). Rat rates: median 29.0 Hz [20.0, 42.3], range 7.9–103.5. Rat CV: median 1.32 [0.95, 1.98].

| label | all: median Hz (rat percentile), MWU p | PV+ median (pct), p | PV− median (pct), p | CV median (all), AUC vs rat |
|---|---|---|---|---|
| healthy | 20.4 (29), 0.002 | 40.4 (71), 3e-4 | 19.0 (22), <1e-4 | 0.68, 0.10 |
| P0 u | 17.6 (22), <1e-4 | 37.4 (64), 0.004 | 16.8 (22), <1e-4 | 0.75, 0.14 |
| P1 u | 14.8 (16), <1e-4 | 32.0 (53), 0.31 | 13.6 (13), <1e-4 | 0.78, 0.16 |
| P2 u | 8.8 (4), <1e-4 | 25.2 (42), 0.23 | 8.4 (4), <1e-4 | 0.70, 0.12 |
| P2s u | 8.2 (4), <1e-4 | 23.8 (40), 0.04 | 7.6 (0), <1e-4 | 0.71, 0.13 |
| P3 u | 6.8 (0), <1e-4 | 19.8 (24), 1e-4 | 6.0 (0), <1e-4 | 0.75, 0.16 |
| **P0m u** | **26.4 (47), 0.89** | 46.6 (80), <1e-4 | **24.2 (40), 0.08** | 0.62, 0.06 |

Graded depth gives the same values within ±0.4 Hz (rat_comparison.csv).

- **Rate.** Every P0–P3 state lowers STN rates relative to healthy and moves further below the rat distribution. In 6-OHDA rats, and in Mallet's description, STN is *hyperactive*.
  - Only P0m (the data-implied GPe rate) reverses the direction. Its population distribution is indistinguishable from the rat units (p = 0.89).
  - In P0m, PV+ sits high (80th percentile) and PV− lies within the rat distribution.
- **CV.** All states fail: model CV is 0.6–0.8 vs rat 1.32, AUC 0.06–0.18. This is the known mismatch: the model has no burst/pause phenotype.
  - The 2.5 s model trains also bias CV downward relative to ~100 s recordings.
- **Caveats.** Species and state differ: the rat units are urethane-anaesthetised and recorded in slow-wave activity, while the model is not anaesthetised. Rat units are not typed as PV+/PV−. This is a validation, not a fit.

## 5. Delivered input (mean over 5 seeds)

| label | GPe arrivals/s PV+ / PV− | GPe conductance nS/s PV+ / PV− |
|---|---|---|
| healthy | 100.9 / 89.7 | 110 / 79 |
| P0 | 96–98 / 87 | 151–155 / 111 (×1.40) |
| P1 / P2 / P3 | 91 / 81, 82 / 73, 76–77 / 70 | 144 / 104, 129–130 / 94, 120–122 / 89 |
| P0m | 47.5 / 40.4 | 75 / 52 (×0.67 of healthy) |

- The rate-based STN→GPe feedback lowers GPe arrivals as STN rates fall (P2/P3), as designed.
- At the Mallet GPe rate, the ×1.45 synapse scale does not compensate for the halved arrival rate. Net pallidal inhibition is about a third *below* healthy.

## 6. Which PD state? Recommendation: P1, with stated limits

| criterion | P0 | P1 | P2 | P3 | P0m |
|---|---|---|---|---|---|
| slice targets (McIver, Chu 2017) | neither | McIver (fallback form) | Chu 2017 | both | neither |
| separates from healthy under uniform 0.5 | yes, all 5 (z 2.3–6.2) | yes, all 5 (z 2.3–8.5) | PPC and bursts only | PPC (1.1) and bursts only | β, sync; **bursts reversed**; PPC no |
| held-out rate match | below (22nd percentile) | below (16th) | far below | **stop rule** | **matches** |

- **P1** is the only state that adds a slice-measured mechanism and keeps separation on all five readouts under uniform depth, with every cell type inside the rat rate range. Its weakness is rate: the population median sits at the rat 16th percentile, and the rate moves further from the data than P0.
- **P3** best matches the slice targets on paper. But it trips the held-out stop rule, and it loses the β/synchrony separation under uniform depth. The Chu 2017 cortical loss, applied to the model's single cortical drive, removes too much excitation and the cortical β with it.
- **P0m** best matches the held-out rates and is the only state with the data's hyperactive direction. But it reverses bursting (fewer bursts than healthy) and loses PPC separation. It is also a P0 variant, not a slice-target state.

**Results that undermine earlier tables**
1. At the measured GPe→STN scale (1.45), the PD bursting separation is about a third of the v2/Phase A value (z ≈ 6–9 vs ≈ 20).
2. All P0–P3 PD states *lower* STN rates, opposite to the rat 6-OHDA data. Rate-based conclusions from earlier tables carry that direction error.
3. No PD intrinsic or synaptic change increases per-spike entrainment to pallidal β. So any Phase D rescue acts on rate and on the imposed β, not on an amplification mechanism.

**For your decision before Phase D**
1. Confirm P1, or pick another state.
2. K_ATP: keep the uniform fallback, or try per-type distributions (sketched in `katp_lognormal/README.md`).
3. Optionally, a P1 + Mallet-GPe combination. It has not been run.
