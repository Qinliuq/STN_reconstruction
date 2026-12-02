# Phase A: does PD separate from healthy on configuration E? (P0, inputs only), 2026-12-01

**Setup**
- **Configuration E** (`src/configs.py`) = D + F1 + F2 + T1. Every output carries `config_name = E`.
- **Seeds and runs.** Input seeds 1–8 (ctx s, gpe 100 + s), one network (loc 1, conn 4), 3 s per run, analysis from 0.5 s.
  - Spec: `sweeps/pd_state_E.py`. Analysis: `../analyze.py`, written and committed before the full results.
- **Conditions.** Healthy reference per seed. PD P0 (cortical and GPe parkinsonian inputs, GPe→STN synaptic scale 2.0) under:
  - **uniform** depth 1.0 in every GPe group (`beta_width 1e9`, as `Dref_uni_pd` / ctx_topography);
  - **graded** depth (configuration D): 0.2–0.99 by group, mean 0.50;
  - **uniform 0.5** (supplementary, added after the first two were analysed): depth 0.5 in every group, the same mean depth as graded.
    I added it because uniform 1.0 delivers about 2× the graded mean pallidal beta. Uniform vs graded therefore mixes "no topography"
    with "more beta".
- **Reproducibility.** E seeds 1–5 reproduce the stored T1 + F1 + F2 rates (`results/ctx_topography/rates.csv`) to every reported digit:
  healthy 40.32 / 19.53 Hz; graded PD 35.44 / 16.07; uniform PD 35.51 / 16.21. This was run on NEURON 8.2.7.
- **Statistic.** z = mean(PD_s − healthy_s) / SE over seeds, paired by input seed, n = 8.
  - **PPC is the exception.** Healthy beta episodes are rare (0.5 Hz × 0.15 s), so only 2 of 8 healthy seeds have a valid per-seed PPC
    on 3 s runs. A paired per-seed PPC is therefore not estimable.
  - PPC is compared unpaired instead: PD seeds (n = 6–7 valid) against healthy pooled over the 8 seeds, with the SE of the PD seeds.
  - The healthy pooled PPC is ≈ 0 (−0.002; PV+ 0.000, PV− −0.002), so the PPC difference is essentially the PD locking itself.
  - A paired PPC would need healthy runs of about 20 s or longer.

## PD − healthy, population, in SE units (z); paired n = 8 unless noted

| readout | uniform 1.0 | uniform 0.5 (matched mean) | graded | healthy → PD (graded) |
|---|---|---|---|---|
| rate-normalised beta C/(ν_iν_j) | **6.2** | **4.9** | **3.4** | 0.0080 → 0.0201 |
| PPC magnitude (unpaired, n 7/7/6) | **10.8** | **3.3** | **5.9** | −0.002 → 0.040 |
| beta fraction | **5.7** | **2.9** | **2.6** | 0.178 → 0.222 |
| synchrony (10 ms corr) | **5.8** | **3.2** | **2.8** | 0.012 → 0.019 |
| fraction of spikes in bursts | **22.1** | **20.5** | **19.5** | 0.056 → 0.170 |
| PV+ rate (Hz) | −17.5 | −22.7 | −18.5 | 40.6 → 35.7 (−12%) |
| PV− rate (Hz) | −19.6 | −24.7 | −20.5 | 19.7 → 16.1 (−18%) |
| ν·m (Hz) | **6.7** | **3.7** | **2.6** | 3.0 → 3.9 |
| raw beta power (comparison only) | 5.3 | 2.4 | 2.0 | 0.028 → 0.036 |

## Per type (z)

| | uniform 1.0 PV+ / PV− | uniform 0.5 PV+ / PV− | graded PV+ / PV− |
|---|---|---|---|
| normalised beta | 5.0 / 6.0 | 3.7 / 4.4 | 4.2 / 3.0 |
| PPC (unpaired) | 8.1 / 9.4 | 2.0 / 3.1 | 6.8 / 5.5 |
| beta fraction | 5.0 / 5.5 | 2.8 / 2.1 | 2.9 / **1.5** |
| synchrony | 5.4 / 4.7 | 2.4 / 2.9 | 3.4 / 2.2 |
| bursts | 16.9 / 18.0 | 10.2 / 28.8 | 9.0 / 36.9 |
| ν·m | 4.7 / 6.6 | 2.5 / 2.7 | 3.0 / 2.0 |

PV+ is 12 cells per run, so its per-type values have larger seed SE.

## Profiles along x (PD − healthy, mean of seeds; * = n_eff < 8, flagged)

| x | 0.05* | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 | 0.75 | 0.85 | 0.95* |
|---|---|---|---|---|---|---|---|---|---|---|
| normalised beta ×10⁻³, uniform 1.0 | 37.4 | 37.8 | 39.5 | 39.5 | 36.2 | 33.9 | 35.9 | 37.7 | 37.0 | 31.4 |
| uniform 0.5 | 9.0 | 11.2 | 13.2 | 12.8 | 11.5 | 11.4 | 12.5 | 12.9 | 9.9 | 4.3 |
| graded | 0.7 | 2.0 | 5.4 | 9.1 | 12.8 | 18.8 | 23.3 | 23.6 | 19.8 | 14.6 |
| ν·m (Hz), uniform 1.0 | 1.9 | 1.9 | 2.2 | 2.5 | 2.8 | 3.1 | 3.2 | 3.2 | 3.2 | 2.6 |
| uniform 0.5 | 0.17 | 0.36 | 0.66 | 0.76 | 0.82 | 0.92 | 0.98 | 0.94 | 0.71 | −0.01 |
| graded | −0.49 | −0.33 | 0.01 | 0.41 | 0.94 | 1.74 | 2.16 | 2.05 | 1.82 | 1.36 |

- **n_eff.** n_eff is 7.9 at 0.05 and 0.95; all interior bins are ≥ 13.6. The PPC profile n_eff is 5.7 / 5.9 at the ends and 9.5–15.8 inside.
- **Uniform 1.0.** The normalised-beta difference is flat along x. No bin's maximum clears 2 SE above the profile mean (peak − mean 3.1 vs SE 7.4), and every bin is ≥ 3.5 SE above zero.
- **Uniform 0.5.** Flat in the interior. The flagged dorsal end bin is weak.
- **Graded.** Rises from ~0 ventrally to 23 × 10⁻³ at 0.65–0.75, the imposed drive centre.
  - The ventral third (x ≤ 0.25) does not separate per spike: the minimum z is 0.1.
  - The ν·m difference is negative at the ventral end (−0.49 Hz at 0.05, flagged).

## Delivered input (log; mean over seeds)

| | GPe arrivals/cell/s PV+ / PV− | delivered GPe conductance nS/s PV+ / PV− |
|---|---|---|
| healthy | 99.0 / 88.8 | 109 / 78 |
| PD graded | 92.6 / 84.1 | 203 / 148 |
| PD uniform 1.0 | 93.8 / 84.3 | 206 / 148 |
| PD uniform 0.5 | 93.5 / 83.5 | 205 / 147 |

- The rate-based STN→GPe feedback is unchanged: GPe arrival rates fall ~5–7% in PD because STN rates fall.
- Delivered GPe conductance rises ×1.86–1.90, the synaptic scale of 2.0 net of the lower arrival rate. It is the same at all three depths.

## Plain answer

1. **PD separates from healthy per spike under uniform pallidal depth.**
   - All four per-spike beta readouts separate at uniform depth 1.0: normalised beta, PPC, beta fraction and synchrony (5.7–10.8 SE). So does ν·m (6.7 SE).
   - They still separate at uniform depth 0.5, which matches the graded condition's mean depth (2.9–4.9 SE).
   - The separation is spatially flat.
   - **So the PD state is not carried by the hand-set topography.** Graded depth only redistributes it along the axis.
   - At the same mean depth, graded and uniform 0.5 give similar population z: normalised beta 3.4 vs 4.9, beta fraction 2.6 vs 2.9, synchrony 2.8 vs 3.2. The graded PPC is larger (5.9 vs 3.3).
2. **Under graded depth, the ventral third of the STN does not separate per spike.**
   - The topography does not create the PD state. It does create the dorsal localisation, and it removes the PD signature ventrally.
3. **Bursting and rate are depth-independent.**
   - Burst fraction rises ×3 (19.5–22.1 SE), and PV+ / PV− rates fall 12–19% (17–25 SE), equally at every depth. These come from the PD input statistics and the GPe→STN scale of 2.0, not from pallidal beta.
   - **The PD rate change is a decrease.** Phase C compares it against the held-out rat 6-OHDA rates.
4. **The weakest per-spike separations, all under graded depth:**
   - PV− beta fraction (1.5 SE), PV− ν·m (2.0 SE) and PV− synchrony (2.2 SE).
   - Population ν·m (2.6 SE) and population beta fraction (2.6 SE).
5. **Raw beta power separates less than the per-spike measures at graded depth** (2.0 SE). Earlier tables based on raw power understated the PD
   separation per spike, because PD rates are 12–18% lower.

## Addendum (Phase C item 5): PPC paired per seed against 20 s healthy references

E_healthy20 runs 20 s (analysis from 0.5 s) for seeds 1–8 with the same inputs as E_healthy. Healthy PPC is then valid in all 8 seeds, and it is ≈ 0 (population −0.0006).
Pairing is now limited by the 3 s PD runs, where PPC is valid in 6–7 of 8 seeds. Output: `results/pd_state_E/phaseA_ppc20/`.

| PD condition | n | PD PPC | paired z | (earlier unpaired z) | PV+ z | PV− z |
|---|---|---|---|---|---|---|
| uniform 1.0 | 7 | 0.081 | 11.7 | 10.8 | 8.2 | 9.9 |
| uniform 0.5 | 7 | 0.030 | 3.4 | 3.3 | 2.0 | 3.0 |
| graded | 6 | 0.040 | 6.2 | 5.9 | 6.9 | 5.6 |

The paired values confirm the unpaired ones. Relative changes (`rel_pct`) are meaningless here because healthy PPC is ≈ 0.
