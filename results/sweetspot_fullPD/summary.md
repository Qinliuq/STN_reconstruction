# Sweet-spot and LFP results in the full PD state

The full PD state is G1+G2+G3+C2+C1 at c = 0.2 (from `results/pd_direction/`): 603 cells, 3 s, seeds 1-3, LFP recorded.
It is compared row for row with the reduced PD state used in `results/sweetspot/`.
Analysis: `analyze_fullPD.py`, which reuses analyze_sweetspot, ratio_analysis, lfp_analysis, lfp_placement and
pd_direction/analyze_direction unchanged. Nothing was retuned. Sweep spec: `sweeps/sweetspot_fullPD.py`, 20 runs.

**Healthy runs reused.** H-P and H-U were reused after an exact-reproduction check of seed 1: 25086 spikes each,
identical spikes, identical LFP.

**Status rule.**
- holds = same direction in every seed and the maximum within 0.1 of the old position (edge vs interior unchanged).
- weakens = same direction but smaller (< half the old effect), or some seeds out.
- fails = direction or position changes.

There is one extra rule for the phase control: a U shape also needs both ends to be at least 0.5 of the maximum.

**Sizes.** Placement 3 has 1 seed in the full PD state. Every other condition has 3 seeds.

**Data files.**
- Claims table: `summary_tables.md`
- Spike profiles: `peaks.csv`, `fig_sweetspot.png`
- Ratios: `ratios.md`, `fig_ratio.png`
- LFP: `lfp.md`, `fig_lfp.png`, `detail/`
- Directions: `directions.csv`, `per_seed.csv`

In every figure the reduced-state curves are drawn faint and dashed.

## 1. Holds / weakens / fails

| claim | reduced PD state (old) | full PD (new) | status |
|---|---|---|---|
| F-P raw beta, PD − healthy | max 0.95, d/v 5.84 | max 0.95 in all seeds, d/v 4.86 (4.34–5.61) | **holds** |
| F-P raw beta, PD | max 0.95, d/v 5.82 | max 0.95 in all seeds, d/v 4.77 | **holds** |
| F-P nu·m, PD | max 0.95, d/v 2.42 | max 0.95 in all seeds, d/v 2.18 | **holds** |
| F-P normalised beta | max 0.95, d/v 2.55 | max 0.95 in all seeds, d/v 3.60 | **holds** (stronger) |
| F-P PPC | max 0.95, d/v 2.49 | max 0.95 in all seeds, d/v 3.60 | **holds** (stronger) |
| F-P rate | max 0.90 (interior), d/v 1.51 | max 0.80 (seeds 0.85, 0.70, 0.85), d/v 1.15 | **weakens** |
| Topography F-P/F-PT1 | 1.1 → 5.9, max 0.95 | 1.0 → 5.6, max 0.95 in all seeds | **holds** |
| Composition F-P/F-U: small and follows rate | 0.95–1.05, r 0.99 (0.90–0.97) | 3 seeds: 0.91–1.03, r 0.76 (0.43, −0.36, 0.82) | **fails** (3 seeds) |
| Composition, 6 seeds vs placement noise floor (§5) | — | 0.90–1.01; inside the noise band at 19/19 positions; global p = 0.062 | **no measurable effect** |
| Phase control F-P0: U shape | min 0.55; ends 0.96 / 1.00 of max | min 0.65 in all seeds; ends 1.00 / 0.20 (ventral / dorsal) | **weakens** |
| Phase control F-P0: population beta far below F-P | ×0.03 (10 vs 296 Hz²) | ×0.10 (5 vs 52 Hz²; seeds 0.08–0.11) | **holds** |
| LFP monopolar max, mid / above row | 0.70 / 0.80 | 0.70 / 0.80 | **holds** |
| LFP bipolar max at the dorsal end pair | 18/18 cases; end/interior 2.96 | 18/18 cases; end/interior 2.51 | **holds** |
| LFP bipolar cancellation, interior pairs (mid; above) | 0.89; 0.90 | 0.85; 0.92 | **holds** |
| Placement 2, mid / above row | dorsal end; 0.95/inner 1.48 / 1.99 | dorsal end in all seeds; 1.27 / 1.82 | **holds** |
| Placement 3, mid / above row | dorsal end; 1.57 / 2.16 | dorsal end (1 seed); 1.24 / 1.59 | **holds** |
| Placement 2 + shell, mid / above row | dorsal end; 1.67 / 2.01 | dorsal end in all seeds; 1.35 / 1.84 | **holds** |

The dorsal gradient survives in absolute output, in both raw beta and nu·m. So the c = 0.1 fallback was not needed.

## 2. Direction check at 603 cells (PD vs matched healthy)

Every condition and every seed moves in the PD direction. No cell is silent and none is below 1 Hz.
Values are healthy → full PD (ratio range). Seeds up is 3/3 for every measure.

| condition | rate (Hz) | burst rate | burst fraction | normalised beta | synchrony | CV |
|---|---|---|---|---|---|---|
| F-P | 12.6 → 21.1 (×1.67–1.69) | ×10.9–11.9 | 0.056 → 0.38 | 0.004 → 0.116 | 0.0015 → 0.046 | 0.78 → 1.08 |
| F-U | 12.5 → 21.1 (×1.67–1.69) | ×11.2–12.4 | 0.054 → 0.38 | 0.004 → 0.118 | 0.0014 → 0.045 | 0.78 → 1.08 |
| F-P0 | 12.6 → 19.6 (×1.55–1.57) | ×10.0–11.1 | 0.056 → 0.38 | 0.004 → 0.014 | 0.0015 → 0.005 | 0.78 → 1.08 |
| F-PT1 | 12.6 → 20.0 (×1.58–1.60) | ×10.1–11.5 | 0.056 → 0.39 | 0.004 → 0.055 | 0.0015 → 0.020 | 0.78 → 1.09 |
| Placement 2 / 3 / shell | ≈21.0 (×1.66–1.69) | ×10.5–12.8 | ≈0.38 | ≈0.116 | ≈0.045 | ≈1.08 |

Synaptic conductance, healthy → PD: GPe 8.76 → 12.38 nS; cortex → 4.18 nS.

The full PD state fixes the two things the reduced state got wrong:
- Burst fraction now rises about ×7 (reduced state: ×1.7–2.0).
- CV now rises (×1.37). In the reduced state it fell in 0/3 seeds up.
- The rate rise is more moderate: ×1.68 instead of ×2.35.

## 3. Surprises

1. **Absolute beta is about 5.6× lower.**
   - Population raw beta in F-P is 52.5 Hz², against 295.8 Hz² in the reduced state.
   - Normalised beta is 0.116 vs 0.329. At the dorsal end, PD − healthy raw beta is about 100 Hz² instead of about 550.
   - Every gradient and ratio survives, so this is a size change, not a shape change.
   - It is probably the cost of C2 (cortical drive ×0.7) plus the stronger, more bursty GPe input. That input adds broadband, non-beta power, which is why the normalised measures get *steeper* (d/v 2.55 → 3.60).
2. **The composition claim fails because the rate gradient it followed has almost vanished.**
   - The Pvalb/uniform rate ratio is now 0.97–1.02 across the axis (reduced state: 0.94–1.04).
   - With so little signal, the correlation is noise-dominated: one seed is r = −0.36.
   - The composition effect itself stays small, with a largest deviation of 9%.
   - So the conclusion "composition hardly matters" still stands. What no longer holds is the mechanism "via rate".
3. **The anti-phase control changes shape.**
   - At 0° the PD − healthy beta profile is now highest ventrally and falls dorsally: ends 1.00 / 0.20, with a shallow interior trough at 0.65. In the reduced state it was a symmetric U.
   - F-P0 still sits about 10× below F-P in population beta.
   - The dorsal cancellation at 0° is now stronger than the dorsal build-up of the burst-driven background.
4. **The LFP dorsal peak is a little less dominant** (end/interior 2.96 → 2.51; placements 1.5–2.2 → 1.2–1.8).
   It still falls at the dorsal end in every case.
5. **The rate peak moves inward** (0.90 → 0.80) and flattens (d/v 1.51 → 1.15).
   The beta topography no longer comes from a rate topography. It comes from phase-locking (PPC d/v 3.6).

## 4. The one rerun to do next (done: see §5)

**F-P and F-U, seeds 4-6** (6 runs, about 3 h with LFP; about 1.5 h without).
Composition is the only claim that fails, and the failure looks like noise on a near-flat ratio (seeds r = 0.43, −0.36, 0.82).
Six seeds would show whether "composition follows rate" is truly gone in the full PD state, or only too small to measure at n = 3.
No other claim depends on more seeds. Placement 3 seeds 2-3 can come later if a full 3-seed table is wanted.

## 5. Composition with 6 seeds and a placement noise floor

Details: `composition/composition.md`, `composition/fig_composition.png`, `composition/profiles.csv`,
`composition/per_seed.csv`. Runs: `sweeps/sweetspot_fullPD_comp.py`, 30 runs with LFP off.

**Design.**
- F-P and F-U at placement 1, seeds 1–6.
- Noise floor = F-U2/F-U: uniform PV+ at placement 2 vs placement 1, seed matched. This is a like-for-like floor, because Pvalb and uniform runs already differ in cell positions and wiring.
- Noise band = 1 × exp(±2 RMS of log F-U2/F-U across seeds) at each position.
- The decision rule is in the script header. It was fixed before seeds 4–6 were analysed.

**Verdict by the rule: no measurable composition effect in the full PD state.**

1. **Different from 1?**
   - The seed mean runs from 0.90 to 1.01. The SD across seeds is 2–11% (log).
   - The ratio dips about 10% ventrally (0.15–0.25), where the uncorrected pointwise 95% interval excludes 1.
   - The global sign-flip test over all 19 positions gives p = 0.062. The smallest possible p with 6 seeds is 0.031.
   - Dorsally, 0.45–0.95, the ratio is 0.99–1.01.
2. **Consistent shape?** Only partly.
   - Mean pairwise r of the seed profiles is 0.21 (−0.80 to 0.90). Five of the six seeds share the ventral dip (leave-one-out r 0.5–0.8); seed 2 doesn't (−0.58).
   - The floor's pairwise r is −0.05.
3. **Against the noise floor.**
   - The seed mean sits inside the band at 19/19 positions.
   - Per seed curves, 74–100% of positions fall inside.
   - RMS |log ratio| is 0.070 for composition vs 0.053 for the floor (paired p = 0.44).
4. **Beta–rate correlation (not gated).** r = 0.88 for the seed-mean profile; by seed 0.44, −0.34, 0.82, 0.18, 0.80, 0.89. The rate ratio spans only 0.970–1.017.
5. **Cross-check.** The composition ratio from the LFP-recorded pairs and the non-LFP pairs at seeds 1–3 is the same (RMS difference in log 0.001). The LFP's effect on spikes is negligible for this measure.

**Reading.**
- The stronger form of the old claim holds. In the full PD state, swapping measured Pvalb for uniform PV+ changes the beta profile no more than redrawing the network does.
- What's left is a possible ventral reduction of about 10%, which tracks the 3% lower ventral rate (r 0.88 at the mean). It sits at the edge of detectability with 6 seeds (p = 0.06).
- The dorsal tilt of the reduced state, about +5% at 0.95, is gone: 0.99 now.
- The 3-seed "fails" above was noise, as suspected. With 6 seeds the beta–rate correlation comes back at the seed-mean level, but it is still unstable seed by seed.
