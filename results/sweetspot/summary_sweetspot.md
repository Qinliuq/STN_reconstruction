# Sweet spot, reopened: does absolute beta peak where PV+ density is highest?

**Status: paused at a stop condition (S1 at 603 cells, S2 and S3 complete; S4 healthy run seed 2 has 11 silent cells, see S4).** 3 seeds, 3 s, single wiring.
Model: F3b, GPe->STN PD synapse scale x1.0, scale-up rules of `sweeps/scaleup_common.py`. Nothing retuned.

**Question.** Jeon et al. 2022 (Fig. S9) hypothesised that the cellular composition and connectivity of the dorsolateral
and middle STN shape the DBS sweet spot. The clinical observable (macroelectrode LFP beta, Horn et al. 2017) is an
*absolute* quantity. The claim under test: PV+ cells fire about 2x faster, so where they are dense the STN emits more
beta-modulated output, even though, per spike, PV- cells are modulated at least as strongly (that earlier result
stands). **Match** = an interior maximum of absolute beta, roughly at axis 0.55-0.85, in every seed.

**Orientation (labelling assumption, not a result).** Model x = 1 is labelled dorsolateral, resting on Jeon et al.
2022's verbal placement of PV+ neurons in the dorsolateral and middle STN. Every maximum is reported twice: in model
coordinates and relative to the PV+ density peak of the same condition.

## Measures (`analyze_sweetspot.py`)

- **raw beta**: weighted mean pairwise 13-30 Hz cross-power of raw spike trains (Hz^2), not rate-normalised. For two
  cells, raw = nu_i nu_j c_ij, where c_ij is the per-spike (rate-normalised) cross-power.
- **nu*m**: per-cell rate x per-cell modulation loading m. **m is derived from the normalised beta:** m_i = (normalised
  beta cross-power of cell i with the leave-one-out population) / sqrt(network mean pairwise normalised beta). Under one
  common beta source this is the cell's loading, and the local mean of m_i m_j equals normalised beta, so
  **m ~ sqrt(normalised beta).** Cross-check in PD: nu x 2 sqrt(PPC) against the imposed GPe phase.
- **LFP-like sums**: the per-cell profile x cells per unit axis length (`*_lfp`). Raw beta x density^2 (`raw_beta_lfp2`)
  is a sensitivity variant: the power of a summed signal grows with the number of cell *pairs*.
- Per-spike normalised beta and PPC; rate overall and per type; cells, PV+ fraction and PV+ density per position.
- Kernel 0.12 at 0.05..0.95, as in every earlier profile. n_eff < 8 is flagged. At 603 cells only the PV+-only
  profiles are flagged (PV+ n_eff < 8 at x <= 0.30 under the skew-normal placement).

## S1 - reanalysis of the scale-up runs

**The spikes had to be regenerated.** The scale-up spike files were never committed (`sweeps/out/` is gitignored). The
runs are seeded, so I re-simulated the same specs. **Every rerun matches the committed scale-up bit for bit**: N58 PD s1
and all six N603 runs, on rates, synchrony and beta fraction. So S1 is a reanalysis of the same runs, not a new
condition. No silent cells, no cells below 1 Hz, no depolarisation block.

### 603 cells (exact, from spikes)

Geometry, the same in every run: **PV+ density peaks at x = 0.70**, while **PV+ fraction of neurons peaks at 0.90**.
Total cell density peaks at 0.40. As Jeon's mRNA-fraction panels suggested, density and fraction diverge: the bin-count
taper (0.3/0.7/1/.../0.7/0.3) pulls the density peak inward.

| measure | state | max (model x) | rel. PV+ peak | max/mean | dorsal end/max | seed maxima | interior? | match |
|---|---|---|---|---|---|---|---|---|
| **raw beta** | PD - healthy | **0.65** | -0.05 | 1.10 | 0.93 (drop = 2.2 sd) | 0.65, 0.70, 0.65 | interior, consistent | **yes** |
| raw beta | PD | 0.65 | -0.05 | 1.10 | 0.93 | 0.65, 0.70, 0.60 | interior, consistent | yes |
| **nu*m** | PD - healthy | 0.70 | 0.00 | 1.04 | 0.98 (drop = 0.7 sd) | 0.60, 0.85, 0.75 | interior, **not consistent** | yes (all in window) |
| nu*m | PD | 0.65 | -0.05 | 1.05 | 0.96 (2.7 sd) | 0.65, 0.70, 0.60 | interior, consistent | yes |
| nu x 2 sqrt(PPC) | PD | 0.70 | 0.00 | 1.05 | 0.96 | 0.65, 0.70, 0.70 | interior, consistent | yes |
| raw beta, LFP-like (x density) | PD - healthy | 0.60 | -0.10 | 1.31 | 0.38 | 0.60, 0.60, 0.60 | interior, consistent | yes |
| nu*m, LFP-like (x density) | PD - healthy | 0.60 | -0.10 | 1.25 | 0.40 | 0.55, 0.60, 0.60 | interior, consistent | yes |
| raw beta x density^2 | PD - healthy | 0.60 | -0.10 | 1.48 | 0.15 | 0.60, 0.60, 0.55 | interior, consistent | yes |
| rate | PD | 0.75 | +0.05 | 1.10 | 0.97 | 0.75 x3 | interior, consistent | - |
| rate PV+ / PV- | PD | 0.30* / 0.50 | | 1.02 / 1.03 | | | (* n_eff < 8 at x <= 0.30) | - |
| per-spike normalised beta | PD | 0.30 | -0.40 | 1.07 | 0.85 | 0.35, 0.20, 0.35 | interior, consistent | no |
| per-spike m | PD | 0.30 | -0.40 | 1.04 | 0.92 | 0.35, 0.20, 0.35 | interior, consistent | no |
| PPC | PD | 0.25 | -0.45 | 1.07 | 0.85 | 0.30, 0.10, 0.20 | interior, not consistent | no |

**Reading S1 (603 cells):**

- **Absolute beta has an interior maximum on the ventral flank of the PV+ density peak (0.65; 0.05 ventral of it), in
  3/3 seeds, inside the 0.55-0.85 window.** It is shallow: the dorsal end is 7% below the maximum (raw beta), a drop of
  about 2 seed sd. That is a weak but genuine interior maximum, not a monotonic rise to the dorsal edge.
- **nu*m PD - healthy is the noisiest version.** Healthy shared beta is tiny (network mean 0.0004-0.0085), so the
  healthy m_i = c_i / sqrt(B) is noise-dominated and that noise passes into the difference. PD nu*m alone is consistent
  (0.65/0.70/0.60). **I treat raw beta as the primary absolute measure:** it does not divide by sqrt(B).
- **Where the offset comes from** (`fig_decomposition.png`, PD seed 1): rate peaks at 0.75, per-spike m peaks at 0.35
  and falls toward the PV+ region, and nu*m peaks in between at 0.65. The absolute maximum sits just ventral of the PV+
  peak because the two factors pull against each other.
- **Within each type there is no peak at the PV+ peak:** PV- nu*m peaks at 0.55, and PV+ nu*m at 0.30 (flagged). The
  population maximum is compositional: it comes from the *mix* of fast PV+ cells, as the hypothesis requires.
- **LFP-like sums move the maximum ventral (0.60) and make it much sharper** (dorsal end at 15-40% of the maximum),
  because total cell density peaks at 0.40 and tapers toward both ends. This is why S5 (cell-density gradient) matters.

### Prediction check (endpoint ratios, dorsal 0.95 / ventral 0.05)

| measure | predicted (from 1206-cell endpoints) | 1206 cells, stored profiles (approx.) | 603 cells, exact |
|---|---|---|---|
| rate | 1.29 | 1.26 | 1.21 |
| nu*m | 1.14 | 1.15 (nu x sqrt beta) | 1.10 |
| raw beta | 1.31 | 1.31 (nu^2 x beta) | 1.22 |
| per-spike m | 0.89 | 0.91 (sqrt beta) | 0.93 |

The prediction holds in direction and roughly in size. **But the endpoint ratio hides the shape.** Every absolute
measure is non-monotonic, with its maximum in the interior (0.65-0.70) and the dorsal end below it.

### 1206 cells

*Exact reanalysis pending (reruns queued after S4).* The preview from the committed profiles (`s1_approx_from_profiles.csv`,
nu x sqrt(beta) and nu^2 x beta, which ignore the PV+/PV- rate mix inside a window) gives the same picture: PD - healthy
maximum at 0.70 (= the PV+ density peak), seeds 0.65/0.65/0.75, dorsal end at 0.92-0.95 of the maximum.

## S2 - measured Pvalb placement (the deciding control)

`pvp_placement='profile'` with the digitised Jeon 2022 Fig. 7H Pvalb fraction (the profile of condition 2b), 20% PV+,
600 cells (rounding in `generate_locs`), F3b, T1. PV+ density still peaks at **0.70**. The placement is broader than the
skew-normal: PV+ density max/mean is 1.58 (skew-normal 2.15), and PV+ fraction peaks at 0.80 with a dorsal/ventral ratio
of 3.4 (skew-normal 13.4).

| measure | state | max (model x) | rel. PV+ peak | max/mean | dorsal end/max | seed maxima | match |
|---|---|---|---|---|---|---|---|
| **raw beta** | PD - healthy | **0.50** | **-0.20** | 1.09 | 0.87 (drop = 2.7 sd) | 0.50, 0.55, 0.50 | **no** (interior, consistent, below 0.55) |
| nu*m | PD - healthy | 0.55 | -0.15 | 1.04 | 0.94 (3.5 sd) | 0.50, 0.60, 0.50 | no (2 of 3 seeds below 0.55) |
| nu*m | PD | 0.50 | -0.20 | 1.05 | 0.93 | 0.50, 0.55, 0.50 | no |
| nu x 2 sqrt(PPC) | PD | 0.55 | -0.15 | 1.05 | 0.93 | 0.55, 0.55, 0.50 | no (1 seed at 0.50) |
| raw beta, LFP-like (x density) | PD - healthy | 0.45 | -0.25 | 1.32 | 0.35 | 0.45, 0.50, 0.45 | no |
| nu*m, LFP-like (x density) | PD - healthy | 0.45 | -0.25 | 1.27 | 0.38 | 0.40, 0.45, 0.45 | no |
| raw beta x density^2 | PD - healthy | 0.45 | -0.25 | 1.52 | 0.14 | 0.45 x3 | no |
| rate | PD | 0.65 | -0.05 | 1.05 | 0.95 | 0.65 x3 | - |
| per-spike m | PD | 0.35 | -0.35 | 1.02 | 0.95 | 0.35, 0.05, 0.35 | no |

**Reading S2, plainly:**

- **The absolute-beta gradient does not disappear under the measured Pvalb placement.** Absolute beta still rises from
  the ventral end to an interior maximum and falls toward the dorsal end, consistently across seeds (dorsal end 13%
  below the maximum, 2.7 seed sd). So the interior maximum is *not* a skew-normal artefact.
- **But its position is partly a skew-normal artefact.** The maximum moves from 0.65 to **0.50**, 0.20 ventral of the
  PV+ density peak, and leaves the 0.55-0.85 window. **By the stated criterion, S2 is not a match.** It sits at the
  middle of the axis, not in the dorsolateral/middle band.
- **Why it moves** (`fig_decomposition.png`, PD seed 1): the rate gradient is weaker and broader (rate maximum 0.65;
  dorsal/ventral 1.11 vs 1.21), while per-spike m still peaks ventrally (0.35). With less rate to pull it dorsally, the
  product nu*m peaks at 0.50.
- **The LFP-like sums put the maximum at 0.45**, further ventral, again because total cell density peaks at 0.40.
- S3 (uniform PV+) tests whether this middle maximum needs PV+ at all or comes from geometry: per-spike m peaks
  ventrally, and the cell-density taper differs at the two ends.

## S3 - uniform PV+

`pvp_placement='uniform'`, 20% PV+, 600 cells, F3b, T1, 3 seeds. No silent cells, none below 1 Hz, no crashes.
With uniform placement, PV+ density simply follows total cell density, which peaks at **0.45** (that is the "PV+ peak"
used for the relative column). PV+ fraction is flat (max/mean 1.04).

| measure | state | max (model x) | rel. PV+ peak | max/mean | dorsal end/max | dorsal/ventral | seed maxima | match |
|---|---|---|---|---|---|---|---|---|
| **raw beta** | PD - healthy | **0.50** | +0.05 | 1.08 | 0.97 | **0.97** | 0.45, 0.50, 0.45 | no |
| nu*m | PD - healthy | 0.45 | 0.00 | 1.04 | 0.98 | 0.98 | 0.45, 0.50, 0.45 | no |
| raw beta, LFP-like (x density) | PD - healthy | 0.45 | 0.00 | 1.31 | 0.34 | 0.95 | 0.45, 0.50, 0.45 | no |
| rate | PD | 0.50 | +0.05 | 1.03 | 0.92 | 0.98 | 0.45, 0.50, 0.50 | - |
| per-spike m | PD | 0.50 | +0.05 | 1.01 | 0.99 | 1.01 | 0.45, 0.55, 0.95 (inconsistent) | - |

Side by side (raw beta, PD - healthy, per-cell average):

| placement | max (model x) | rel. PV+ density peak | dorsal/ventral | rate dorsal/ventral (PD) |
|---|---|---|---|---|
| S1 skew-normal | 0.65 | -0.05 | 1.22 | 1.21 |
| S2 measured Pvalb | 0.50 | -0.20 | 1.11 | 1.11 |
| S3 uniform | 0.50 | +0.05 | 0.97 | 0.98 |

**Reading S3, plainly:**

- **A mid-axis maximum does not need PV+ at all.** With PV+ spread uniformly, absolute beta still has a shallow,
  seed-consistent interior maximum at 0.45-0.50. It is geometric: cells near the middle of the axis have more
  neighbours (and fire ~3% faster) than cells at the tapered ends, and total density peaks at 0.40-0.45.
- **What PV+ adds is the dorsal/ventral asymmetry, not the hump.** Dorsal/ventral raw beta goes 0.97 (uniform) ->
  1.11 (Pvalb) -> 1.22 (skew-normal), tracking the rate asymmetry almost one to one (0.98 -> 1.11 -> 1.21). This is the
  ν-weighting the hypothesis predicts.
- **The S2 maximum (0.50) is at the same place as the uniform-control maximum (0.50).** Under the measured Pvalb
  profile, PV+ makes the dorsal side stronger but is not strong enough to move the maximum off the geometric centre.
  Only the skew-normal placement pulls it to 0.65, inside the 0.55-0.85 window.

## S4 - T3 hyperdirect topography

**Stopped at a stop condition (silent cells).** The first finished S4 run, healthy, Pvalb, T3, seed 2, has
**11 silent cells and 60 below 1 Hz**, all PV-, all at axis < 0.5. Mean rate rose from 12.5 Hz (T1) to 21.1 Hz.
T3 scales the cortical rate by 0.55-1.82 (mean 1), and the STN response is strongly convex in drive:

| axis bin | 0.0 | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|---|---|---|---|---|
| mean rate (Hz) | 1.6 | 1.9 | 2.0 | 2.3 | 3.7 | 14.7 | 33.3 | 51.9 | 58.8 | 60.2 |
| silent | 1 | 4 | 3 | 1 | 2 | 0 | 0 | 0 | 0 | 0 |

The dorsal cells fire at up to 77 Hz and are not blocked (no high-drive cell is silent), so this looks like ventral
under-drive, not depolarisation block. Per the brief, nothing has been retuned and S4 is not interpreted. The healthy
state under T3 is far from the 12.5 Hz calibration, so a PD - healthy difference would be dominated by the rate
redistribution itself.

## S5 - cell-density gradient

*Not yet run.* Switch `cfg.cell_density` (12 bin weights, same N; default None = unchanged). Planned gradient: linear
2:1 ventral:dorsal across the 12 bins. **The magnitude is an assumption.** The stereology paper (Front Neuroanat 2021,
15:749390, doi:10.3389/fnana.2021.749390) reports "a gradual decrease of density from the ventromedial to the
dorsolateral part" without a ratio in the text. It also notes PV density was sometimes higher dorsolaterally.

## Files

- Specs: `sweeps/sweetspot_common.py`, `sweeps/sweetspot.py`. Config `F3b_T3` in `src/configs.py`; `cfg.cell_density`.
- Analysis: `analyze_sweetspot.py`. Outputs: `per_run.csv`, `peaks.csv`, `table_sweetspot.md` (measure x condition x
  maximum), `profiles_mean.json`, `fig_sweetspot.png`, `fig_decomposition.png`, `decomposition.json`.
