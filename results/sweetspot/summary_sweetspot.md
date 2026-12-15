# Sweet spot, reopened: does absolute beta peak where PV+ density is highest?

**Status: complete. S1 (603 and 1206 cells, exact), S2, S3, the S2/S3 ratio, T3b (replaces S4) and the S2 LFP rerun.
S4 (T3) stopped and not interpreted; S5 skipped (see below).** 3 seeds, 3 s, single wiring.
Model: F3b, GPe->STN PD synapse scale x1.0, scale-up rules of `sweeps/scaleup_common.py`. Nothing retuned.

**Question.** Jeon et al. 2022 (Fig. S9) hypothesised that the cellular composition and connectivity of the dorsolateral
and middle STN shape the DBS sweet spot. The clinical observable (macroelectrode LFP beta, Horn et al. 2017) is an
*absolute* quantity. The claim under test: PV+ cells fire about 2x faster, so where they are dense the STN emits more
beta-modulated output, even though, per spike, PV- cells are modulated at least as strongly (that earlier result
stands). **Match** = an interior maximum of absolute beta, roughly at axis 0.55-0.85, in every seed.

**Orientation (labelling assumption, not a result).** Model x = 1 is labelled dorsolateral, resting on Jeon et al.
2022's verbal placement of PV+ neurons in the dorsolateral and middle STN. Every maximum is reported twice: in model
coordinates and relative to the PV+ density peak of the same condition.

## Conclusions so far, plainly

- **(a) The interior maximum is geometric.** With PV+ placed uniformly (S3), absolute beta still has a seed-consistent
  interior maximum at 0.45-0.50. It follows cell density and neighbour count, not PV+. Expected density is a plateau
  peaking at 0.50; the sampled peak is 0.40 at 603 cells. See the geometry caveat under S1.
- **(b) PV+ composition tilts beta output dorsally, in proportion to the rate gradient.** Divided seed by seed by the
  uniform control, the PD - healthy raw-beta excess rises from ventral to dorsal and tracks the PD firing-rate ratio
  almost exactly (correlation 0.97 for measured Pvalb, 1.00 for skew-normal; dorsal/ventral 1.14 vs rate 1.14, and
  1.25 vs 1.24). The ratio plateaus where PV+ *fraction* is highest (0.80-0.95), not at the PV+ *density* peak (0.70).
- **(c) With the measured Pvalb placement, composition alone does not place the maximum in the 0.55-0.85 window.**
  The tilt is +-6% around 1, too weak to move the geometric maximum (0.50) off-centre. Only the skew-normal
  placement (a +-10% tilt) pulls it into the window: to 0.65 at 603 cells, and to 0.70 at 1206 cells. At 1206 cells
  the total-density hump itself sits at 0.55 rather than 0.40, so geometry and tilt both help there.
- **(d) Motor-territory cortical beta on the GPe's common phase (T3b) does not create a dorsal sweet spot; it carves a
  null in the middle.** Cortical excitation that peaks when GPe inhibition peaks pushes STN the opposite way. Dorsal
  cells (strong cortical beta) lock about 140 deg away from ventral cells (GPe-dominated). Locking collapses where the
  two drives balance, at 0.55 in every seed. Spike raw beta (PD - healthy) has an interior *minimum* there (10-12% of
  its maximum) and maxima at both ends. Population raw beta falls tenfold (9-10 vs 96-104 Hz^2). T3b / S2 is below 1
  everywhere (0.08-0.90). The monopolar LFP proxy shows the opposite: it *rises* about 2.7x and peaks at 0.80, because
  the LFP follows the beta-modulated synaptic current, not output synchrony. This hangs on one assumption, the
  cortical phase relative to GPe ("same common phase" taken literally as 0 deg). The 180 deg alternative is switchable
  (`ctx_motor_beta['phase_deg']`) but has not been run.
- **(e) Bipolar LFP (proxy): beta is largest where the field changes, not where it is largest.** Bipolar referencing
  cancels 80-88% of the monopolar beta (99% between interior pairs in S2). The bipolar maximum sits at the boundary
  pairs (0.95, then 0.15), where the field falls off at the edge of the cell population. The dorsal boundary wins
  because the PV+ tilt makes the dorsal field stronger. Inside the nucleus the bipolar maximum is not at the
  monopolar or spike maximum. In T3b it sits at 0.55-0.65, on the phase-reversal zone, and the bipolar signal
  vanishes at 0.75, right at the monopolar peak. Details in the LFP section below.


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

| measure | predicted (from 1206-cell endpoints) | 1206 cells, stored profiles (approx.) | 1206 cells, exact | 603 cells, exact |
|---|---|---|---|---|
| rate (PD) | 1.29 | 1.26 | 1.26 | 1.21 |
| nu*m (PD) | 1.14 | 1.15 (nu x sqrt beta) | 1.12 | 1.10 |
| raw beta (PD - healthy) | 1.31 | 1.31 (nu^2 x beta) | 1.25 | 1.22 |
| per-spike m (PD) | 0.89 | 0.91 (sqrt beta) | 0.91 | 0.93 |

The prediction holds in direction and roughly in size. **But the endpoint ratio hides the shape.** Every absolute
measure is non-monotonic, with its maximum in the interior (0.65-0.70) and the dorsal end below it.

### 1206 cells

**Exact, from spikes** (`sweeps/sweetspot_s1206.py`, the scale-up specs re-simulated; 1206 cells in every run).
No silent cells, no cells below 1 Hz, no depolarisation block. Mean rate is 12.5-12.7 Hz healthy and 24.4-24.7 Hz PD;
population raw beta in PD is 99-102 Hz^2. Geometry: PV+ density peaks at 0.70 (as at 603) and PV+ fraction at 0.95.
**Total cell density peaks at 0.55** (0.40 at 603). See the geometry caveat below: this is placement sampling noise
on a flat plateau, not a difference in the bin profile. No n_eff < 8 flags except the PV+-only profiles at x <= 0.25.

| measure | state | max (model x) | rel. PV+ peak | max/mean | dorsal end/max | seed maxima | interior? | match |
|---|---|---|---|---|---|---|---|---|
| **raw beta** | PD - healthy | **0.70** | 0.00 | 1.12 | 0.91 | 0.65, 0.65, 0.75 | interior, consistent | **yes** |
| nu*m | PD - healthy | 0.70 | 0.00 | 1.06 | 0.96 | 0.65, 0.65, 0.75 | interior, consistent | yes |
| nu x 2 sqrt(PPC) | PD | 0.65 | -0.05 | 1.06 | 0.96 | 0.65, 0.65, 0.70 | interior, consistent | yes |
| raw beta, LFP-like (x density) | PD - healthy | 0.60 | -0.10 | 1.33 | 0.38 | 0.60, 0.60, 0.65 | interior, consistent | yes |
| raw beta x density^2 | PD - healthy | 0.60 | -0.10 | 1.53 | 0.15 | 0.60, 0.60, 0.60 | interior, consistent | yes |
| rate | PD | 0.75 | +0.05 | 1.11 | 0.99 | 0.80, 0.75, 0.75 | interior, consistent | - |
| per-spike normalised beta / m / PPC | PD | 0.30 | -0.40 | 1.05-1.10 | 0.80-0.89 | 0.30 x3 (PPC 0.25, 0.30, 0.30) | interior, consistent | no |

**Reading (1206 cells).** The preview from the stored profiles is confirmed exactly: PD - healthy raw beta peaks at 0.70,
at the PV+ density peak, in 3/3 seeds. The dorsal end is 9% below the maximum. Compared with 603 cells, the maximum
moves 0.05 dorsal and is slightly sharper (max/mean 1.12 vs 1.10). The decomposition is unchanged: rate peaks at 0.75
and per-spike modulation at 0.30, and the absolute maximum sits between them. The skew-normal placement meets the match
criterion at both sizes. The deciding control is still S2: with the measured Pvalb placement at 603 cells, it does not.
There is no 1206-cell uniform or Pvalb control, so how much of the 0.05 shift is the denser geometry (density hump at
0.55) and how much is the steeper rate tilt (dorsal/ventral 1.26 vs 1.21) is not separated.

### Geometry caveat: the cell-density peak is not well defined (603 vs 1206)

Both sizes use the same bin profile: `generate_locs` gives 0.3/0.7/1/.../1/0.7/0.3 x num/10 cells per bin, all integers
at 600 and 1200. Cells are drawn around (i + 0.5)/12 with sd 0.05 in x and y, so sd 0.035 in the axis. The profile is a
plateau over bins 3-10 that tapers only at the two ends. The expected density (infinite N; checked by placing 120609
cells), smoothed with the same kernel (sigma 0.12), peaks at **0.50**. It is symmetric and stays within 1% of that peak from 0.40 to
0.60, within 2.5% from 0.35 to 0.65, and drops to 0.945 at 0.30 and 0.70. Every run uses the same placement seed (NetPyNE `seeds['loc'] = 1`), so
each size is one fixed realisation of this plateau. The sampled peak then lands wherever the noise puts it: 0.40 at
603 cells and 0.55 at 1206 cells. Over five placement seeds it lands at 0.40-0.60 at 603 cells and 0.45-0.55 at 1206.
**So the 0.40 vs 0.55 difference is finite-sample placement noise on a flat plateau, not discretisation of the bin
profile.** Caveats for comparing the two sizes:
- A "density peak" is not a meaningful location here: density varies by < 2.5% over 0.35-0.65.
- Shifts of up to about +-0.1 in a geometry-driven maximum between 603 and 1206 cells, or between placement seeds,
  are within this noise. The 0.65 -> 0.70 shift of S1 is one such case.
- What (a) relies on is robust: the density falls toward both ends (bins weighted 0.3 and 0.7), and that taper puts
  the geometric hump in the middle (S3: 0.45-0.50, matching the expected 0.50).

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

## S2 / S3 and S1 / S3 - composition effect with the geometry divided out (reanalysis, no new runs)

`ratio_analysis.py`: R_s(x) = (PD - healthy raw beta of S2 or S1, seed s) / (same for S3, seed s). Seeds are matched
(same cortical and GPe input seeds; the networks differ only in which cells are PV+). The ratio removes the geometric
hump and leaves the PV+ composition effect. Shown with the PD firing-rate ratio (`fig_ratio.png`, `ratios.md`).

| ratio | max (model x) | rel. PV+ density peak | seed maxima | ratio range | dorsal/ventral | rate ratio dorsal/ventral | corr(beta ratio, rate ratio) |
|---|---|---|---|---|---|---|---|
| S2 / S3 (measured Pvalb) | 0.90 | +0.20 | 0.75, 0.85, 0.95 | 0.93-1.06 | 1.14 | 1.14 | 0.97 |
| S1 / S3 (skew-normal) | 0.95 (edge) | +0.25 | 0.95, 0.90, 0.95 | 0.88-1.10 | 1.25 | 1.24 | 1.00 |

**Reading, plainly:**

- **The composition effect has no interior peak of its own.** It is a sigmoid rise from ventral to dorsal that
  flattens from about 0.80 onward. Its "maximum" sits on that plateau (0.90-0.95), beyond the PV+ density peak (0.70).
  It lines up with the PV+ *fraction* peak (0.80 Pvalb, 0.90 skew-normal), because the local firing rate depends on
  the local share of PV+ cells, not on how many cells sit there.
- **It is the rate gradient.** The beta ratio and the rate ratio coincide (correlation 0.97-1.00, equal end ratios),
  which is the nu-weighting the hypothesis predicts, with per-spike modulation contributing nothing extra.
- **Absolute beta = geometric hump x composition tilt.** The measured Pvalb tilt (+-6%) leaves the hump's maximum at
  0.50. The skew-normal tilt (+-10%, steeper) moves it to 0.65.

## S4 - T3 hyperdirect topography: stopped, not interpreted

T3 scaled each cell's total cortical arrival rate by the motor-territory weight (0.55-1.82). That mixed up where motor
cortex projects with how much total cortical excitation a cell gets: associative and limbic cortex also project to the
ventromedial STN, so total cortical drive should stay roughly uniform. T3 also silenced ventral cells (healthy seed 2:
11 silent, 60 below 1 Hz, all at axis < 0.5; mean rate 12.5 -> 21.1 Hz). The T3 runs were stopped, moved to
`sweeps/out/sweetspot_T3_stopped/` and are excluded from every table and figure.

## T3b - motor-cortical beta topography (replaces S4)

`cfg.ctx_motor_beta = {'depth_mean': 0.2}` (PD only; `stn_inputs.motor_beta_setup`). The total cortical arrival rate
stays uniform (T1, as F3b), so no cell loses drive. In PD, the motor-territory component carries beta: cell i's
cortical rate is multiplied by 1 + d_i cos(2 pi 20.5 Hz t + phi_ep(t)), with d_i = D T_motor(x_i) (Plantinga 2018
intervals, as T3). D = 0.44 makes the population-mean depth 0.20, the earlier PD cortical value
(`cortical_arrivals_v2` 'parkinsonian'). The depth runs from 0.00 at the ventral end to 0.44 at the dorsal end. f and
phi_ep(t) are the open-loop GPe's beta frequency and common phase: the same draws, reproduced before the run by
`gpe_openloop.common_phase_schedule` and checked against the live generator after it ("T3b phase check: OK").
The modulation is applied by exact Poisson thinning, so the mean rate per cell is unchanged (1602 vs 1600 arrivals/s
per cell). The healthy cortex is unchanged, so healthy T3b is the same configuration as healthy S2, and T3b's
PD - healthy difference uses the healthy runs of the S2 LFP rerun (same seeds).

**Result** (603 cells, measured Pvalb, 3 seeds; no silent cells or cells below 1 Hz in any run; phase check OK in all
three). PD - healthy uses the healthy S2-LFP runs of the same seed.

| measure (PD - healthy unless stated) | S2-LFP (T1) | T3b |
|---|---|---|
| spike raw beta: maximum (seeds) | 0.50 interior (0.50, 0.55, 0.50) | 0.95 edge (0.95, 0.95, 0.05): U-shaped |
| spike raw beta: interior minimum | - | 0.55 in every seed, 10-12% of the maximum |
| population raw beta, PD (Hz^2) | 96-104 | 9.0-10.5 |
| PD mean rate (Hz) | 24.5-24.8 | 23.2-23.4 |
| PPC to the GPe phase, PD | 0.16-0.18 | 0.10-0.11 |
| spike locking angle to the GPe phase, PD, seed 1 | -115 deg at every position | -118 deg ventral (0-0.4), +100 deg dorsal (0.6-1); \|R\| 0.39 -> 0.13 at 0.5-0.6 |
| T3b / S2 raw-beta ratio (seed-matched) | - | 0.08 (at 0.55) to 0.90 (at the ends); below 1 everywhere |
| monopolar LFP beta maximum, row above slab | 0.70 | 0.80 |

Reading. The mean cortical depth (0.2) is the earlier PD value, but it is concentrated dorsally (up to 0.44). There it
is strong enough to take over the cells' beta phase from the GPe. Because the cortical excitation peaks at the GPe
inhibition peak (0 deg), the cortical and GPe drives oppose each other. They cancel where their effective depths
match, at 0.55, and the dorsal and ventral halves end up near antiphase. So the population output loses about 90% of
its beta while each end stays as locked as before. ν·m is not meaningful here (dorsal cells correlate negatively with
the population mean, so m < 0). The T3b / S2 ratio has no interior maximum: it has an interior *minimum*. T3b
therefore does not move the spike-beta maximum into 0.55-0.85. Whether a 180 deg cortical phase (cortex in phase with
STN, i.e. at the GPe trough) would add to the GPe beta dorsally instead of cancelling it is the open question. That
needs one more run set; the switch is in place and has not been run.

## LFP proxy - where the bipolar beta sits (`lfp_analysis.py`, `lfp.md`, `fig_lfp.png`)

**LFP PROXY.** NetPyNE `recordLFP` (line-source approximation; `src/lfp_compat.py` makes NetPyNE 1.1.1 run under
NEURON 9, with the same formula). recordLFP was fast enough (about 7% slower), so the cruder summed-current fallback
was not needed. Positions are a 2-D abstraction (axis = (x + y)/2) and dendritic orientation is not anatomical. Two
rows of 11 contacts each lie along the diagonal at axis 0, 0.1, ..., 1. The 'mid' row is in the slab (z = 50 um) and
is noisy where a single cell sits close to a contact. The 'above' row is 200 um above the slab's base, smoother, and
closer to a macroelectrode. Beta = 15-30 Hz Welch power from 500 ms. Bipolar = adjacent difference, assigned to the
midpoint (Horn et al. 2017). The end contacts (0 and 1) lie at the corners, just outside the cell population.

| condition | signal (PD - healthy) | row | maximum (seeds) | max excluding the end pairs (its height / max) |
|---|---|---|---|---|
| S2 | spike raw beta | - | 0.50 (0.50, 0.55, 0.50) | - |
| S2 | monopolar | above | 0.70 (0.70, 0.70, 0.70) | - |
| S2 | bipolar | above | **0.95 edge** (0.15, 0.95, 0.95) | 0.15 (0.92); interior pairs 0.35-0.75 at 3-9% of max |
| T3b | spike raw beta | - | 0.95 edge; interior minimum 0.55 | - |
| T3b | monopolar | above | 0.80 (0.80, 0.80, 0.80) | - |
| T3b | bipolar | above | **0.95 edge** (0.95, 0.95, 0.95) | 0.55 (0.62); zero at 0.75 |
| T3b | bipolar | mid | 0.95 edge | 0.65 (0.46) |

| condition | row | bipolar/monopolar beta (PD) | cancellation 1 - P_bip/(P_k + P_k+1), mean over pairs | interior pairs |
|---|---|---|---|---|
| S2 | mid / above | 0.22 / 0.09 | 0.81 / 0.88 | 0.91-0.96 / 0.95-0.99 |
| T3b | mid / above | 0.24 / 0.16 | 0.80 / 0.87 | 0.82-0.99 / 0.83-1.00 |

Plainly:
- **Where the bipolar maximum sits.** It sits at the dorsal boundary pair (0.9-1.0, plotted at 0.95) in both conditions,
  with the ventral boundary pair (0.15) close behind in S2 (0.92 of the maximum). Inside the nucleus, bipolar beta is
  small in S2 and peaks at 0.55-0.65 in T3b.
- **Does it differ from the spike-beta maximum?** Yes, in both conditions. In S2 the spike maximum is at 0.50 and the
  monopolar at 0.70, but bipolar beta there is near its minimum (3-9% of its maximum). In T3b the spike profile is
  U-shaped with a minimum at 0.55. The monopolar maximum is at 0.80, and bipolar beta is zero at 0.75.
- **How much bipolar referencing cancels.** 80-88% of the monopolar beta on average over pairs, and 95-99% between
  interior pairs in S2, where the beta field has the same phase and almost the same amplitude at neighbouring contacts.
  The boundary pairs keep the most (cancellation 0.3-0.5 mid row, 0.35-0.8 above).
- **Why.** A bipolar pair measures the *difference* between neighbouring contacts. It is largest where the beta field's
  amplitude falls off steeply (the edge of the cell population) or where its phase reverses (T3b, 0.55-0.65). It is
  smallest where the field is strongest and flat (the monopolar peak). In this proxy, the bipolar "sweet spot" marks
  the gradient of the beta field, not its source. With measured Pvalb, the dorsal boundary wins only because the PV+
  tilt makes the field there slightly stronger. The match criterion (an interior maximum at 0.55-0.85) is met by
  neither bipolar profile. A boundary maximum is what the proxy predicts. That it resembles the clinical dorsolateral
  border sweet spot is suggestive at most, given the 2-D geometry.

## S5 - cell-density gradient: skipped

S3 already shows that the interior hump follows cell density. A ventromedial-high density gradient would only move the
hump further ventral, away from the 0.55-0.85 window. It would not create a dorsal maximum, so S5 was not run. The
switch (`cfg.cell_density`, 12 bin weights, same N; default None = unchanged) stays in the code.

## Files

- Specs: `sweeps/sweetspot_common.py`, `sweeps/sweetspot.py` (S1-S3), `sweeps/sweetspot_lfp.py` (T3b, S2 LFP rerun),
  `sweeps/sweetspot_s1206.py` (S1 at 1206), chained by `sweeps/sweetspot_chain.sh` (LFP runs at 2 jobs: about 4.8 GB each;
  three at once stalled into NEURON's nrn_timeout, and a same-seed rerun was clean). Switches: `cfg.ctx_motor_beta` (T3b), `cfg.recordLFP` with `src/lfp_compat.py` (NetPyNE 1.1.1 LFP under
  NEURON 9), `cfg.cell_density` (unused). Config `F3b_T3` kept for the record (stopped runs).
- Analysis: `analyze_sweetspot.py` (table writer fixed: the interior/edge column previously printed a pandas method
  instead of the value; earlier committed `table_sweetspot.md` versions were affected in that one column only). Outputs: `per_run.csv`, `peaks.csv`, `table_sweetspot.md` (measure x condition x
  maximum), `profiles_mean.json`, `fig_sweetspot.png`, `fig_decomposition.png`, `decomposition.json`.
- `ratio_analysis.py` -> `ratios.md`, `ratios.json`, `fig_ratio.png`; `lfp_analysis.py` -> `lfp.md`, `lfp.json`,
  `fig_lfp.png`.
