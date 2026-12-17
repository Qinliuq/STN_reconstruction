# Sweet spot, reopened: does absolute beta peak where PV+ density is highest?

**Status: complete. S1 (603 and 1206 cells, exact), S2, S3, the S2/S3 ratio, T3b (replaces S4) at 180 deg (main,
physiological phase) and 0 deg (control), the composition x input-topography 2x2 with LFP, and the S2 LFP rerun.
S4 (T3) stopped and not interpreted; S5 skipped (see below). Measured Pvalb at 1206 cells (S2 1206) and its uniform-PV+ control done; placement seeds (3 placements) and the
soft-boundary shell done.** 3 seeds, 3 s, single wiring.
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
- **(d) Motor-territory cortical beta at the physiological phase (T3b, 180 deg) tilts beta output steeply dorsal, but
  puts the maximum at the dorsal boundary, not inside the nucleus.** With cortex in phase with STN firing (GPe
  trough; Mallet 2008/2012), cortical and GPe beta add. Spike raw beta (PD - healthy) then rises monotonically from
  ventral to dorsal (dorsal/ventral 5.8) and peaks at 0.95 in every seed. Population raw beta triples (286-301 vs
  96-104 Hz^2), PPC doubles (0.32-0.34 vs 0.16-0.18), and the PD rate rises by 5 Hz (29.3-29.6 vs 24.5-24.8 Hz;
  reported, not retuned). The profile follows the cortical depth gradient T_motor(x), so it fails the match criterion
  (an interior maximum at 0.55-0.85) by having no interior maximum at all. The anti-physiological 0 deg control
  cancels instead (interior minimum at 0.55, population beta down tenfold); it is kept only as a control.
- **(f) Composition x input topography (2x2 at 180 deg): the input topography decides the shape; composition adds only
  a small dorsal tilt.** Pvalb and uniform PV+ give the same profile shapes under T1 (maximum 0.50 vs 0.45-0.50) and
  under T3b-180 (0.95 vs 0.95). Pvalb / uniform is 0.92-1.06 under T1 and 0.95-1.05 under T3b-180, both tracking the
  rate ratio (correlation 0.97 and 0.99). T3b-180 / T1 is 1.1 ventrally and 5.9 dorsally for either composition.
- **(e) Bipolar LFP (proxy): beta is largest where the field changes, not where it is largest.** Bipolar referencing
  cancels 79-89% of the monopolar beta power on average over pairs (88-96% between interior pairs). In every condition the
  bipolar maximum is at a boundary pair. At 180 deg it is the dorsal end in every seed, for both compositions; with
  T1 it is the dorsal end (Pvalb, 2 of 3 seeds) or both ends (uniform). Over interior pairs only (0.15-0.85), the bipolar
  maximum under T3b is at 0.65 on the mid row and 0.55-0.85 on the row above, at either phase and either composition
  (with T1 it is at 0.15-0.25, on the ventral taper), with a deep dip at 0.75 (3-18% of the interior
  maximum). The monopolar maximum sits at 0.70-0.80 in every condition. So the monopolar and interior bipolar
  positions look set mostly by the field geometry, not by where the spikes carry most beta. Details in the LFP
  section below.
- **(c') Measured Pvalb at 1206 cells: the maximum moves from 0.50 to 0.60 (0.60, 0.55, 0.60), still a flat interior
  hump.** The uniform-PV+ control at 1206 cells peaks at 0.50 (0.50, 0.50, 0.55); Pvalb / uniform rises monotonically
  0.94 -> 1.07 ventral to dorsal, tracking the rate ratio (correlation 1.00). So the 0.60 is the geometric hump pushed
  one bin dorsal by the same +-6% rate tilt as at 603 cells, not a PV+-density maximum. See S2 at 1206 cells.
- **(g) Geometry caveat.** The total cell-density peak (0.40 at 603 cells, 0.55 at 1206) is sampling noise on a flat
  plateau (within 1% from 0.40 to 0.60), not discretisation. Maximum shifts of about +-0.1 between sizes are within
  that noise. See the caveat under S1.
- **(h) Placement seeds (3 placements, LFP).** Spike beta maxima do not move with placement (S2 0.50-0.55, T3b-180
  0.90-0.95). The T3b monopolar maximum stays at 0.70-0.80 in every seed; under S2 the above row always peaks at 0.70
  and the mid row is a plateau. The monopolar position is geometric: uniform PV+ and Pvalb T1 also peak at 0.70. Which
  bipolar end wins: dorsal under T3b in all 18 seed x row cases; under S2 it changes with placement (dorsal, both,
  ventral). See "Placement seeds and soft boundary".
- **(i) Soft boundary.** Extending the contact row 0.2 past both ends (no cells there) and adding a low-beta shell of
  cells (a passive conductive region is not representable in the homogeneous line-source model), the dorsal-end
  bipolar peak survives and does not move: it stays at the 0.9-1.0 pair, the last pair inside the beta-carrying cells.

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

### S2 at 1206 cells - does the 0.50 maximum hold? (`sweeps/sweetspot_pvalb1206.py`, no LFP)

Measured Pvalb placement, 1206 cells, PD + healthy, 3 seeds. No silent cells or cells below 1 Hz in any run; no
crashes. No bin has n_eff < 8.

| measure (PD - healthy unless stated) | 603 cells | 1206 cells |
|---|---|---|
| spike raw beta: maximum (seeds) | 0.50 (0.50, 0.55, 0.50) | **0.60 (0.60, 0.55, 0.60)** |
| relative to the PV+ density peak (603: 0.70; 1206: 0.65) | -0.20 | -0.05 |
| relative to the sampled total-density peak (603: 0.40; 1206: 0.45) | +0.10 | +0.15 |
| max/mean; dorsal end/max | 1.091; 0.865 | 1.089; 0.905 |
| match 0.55-0.85 (interior, every seed) | no | yes (just) |
| nu*m maximum (seeds) | 0.55 (0.50, 0.60, 0.50) | 0.55 (0.50, 0.50, 0.60) |
| LFP-like (population-weighted) maximum | 0.45 | 0.55 |
| PD rate maximum | 0.65 | 0.65 |
| rate healthy / PD (Hz) | 12.5-12.6 / 24.5-24.8 | 12.5-12.6 / 24.5-24.8 |
| population raw beta, PD (Hz^2) | 96-104 | 100-102 |
| PPC, PD | 0.16-0.18 | 0.17 |

Plainly: **the maximum stays interior and stays flat, but moves from 0.50 to 0.60**, which just enters the match
window. The hump is as flat as before (max/mean 1.09), and the dorsal end is slightly higher relative to the maximum
(0.905 vs 0.865). Two caveats keep this from being a size effect:
- All runs share one placement (`seeds['loc']` = 1). The three seeds vary cortical and GPe inputs only, so their
  agreement does not test placement noise. The geometry caveat (above) puts the sampled density peak anywhere in
  0.40-0.60 over placement seeds, so a 0.10 shift is within that noise.
- (Originally there was no uniform-PV+ control at 1206 cells; it has now been run - see the next subsection.)

So 0.50 vs 0.60 should be read as "an interior maximum near the middle, 0.5-0.6", not as a shift caused by size.

### Uniform-PV+ control at 1206 cells: dividing the geometry out of the 0.5-0.6 hump (`sweeps/sweetspot_uniform1206.py`, no LFP)

`N1200_{healthy,PD}_uniform_T1_s{1,2,3}`: same 1206 cells, same placement and connectivity seeds as S2 1206, PV+
assigned uniformly. No silent cells, none < 1 Hz; healthy 12.5-12.6 Hz, PD 24.4-24.7 Hz (Pvalb 1206: 12.5-12.6 and
24.5-24.8); PPC 0.17-0.18 in both; no bin with n_eff < 8.

| measure (PD - healthy) | uniform PV+ 1206 | measured Pvalb 1206 |
|---|---|---|
| raw beta max (seeds) | **0.50** (0.50, 0.50, 0.55), interior, max/mean 1.064 | **0.60** (0.60, 0.55, 0.60), interior, max/mean 1.089 |
| nu*m max (seeds) | 0.50 (0.45, 0.45, 0.55) | 0.55 (0.50, 0.50, 0.60) |
| PD rate max | 0.45 | 0.65 |
| total density / PV+ density peak | 0.50 / 0.40 | 0.45 / 0.65 |

Ratio Pvalb / uniform, seed by seed (`ratios.md`, `fig_ratios.png`):

| x | 0.05 | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 | 0.75 | 0.85 | 0.95 |
|---|---|---|---|---|---|---|---|---|---|---|
| raw beta ratio | 0.94 | 0.94 | 0.95 | 0.98 | 1.01 | 1.03 | 1.05 | 1.06 | 1.06 | 1.07 |
| PD rate ratio | 0.94 | 0.94 | 0.95 | 0.97 | 1.00 | 1.02 | 1.04 | 1.05 | 1.05 | 1.05 |
| raw beta ratio, 603 cells (S2/S3) | 0.93 | 0.95 | 0.97 | 1.00 | 1.02 | 1.03 | 1.04 | 1.05 | 1.06 | 1.05 |

Plainly: **with the 1206 geometry divided out, the 0.5-0.6 hump leaves no interior maximum - only the same dorsal
tilt as at 603 cells.** The ratio rises monotonically from 0.94 ventrally to 1.07 at the dorsal end (seed maxima
0.70, 0.95, 0.95; dorsal/ventral 1.14; seed sd <= 0.014), levelling off from 0.70 onwards. It tracks the PD
rate ratio exactly (correlation 1.00; rate dorsal/ventral 1.13), and peaks where PV+ *fraction* is highest (0.95), not
at the PV+ density peak (0.65). The uniform hump itself sits at 0.50, so the measured-Pvalb maximum at 0.60 is the
geometric hump (0.50) pushed one bin dorsal by a +-6% rate tilt - the same mechanism, and nearly the same numbers,
as at 603 cells (0.93-1.06, dorsal/ventral 1.14). So the 1206-cell 0.60 maximum is not a size effect and not a
PV+-density peak; composition alone still does not produce an interior maximum in 0.55-0.85 that is its own.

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

## T3b - motor-cortical beta topography (replaces S4); 180 deg main, 0 deg control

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

**Phase.** `ctx_motor_beta['phase_deg']` shifts the cortical modulation relative to the GPe common phase.
**180 deg is the main condition**: GP-TI neurons fire antiphase to STN, and STN fires near the cortical beta peak
(Mallet et al. 2008, 2012), so cortical excitation should peak at the GPe trough. **0 deg** (cortical excitation at
the GPe inhibition peak) is anti-physiological and kept as a control. The healthy cortex has no beta at either phase,
so all T3b PD - healthy differences reuse the healthy T1 runs of the same placement and seed (Pvalb: the S2-LFP
healthy runs; uniform: the new S3-LFP healthy runs).

### 180 deg (main) - 603 cells, 3 seeds, LFP recorded

No silent cells or cells below 1 Hz in any run; "T3b phase check: OK (+ 180 deg)" in all six T3b-180 runs.

| measure (PD - healthy unless stated) | S2-LFP (Pvalb, T1) | **T3b 180, Pvalb** | S3-LFP (uniform, T1) | **T3b 180, uniform** |
|---|---|---|---|---|
| spike raw beta: maximum (seeds) | 0.50 interior (0.50, 0.55, 0.50) | **0.95 edge (0.95, 0.95, 0.95)** | 0.50 interior (0.45, 0.50, 0.45) | **0.95 edge (0.95, 0.95, 0.95)** |
| maximum relative to the PV+ density peak | -0.20 | +0.25 | +0.05 | +0.50 |
| maximum excluding the end positions (height / max) | 0.50 (1.00) | 0.90 (0.99): monotone, no interior peak | 0.50 (1.00) | 0.90 (0.99) |
| dorsal / ventral; minimum | 1.11; 0.05 at 0.78 of max | 5.84; 0.05 at 0.17 of max | 0.97; 0.95 at 0.83 | 5.25; 0.05 at 0.19 |
| population raw beta, PD (Hz^2) | 96-104 | 286-301 | 96-103 | 280-297 |
| PD mean rate (Hz) | 24.5-24.8 | 29.3-29.6 | 24.3-24.7 | 29.2-29.6 |
| PPC to the GPe phase, PD | 0.16-0.18 | 0.32-0.34 | 0.16-0.18 | 0.32-0.34 |
| LFP-like (population-weighted) maximum | 0.45 | 0.70 | 0.45 | 0.70 |
| match 0.55-0.85 (interior max, all seeds) | no | no | no | no |

Seed-matched ratios (`ratios.md`):

| ratio | maximum (seeds) | range | dorsal/ventral | rate-ratio dorsal/ventral | corr(beta ratio, rate ratio) |
|---|---|---|---|---|---|
| T3b 180 / S2-LFP (Pvalb) | 0.95 (0.95, 0.95, 0.95) | 1.12-5.87 | 5.26 | 1.35 | 1.00 |
| T3b 180 / S3-LFP (uniform) | 0.95 (0.95, 0.95, 0.95) | 1.09-5.90 | 5.43 | 1.39 | 1.00 |
| Pvalb / uniform at T3b 180 | 0.90 (0.85, 0.80, 0.95) | 0.95-1.05 | 1.11 | 1.11 | 0.99 |
| Pvalb / uniform at T1 (LFP reruns) | 0.90 (0.95, 0.85, 0.95) | 0.92-1.06 | 1.15 | 1.14 | 0.97 |
| T3b 0 control / S2-LFP (Pvalb) | 0.05 (0.95, 0.05, 0.05) | 0.08-0.90 | 0.94 | 0.96 | 0.84 |

Reading. At 180 deg, the dorsal cells get cortical and GPe beta in phase, so their beta grows with T_motor(x). Beta
output then rises over the whole axis and peaks at the dorsal end. It is a gradient, not a hump. The T3b/T1 ratio
(1.1 ventral to 5.9 dorsal) is far larger than the composition ratio (+-5%), so the input topography sets the
shape. PV+ composition adds the same small dorsal tilt under both inputs (dorsal/ventral 1.11-1.15), in step with
the rate ratio. With this input, no interior maximum appears in 0.55-0.85 for either composition. The 2x2 is
complete at the physiological phase.

### 0 deg vs 180 deg (measured Pvalb, PD - healthy)

| signal | 0 deg control | 180 deg main |
|---|---|---|
| spike raw beta: maximum (seeds) | 0.95 edge (0.95, 0.95, 0.05): U-shaped, interior minimum 0.55 at 0.11 of max | 0.95 edge (0.95, 0.95, 0.95): monotone, minimum 0.05 at 0.17 of max |
| population raw beta, PD (Hz^2) | 9.0-10.5 | 286-301 |
| PD rate (Hz); PPC | 23.2-23.4; 0.10-0.11 | 29.3-29.6; 0.32-0.34 |
| monopolar LFP maximum, mid / above row | 0.70 / 0.80 | 0.70 / 0.80 (every seed) |
| monopolar LFP beta power at its peak, above row (x S2-LFP) | 5.4x | 9.6x |
| bipolar LFP maximum | dorsal end pair, every seed (mid and above) | dorsal end pair, every seed (mid and above) |
| bipolar maximum over interior pairs, mid / above | 0.65 / 0.55 | 0.65 / 0.85 (seeds above: 0.85, 0.55, 0.85; 0.55 at 0.98 of max) |
| bipolar dip | 0.75 (0.05-0.06 of the interior max) | 0.75 (0.03-0.07) |
| cancellation, interior mean mid / above | 0.88 / 0.91 | 0.89 / 0.90 |

The two phases differ completely at the spike level (cancel vs add) but hardly at all in the LFP *positions*. The
monopolar and bipolar maxima, and the 0.75 dip, are the same at both phases; only the amplitude changes (9.6x vs
5.4x S2). That is the strongest sign so far that, in this proxy, the LFP positions are set by geometry and summation.

### 0 deg control - the earlier result

| measure (PD - healthy unless stated) | S2-LFP (T1) | T3b 0 deg (control) |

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

Reading (0 deg control). The mean cortical depth (0.2) is the earlier PD value, but it is concentrated dorsally (up to 0.44). There it
is strong enough to take over the cells' beta phase from the GPe. Because the cortical excitation peaks at the GPe
inhibition peak (0 deg), the cortical and GPe drives oppose each other. They cancel where their effective depths
match, at 0.55, and the dorsal and ventral halves end up near antiphase. So the population output loses about 90% of
its beta while each end stays as locked as before. ν·m is not meaningful here (dorsal cells correlate negatively with
the population mean, so m < 0). The T3b / S2 ratio has no interior maximum: it has an interior *minimum*. The 0 deg
control therefore does not move the spike-beta maximum into 0.55-0.85 either. At 180 deg (above) the drives add
instead, as expected.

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

The table above is the 0 deg control ("T3b"). All five LFP conditions, PD - healthy (`lfp.md`):

| condition | spike raw beta max | monopolar max mid / above | bipolar max: where (per seed), mid / above | interior-only bipolar max mid / above (seeds) | end pair / interior max (ventral, dorsal), above |
|---|---|---|---|---|---|
| S2-LFP (Pvalb, T1) | 0.50 | 0.70 / 0.70 | dorsal end (interior, dorsal, dorsal) / same | 0.15 (0.15 x3) / 0.15 (0.15 x3) | 0.85, 1.09 |
| S3-LFP (uniform, T1) | 0.50 | 0.70 / 0.70 | both ends (both x3) / both ends (both x3) | 0.25 (0.25, 0.85, 0.25) / 0.15 (0.15 x3) | 1.12, 1.25 |
| **T3b 180, Pvalb (main)** | 0.95 edge | 0.70 / 0.80 | dorsal end (dorsal x3) / dorsal end (dorsal x3) | 0.65 (0.65, 0.65, 0.55) / 0.85 (0.85, 0.55, 0.85) | 0.11, 2.02 |
| **T3b 180, uniform** | 0.95 edge | 0.70 / 0.80 | dorsal end (dorsal x3) / dorsal end (dorsal x3) | 0.65 (0.65 x3) / 0.55 (0.55 x3) | 0.14, 2.10 |
| T3b 0, Pvalb (control) | 0.95 edge (U) | 0.70 / 0.80 | dorsal end (dorsal x3) / dorsal end (dorsal x3) | 0.65 (0.85, 0.65, 0.65) / 0.55 (0.55 x3) | 0.20, 1.62 |

Boundary maxima: **one end (dorsal)** in every T3b run at both phases and in 2 of 3 S2 seeds (the third S2 seed's
maximum is the interior pair at 0.15); **both ends** in every uniform-T1 run. No run has its bipolar maximum on the
ventral end alone.

Interior-only bipolar profile (pairs 0.15-0.85, each row normalised to its own interior maximum, mean over seeds):

| condition | row | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 | 0.75 | 0.85 |
|---|---|---|---|---|---|---|---|---|---|
| T3b 180, Pvalb | mid | 0.29 | 0.12 | 0.29 | 0.61 | 0.95 | **1.00** | 0.07 | **1.00** |
| T3b 180, Pvalb | above | 0.17 | 0.17 | 0.39 | 0.71 | 0.98 | 0.79 | 0.03 | **1.00** |
| T3b 180, uniform | mid | 0.06 | 0.16 | 0.21 | 0.37 | 0.60 | **1.00** | 0.18 | 0.60 |
| T3b 180, uniform | above | 0.16 | 0.17 | 0.39 | 0.73 | **1.00** | 0.68 | 0.03 | 0.89 |
| T3b 0, Pvalb (control) | above | 0.20 | 0.14 | 0.39 | 0.74 | **1.00** | 0.83 | 0.05 | 0.83 |
| S2-LFP (Pvalb, T1) | above | **1.00** | 0.46 | 0.07 | 0.03 | 0.05 | 0.05 | 0.10 | 0.68 |

(All rows, both contact rows: `lfp.md`.) The T3b-180 Pvalb mid row has a near-tie between 0.65 and 0.85.

Cancelled fraction per contact pair, 1 - P_bip / (P_k + P_k+1), PD, mean over seeds (edge pairs in italics; every
run separately in `lfp.md`, "Every run"):

| condition | row | 0.05 | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 | 0.75 | 0.85 | 0.95 | interior mean |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S2-LFP (Pvalb, T1) | mid | *0.28* | 0.75 | 0.92 | 0.94 | 0.95 | 0.94 | 0.96 | 0.95 | 0.91 | *0.49* | 0.92 |
| S2-LFP (Pvalb, T1) | above | *0.35* | 0.81 | 0.95 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.95 | *0.82* | 0.96 |
| S3-LFP (uniform, T1) | mid | *0.31* | 0.90 | 0.90 | 0.96 | 0.95 | 0.95 | 0.94 | 0.94 | 0.90 | *0.52* | 0.93 |
| S3-LFP (uniform, T1) | above | *0.41* | 0.85 | 0.96 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.95 | *0.82* | 0.96 |
| T3b 180, Pvalb | mid | *0.21* | 0.71 | 0.91 | 0.88 | 0.86 | 0.90 | 0.94 | 0.99 | 0.94 | *0.53* | 0.89 |
| T3b 180, Pvalb | above | *0.40* | 0.75 | 0.89 | 0.87 | 0.88 | 0.92 | 0.96 | 1.00 | 0.96 | *0.80* | 0.90 |
| T3b 180, uniform | mid | *0.28* | 0.88 | 0.86 | 0.88 | 0.89 | 0.91 | 0.93 | 0.99 | 0.95 | *0.51* | 0.91 |
| T3b 180, uniform | above | *0.37* | 0.80 | 0.90 | 0.88 | 0.89 | 0.93 | 0.97 | 1.00 | 0.96 | *0.80* | 0.92 |
| T3b 0, Pvalb (control) | mid | *0.37* | 0.79 | 0.92 | 0.82 | 0.83 | 0.86 | 0.92 | 0.99 | 0.93 | *0.53* | 0.88 |
| T3b 0, Pvalb (control) | above | *0.66* | 0.88 | 0.94 | 0.87 | 0.83 | 0.88 | 0.95 | 1.00 | 0.95 | *0.78* | 0.91 |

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

### Monopolar interior peak: geometric? (reanalysis, no new runs)

Monopolar LFP beta, PD - healthy, mean over 3 seeds, each profile divided by its own maximum (contacts 0, 0.1, ..., 1):

| condition | row | maximum (seeds) | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 | 1.0 |
|---|---|---|---|---|---|---|---|---|---|
| S2-LFP (Pvalb, T1) | mid | 0.70 (0.60, 0.30, 0.70) | 0.89 | 0.81 | 0.97 | **1.00** | 0.81 | 0.43 | 0.04 |
| S2-LFP (Pvalb, T1) | above | 0.70 (0.70, 0.70, 0.70) | 0.81 | 0.87 | 0.94 | **1.00** | 0.86 | 0.46 | 0.12 |
| S3-LFP (uniform, T1) | mid | 0.70 (0.70, 0.70, 0.70) | 0.77 | 0.77 | 0.72 | **1.00** | 0.64 | 0.32 | 0.03 |
| S3-LFP (uniform, T1) | above | 0.70 (0.60, 0.70, 0.70) | 0.85 | 0.89 | 0.96 | **1.00** | 0.84 | 0.46 | 0.13 |
| T3b 180, Pvalb | mid | 0.70 (0.70, 0.70, 0.70) | 0.13 | 0.25 | 0.56 | **1.00** | 0.91 | 0.46 | 0.04 |
| T3b 180, Pvalb | above | 0.80 (0.80, 0.80, 0.80) | 0.13 | 0.28 | 0.58 | 0.96 | **1.00** | 0.55 | 0.14 |
| T3b 180, uniform | mid | 0.70 (0.70, 0.70, 0.70) | 0.13 | 0.27 | 0.48 | **1.00** | 0.79 | 0.42 | 0.03 |
| T3b 180, uniform | above | 0.80 (0.80, 0.80, 0.70) | 0.15 | 0.32 | 0.63 | 0.97 | **1.00** | 0.57 | 0.15 |
| T3b 0, Pvalb (control) | above | 0.80 (0.80, 0.80, 0.80) | 0.15 | 0.24 | 0.52 | 0.94 | **1.00** | 0.53 | 0.12 |

Plainly: **yes, the position of the T3b monopolar peak is geometric.** The uniform-PV+ T1 runs, whose spike beta is a
flat hump peaking at 0.45-0.50, also put the monopolar maximum at 0.70 on both rows. So do the Pvalb T1 runs. Under
T3b the mid-row peak is at the same 0.70, and the above-row peak is one contact further (0.80), with 0.70 at 0.94-0.97
of it. What T3b changes is the *shape*: the monopolar profile rises steeply from 0.4 (0.13 of the max) instead of
sitting on a broad plateau (0.77-0.89). The rise comes from the input; the turnover at 0.7-0.8 comes from the same
geometric fall-off (0.9: 0.32-0.57; 1.0: 0.03-0.15) seen in every condition. In T1, the monopolar maximum (0.70) also
lies 0.20 dorsal of the spike-beta maximum (0.50), so the monopolar position is not read off the spike profile in
either input. All these runs share one placement (`loc` = 1); the placement-seed runs test whether 0.70 belongs to
this placement.

### Placement seeds and soft boundary (`lfp_placement.py`, `placement.md`, `fig_placement.png`)

Measured Pvalb, 603 cells, PD + healthy, 3 input seeds, LFP on. Placement p: `seeds['loc']` = p, `seeds['conn']` =
3 + p (p = 1 is every earlier run). Contacts -0.2 ... 1.2 (no cells beyond 0 and 1); "core" = contacts 0 ... 1,
directly comparable with placement 1. Placements 2 and 3: 18 runs, no silent cells, none < 1 Hz, max 52 Hz, T3b
phase check OK in all 6 T3b runs. Rates match placement 1 (healthy median 10.4-10.8 Hz; PD T1 22.8-23.6; T3b 28.8-29.2).
The soft-boundary shell runs are reported below.

| condition | total / PV+ density peak | spike raw beta max (seeds) | monopolar max mid / above (seeds) | bipolar: which end wins, mid / above (per seed) | interior bipolar max mid / above |
|---|---|---|---|---|---|
| S2, placement 1 | 0.40 / 0.70 | 0.50 (0.50, 0.55, 0.50) | 0.70 (0.60, 0.30, 0.70) / 0.70 (x3) | dorsal (int., D, D) / dorsal (int., D, D) | 0.15 / 0.15 |
| S2, placement 2 | 0.55 / 0.70 | 0.50 (0.50, 0.55, 0.50) | 0.70 (x3) / 0.70 (x3) | dorsal (D, D, D) / both (D, both, both) | 0.85 / 0.15 |
| S2, placement 3 | 0.45 / 0.70 | 0.55 (0.50, 0.60, 0.50) | 0.40 (0.70, 0.40, 0.30) / 0.70 (x3) | both (both, V, V) / dorsal (D, both, D) | 0.85 / 0.15 |
| T3b-180, placement 1 | 0.40 / 0.70 | 0.95 (x3) | 0.70 (x3) / 0.80 (x3) | dorsal (D x3) / dorsal (D x3) | 0.65 / 0.85 |
| T3b-180, placement 2 | 0.55 / 0.70 | 0.95 (x3) | 0.80 (x3) / 0.80 (x3) | dorsal (D x3) / dorsal (D x3) | 0.85 / 0.85 |
| T3b-180, placement 3 | 0.45 / 0.70 | 0.90 (0.90, 0.90, 0.95) | 0.80 (x3) / 0.80 (x3) | dorsal (D x3) / dorsal (D x3) | 0.85 / 0.85 |

Bipolar end pair / interior max (ventral, dorsal): S2 mid 0.79/1.10, 0.70/1.45, **2.10**/1.13; S2 above 0.85/1.09,
1.04/1.21, 0.91/1.32; T3b mid 0.20/2.96, 0.06/1.48, 0.22/1.57; T3b above 0.11/2.02, 0.15/1.99, 0.13/2.16 (placements
1, 2, 3).

Normalised monopolar profile (PD - healthy, mean over seeds), contacts 0.0 ... 1.0:

| condition | row | 0.0 | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 | 1.0 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S2, p1 | mid | 0.01 | 0.22 | 0.76 | 0.98 | 0.89 | 0.81 | 0.97 | 1.00 | 0.81 | 0.43 | 0.04 |
| S2, p2 | mid | 0.01 | 0.15 | 0.46 | 0.53 | 0.61 | 0.73 | 0.78 | 1.00 | 0.87 | 0.36 | 0.03 |
| S2, p3 | mid | 0.01 | 0.34 | 0.66 | 0.98 | 1.00 | 0.87 | 0.79 | 0.99 | 0.92 | 0.37 | 0.05 |
| S2, p1 | above | 0.00 | 0.11 | 0.40 | 0.70 | 0.81 | 0.87 | 0.94 | 1.00 | 0.86 | 0.46 | 0.12 |
| S2, p2 | above | 0.00 | 0.12 | 0.42 | 0.58 | 0.66 | 0.78 | 0.90 | 1.00 | 0.84 | 0.44 | 0.12 |
| S2, p3 | above | 0.00 | 0.09 | 0.33 | 0.63 | 0.80 | 0.83 | 0.87 | 1.00 | 0.88 | 0.47 | 0.13 |
| T3b, p1 | mid | 0.00 | 0.02 | 0.07 | 0.11 | 0.13 | 0.25 | 0.56 | 1.00 | 0.91 | 0.46 | 0.04 |
| T3b, p2 | mid | 0.00 | 0.01 | 0.05 | 0.06 | 0.09 | 0.25 | 0.44 | 0.88 | 1.00 | 0.39 | 0.03 |
| T3b, p3 | mid | 0.00 | 0.03 | 0.06 | 0.10 | 0.15 | 0.26 | 0.42 | 0.91 | 1.00 | 0.43 | 0.05 |
| T3b, p1 | above | 0.00 | 0.01 | 0.04 | 0.07 | 0.13 | 0.28 | 0.58 | 0.96 | 1.00 | 0.55 | 0.14 |
| T3b, p2 | above | 0.00 | 0.01 | 0.04 | 0.07 | 0.12 | 0.27 | 0.58 | 0.97 | 1.00 | 0.54 | 0.13 |
| T3b, p3 | above | 0.00 | 0.01 | 0.03 | 0.07 | 0.13 | 0.26 | 0.53 | 0.93 | 1.00 | 0.56 | 0.14 |

Plainly, over three placements:
- **Spike beta does not move with placement.** S2 peaks at 0.50-0.55, T3b-180 at 0.90-0.95, though the total-density
  peak moves between 0.40, 0.45 and 0.55. (The PV+ density peak stays at 0.70: the measured-Pvalb map is fixed; only
  the cell positions within it change.)
- **The monopolar peak is robust under T3b: 0.70-0.80 on both rows, every placement and seed.** Placements 2 and 3 put
  it at 0.80 on the mid row too, with 0.70 at 0.88-0.91; so its exact contact (0.70 vs 0.80) is placement noise, its
  zone is not.
- **Under S2 the above row always peaks at 0.70; the mid row is a plateau.** At placement 3 the mid-row S2 profile is
  0.98-1.00 at 0.30, 0.40 and 0.70, so its 0.40 maximum is a 1 % call between two humps, not a moved peak. The mid row
  (z = 50 um) sees the nearest cells and inherits their placement; the above row (200 um) averages over them.
- **Which bipolar end wins: dorsal under T3b, every run (18/18 seed x row).** The dorsal pair is 1.5-3.0x the interior
  maximum, the ventral pair 0.06-0.22 of it. **Under S2 it depends on placement:** dorsal at placement 1, dorsal or
  both at 2, and at placement 3 the ventral end wins on the mid row (2.10 vs 1.13 x interior). So the S2 end peaks are
  edge effects of whichever end the nearby cells happen to sit at; the T3b dorsal-end peak is driven by the input.
- **The interior bipolar maximum is not a stable feature.** It jumps between 0.15, 0.65 and 0.85 across placements,
  always beside the dip at 0.75 under T3b.
- **Hard boundary, extended row: the end peak survives and does not move outward.** With contacts out to 1.2 and no
  cells beyond 1, the bipolar maximum stays at the last pair inside the cells (0.9-1.0) in 7 of 8 row x condition
  entries at placements 2-3 (the exception: S2 placement 3 mid row, ventral pair 0.0-0.1). The 1.0-1.1 pair is 0.08-0.40 of it, the
  1.1-1.2 pair <= 0.05; monopolar power beyond the ends is <= 0.02 of its maximum. So the end peak is the last contact
  pair inside the cells, where the monopolar field falls fastest.

#### Soft boundary: a low-beta shell (placement 2; `sweeps/sweetspot_shell.py`, `cfg.lfp_shell`)

**Why cells, not a passive conductive region.** The LFP proxy is NEURON/NetPyNE's line-source approximation, which
assumes one homogeneous, infinite medium (a single conductivity). A region of different conductivity beyond the
nucleus cannot be represented without a different forward model, so the shell is made of cells.

**The shell.** `cfg.lfp_shell = {'width': 0.2, 'stn_input': True}` adds 86 PV- cells (the same cell type), placed
like the nucleus's end bins (0.3 x density) over -0.2 ... 0 and 1 ... 1.2 (axis -0.26 ... 0.04 and 0.94 ... 1.24 after
the 0.05 jitter, with no reflection). Each gets its own F3b cortical input (healthy state, ~1600 arrivals/s, no motor
beta, separate seed) and tonic healthy GPe (95 trains at 33.7 Hz, same STD synapse and weight as the nucleus), so it
carries no beta drive of its own; it receives STN->STN-like input from nearby STN cells; it sends nothing back. Without
the tonic GPe the shell cells fired ~95 Hz, so GPe was added (taken as-is from the healthy model, not tuned). Checks:
STN spike trains are **bit-identical** with and without the shell in all 9 runs (so any LFP difference is the shell's
own field); shell rates 9.0-10.4 Hz median (4.4-16.0), no silent cells, healthy 9.0-9.5 Hz vs PD 9.6-10.2 Hz.

| placement 2 | row | bipolar max (seeds) | dorsal pair (0.95) / interior max | pair 1.0-1.1 / pair 0.95 | ventral pair (0.05) / interior max | monopolar max |
|---|---|---|---|---|---|---|
| S2, hard edge | mid | 0.95 (x3) | 1.45 | 0.08 | 0.70 | 0.70 |
| S2 + shell | mid | 0.95 (x3) | 1.53 | 0.09 | 0.72 | 0.70 |
| S2, hard edge | above | 0.95 (x3) | 1.21 | 0.34 | 1.04 | 0.70 |
| S2 + shell | above | 0.95 (x3) | 1.21 | 0.34 | 1.05 | 0.70 |
| T3b-180, hard edge | mid | 0.95 (x3) | 1.48 | 0.10 | 0.06 | 0.80 |
| T3b-180 + shell | mid | 0.95 (x3) | 1.67 | 0.06 | 0.06 | 0.80 |
| T3b-180, hard edge | above | 0.95 (x3) | 1.99 | 0.37 | 0.15 | 0.80 |
| T3b-180 + shell | above | 0.95 (x3) | 2.01 | 0.35 | 0.14 | 0.80 |

Plainly: **the dorsal-end bipolar peak survives the soft boundary and does not move.** With the shell it is still the
0.9-1.0 pair in every seed and row, slightly *stronger* on the mid row (1.48 -> 1.67 x the interior maximum under
T3b), and the pair reaching into the shell (1.0-1.1) stays small (0.06-0.35). Spike, monopolar and which-end results
are unchanged. The reason is visible in the design: the shell has no beta drive and its rate barely changes between
healthy and PD (+0.6-0.7 Hz), so in PD - healthy it adds almost nothing to the beta field. It softens the *cell*
boundary, not the *beta* boundary - and the end peak sits where beta-carrying cells stop. A shell that itself carried
PD beta (e.g. cortical or pallidal tissue next to the dorsolateral STN) would be a different question, and would need
its own beta source - an assumption this model does not make.

## S5 - cell-density gradient: skipped

S3 already shows that the interior hump follows cell density. A ventromedial-high density gradient would only move the
hump further ventral, away from the 0.55-0.85 window. It would not create a dorsal maximum, so S5 was not run. The
switch (`cfg.cell_density`, 12 bin weights, same N; default None = unchanged) stays in the code.

## Files

- Specs: `sweeps/sweetspot_common.py`, `sweeps/sweetspot.py` (S1-S3), `sweeps/sweetspot_lfp.py` (T3b, S2 LFP rerun),
  `sweeps/sweetspot_t3b180.py` (T3b at 180 deg, Pvalb and uniform, plus the uniform T1 LFP runs),
  `sweeps/sweetspot_pvalb1206.py` (measured Pvalb at 1206 cells, S2 1206; chained after it by `sweeps/sweetspot_chain2.sh`),
  `sweeps/sweetspot_s1206.py` (S1 at 1206), chained by `sweeps/sweetspot_chain.sh` (LFP runs at 2 jobs: about 4.8 GB each;
  three at once stalled into NEURON's nrn_timeout, and a same-seed rerun was clean). Switches: `cfg.ctx_motor_beta` (T3b; `phase_deg` 180 main, 0 control), `cfg.recordLFP` with `src/lfp_compat.py` (NetPyNE 1.1.1 LFP under
  NEURON 9), `cfg.cell_density` (unused). Config `F3b_T3` kept for the record (stopped runs).
- Analysis: `analyze_sweetspot.py` (table writer fixed: the interior/edge column previously printed a pandas method
  instead of the value; earlier committed `table_sweetspot.md` versions were affected in that one column only). Outputs: `per_run.csv`, `peaks.csv`, `table_sweetspot.md` (measure x condition x
  maximum), `profiles_mean.json`, `fig_sweetspot.png`, `fig_decomposition.png`, `decomposition.json`.
- `ratio_analysis.py` -> `ratios.md`, `ratios.json`, `fig_ratio.png`; `lfp_analysis.py` -> `lfp.md`, `lfp.json`,
  `fig_lfp.png`.
