# Firing rate against per-spike beta locking, cell by cell

Do faster STN cells lock more or less tightly to beta, per spike? Full PD, reduced PD and healthy runs, seeds 1-3, existing runs only.

## Answer

| state | whole network, rate vs PPC | at a fixed position (virtual tracks) |
|---|---|---|
| Full PD | weakly positive: ρ +0.22 (603), +0.31 (1206); 3/3 seeds each | **about zero**: slope 0.00 to +0.02, sign varies by seed |
| Reduced PD, 603 (dorsal cortical beta) | positive: ρ +0.38 to +0.40; 3/3 | **negative**: slope −0.13 to −0.15; 0/3 seeds positive |
| Reduced PD, 1206 (no cortical beta) | negative: ρ −0.34; 0/3 positive | **negative**: slope −0.10 to −0.11; 0/3 positive |
| Healthy | ρ +0.03 to +0.10, slope 0: no relation | zero |

- **Virtual tracks do not recover the whole-network sign.** They recover the relation at a fixed position.
- **The positive whole-network relation comes from shared topography.** Rate and PPC both rise dorsally. Holding axis position fixed takes the full-PD slope from +0.11 to −0.01 and the reduced 603 slope from +0.19 to −0.14.
- **The negative relation in the reduced state is mostly cell type.** PV+ cells fire faster and lock less. Holding type fixed as well leaves −0.01 (603) and −0.04 (1206).
- **All three references agree** on sign and size, including the local population activity that patient recordings allow.

**Prediction for patient tracks:** no within-track rate-locking slope if the full PD state is right, and a clear negative one (−0.07 to −0.10 PPC per doubling of rate) if the reduced state is right.

![PPC against rate](fig_ppc_vs_rate.png)

## Slopes and correlations (seed means)

Slope = change in PPC per unit log(rate). In brackets: seeds with a positive value, of 3.

| cells | state | reference | ρ all | ρ PV+ | ρ PV− | slope, raw | + axis position | + axis and type | track slope |
|---|---|---|---|---|---|---|---|---|---|
| 603 | full | pallidal | +0.22 (3) | +0.16 (3) | +0.21 (3) | +0.113 (3) | −0.010 (1) | +0.011 (1) | +0.005 (2) |
| 603 | full | lfp | +0.23 (3) | +0.15 (3) | +0.22 (3) | +0.117 (3) | −0.009 (0) | +0.009 (1) | −0.000 (1) |
| 603 | full | local | +0.22 (3) | +0.13 (3) | +0.21 (3) | +0.107 (3) | −0.010 (1) | +0.008 (1) | +0.004 (2) |
| 603 | reduced | pallidal | +0.38 (3) | +0.37 (3) | +0.63 (3) | +0.194 (3) | −0.141 (0) | −0.013 (1) | −0.145 (0) |
| 603 | reduced | lfp | +0.40 (3) | +0.37 (3) | +0.64 (3) | +0.216 (3) | −0.128 (0) | −0.007 (2) | −0.132 (0) |
| 603 | reduced | local | +0.39 (3) | +0.36 (3) | +0.63 (3) | +0.191 (3) | −0.132 (0) | −0.012 (1) | −0.134 (0) |
| 603 | healthy | pallidal | +0.10 (3) | +0.16 (3) | +0.07 (3) | +0.003 (2) | +0.004 (2) | +0.008 (3) | +0.004 (2) |
| 603 | healthy | lfp | +0.05 (3) | +0.04 (3) | +0.02 (2) | −0.003 (1) | −0.004 (1) | −0.008 (1) | −0.004 (1) |
| 603 | healthy | local | +0.03 (3) | +0.05 (3) | +0.01 (2) | −0.004 (1) | −0.004 (1) | −0.006 (1) | −0.004 (1) |
| 1206 | full | pallidal | +0.31 (3) | +0.03 (2) | +0.23 (3) | +0.150 (3) | −0.011 (1) | +0.012 (2) | +0.013 (2) |
| 1206 | full | local | +0.32 (3) | +0.04 (2) | +0.24 (3) | +0.154 (3) | −0.004 (1) | +0.019 (3) | +0.022 (2) |
| 1206 | reduced | pallidal | −0.34 (0) | −0.14 (0) | −0.08 (0) | −0.106 (0) | −0.101 (0) | −0.040 (0) | −0.106 (0) |
| 1206 | reduced | local | −0.33 (0) | −0.13 (0) | −0.08 (0) | −0.102 (0) | −0.098 (0) | −0.039 (0) | −0.101 (0) |
| 1206 | healthy | pallidal | +0.10 (3) | +0.11 (3) | +0.07 (3) | +0.000 (2) | +0.001 (2) | +0.003 (3) | −0.000 (2) |
| 1206 | healthy | local | +0.05 (3) | −0.03 (1) | +0.03 (2) | −0.001 (1) | −0.001 (1) | −0.003 (1) | −0.004 (0) |

- **Within cell types**, the whole-network ρ mixes in position in the same way, so the positive within-type values at 603 cells are not evidence of a local relation.
- **Tracks:** 200 per run, each a line through a random cell at a random angle, using the 10 cells nearest the line. They span only about 0.1 of the axis (median). Lines along the axis (span about 0.7) give the same answer once depth is a covariate (`track_slope_axis` in `slopes.csv`).
- **Share of runs with a positive track slope**, over seeds and references: full PD 5/9 (603) and 4/6 (1206); reduced 0/9 and 0/6.
- **Spearman has a small positive bias.** PPC is noisier and right-skewed in cells with few spikes, so ρ reaches about +0.1 with no locking at all (healthy runs, and synthetic data with zero locking). Read weak positive ρ against that level. The slopes do not show it.

## Methods

- **Window: 2.5 s, not 25 s.** Patient recordings are 25 s per depth, but the runs are 3 s. All cells are used over 0.5-3 s; the first 0.5 s is the start-up transient that every analysis here drops. The 25 s statistics could therefore not be run.
- **PPC:** the `results/scaleup` estimator (`network_metrics.beta_ppc`), reproduced cell by cell. For the LFP and local references only the phase changes. That estimator needs the generator's beta segments, which patient data lack, so `ppc0_local` gives the segment-free PPC; it leads to the same conclusions.
- **Local reference:** cells within 0.1 of a point 0.1 away along the axis, averaged over both sides of the cell (about 109 cells per side at 603, 214 at 1206).
- **Filters:** existing zero-phase Butterworth, at each signal's 13-30 Hz peak ±3 Hz.
- **Healthy, pallidal reference:** uses the seed-matched full-PD phase and is a null reference. Healthy has no pallidal beta.
- **Positions:** x, y and z are not stored in the runs. They were regenerated from the placement seed, without a simulation, and match the stored axis position of every cell.
- **Checks:** mean PPC per cell type matches `results/celltype_fullPD`. The code recovered positive, negative and zero relations from synthetic data.

## Caveats

- **Use 603 cells to compare states.** Both 603 PD runs have the same PV+ placement and dorsal cortical beta. The 1206 reduced runs have no cortical beta, so 1206 mixes state with input. That is also why the reduced whole-network sign differs between sizes.
- **No LFP reference at 1206 cells:** those runs were made without LFP.
- **Three seeds of one network layout per size.** Tracks within a run share cells, so the replicates are the seeds, not the tracks; ignore the per-run track standard errors as evidence.
- **Mixed-model convergence:** 2 of 45 random-angle fits and 5 of 45 axis fits did not report convergence, nearly all in healthy runs with slope near 0.
- **LFP reference includes the cell's own field.** The local reference excludes the cell and agrees, so this does not drive the result.
- The "603-cell" runs contain 600 cells.

## Files

- `per_cell.csv`: one row per cell and run. `slopes.csv`: every statistic per run and reference.
- `export_603_{full,reduced}_s1.npz`: spike times (ms) and cell index, cell type, positions (normalised and µm), LFP traces (mV) with contact positions, and the pallidal phase, to test the patient pipeline. The first 500 ms (`t0_ms`) is the transient. Loads without pickle.
- `analyze_unit_rate_locking.py`: reads raw runs from `sweeps/out` (not in git), or from `--root`.
