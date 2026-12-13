# Scale-up — PRELIMINARY, single wiring per size

**Status: complete (2026-12-13).** 30 runs: 3 sizes x healthy/PD, plus two interventions at 58 and 603 cells, 3 seeds each, 3 s each.
No crashes, no silent cells, no cells below 1 Hz, no depolarisation block.
Every number below is **preliminary: a single wiring per size, 3 seeds, 3 s.**

**Model.** F3b with the GPe->STN PD synapse scale x1.0, which is the primary PD state
(`results/gpe_openloop_F3/summary_F3b.md`, section 4). Nothing was retuned.

**Scaling rule** (`sweeps/scaleup_common.py`):

- **Per-cell inputs fixed:** 95 GPe trains (6.82 nS unitary, Atherton depression) and 100 cortical trains (0.5 nS,
  16 Hz each, distal).
- **STN-STN in-degree held at the 58-cell value.** The axis geometry is fixed, so a larger N packs cells denser and the
  distance rule would raise the in-degree in proportion to N. The connection probability is therefore scaled by 58/N
  (`cfg.stn_stn_ref_cells`, off by default). Measured mean in-degree: 5.97 at 58 cells, 5.60 at 603, 5.61 at 1206
  (edge effects; about 6% lower).
- **Input pools.** GPe trains are independent Poisson draws per (train, cell) at every N. Cells share only the common
  beta phase, so the shared-train fraction per pair is zero at every size. Cortical assemblies keep 31 cells each, so the
  assembly pool grows in proportion to N (2, 20 and 39 assemblies at 58, 603 and 1206 cells).
- **Caveat on "shared fraction per pair".** Growing the pools in proportion to N and holding the per-pair shared
  fraction constant cannot both hold. With a pool that grows as N, the number of cells driven by each shared source
  stays fixed (31 per assembly), so the per-cell shared input is fixed, but a *random* pair is less likely to share an
  assembly. The chance falls from about 0.49 at 58 cells to 0.048 at 603 and 0.024 at 1206. I implemented the
  proportional pool. Its consequence is visible in the healthy baseline: healthy normalised beta and synchrony fall
  with N (section 2). PD beta is driven by the common GPe beta phase, which is global, so it is unaffected.
- **Geometry.** Axis geometry, the 0.3/0.7/1/.../0.7/0.3 bin profile and the 20% PV+ fraction are unchanged; cells per
  bin scale with N (`cfg.pop_order`).
- **Numerics.** `cfg.cache_efficient` is on for all runs. It changes only NEURON's memory layout: a 40 ms test at 603
  cells gave identical spikes (2790 of 2790) and ran 2.3x faster.

## 1. Timing and the largest affordable size (figure 4)

| cells | wall time per simulated second | 3 s run | conditions |
|---|---|---|---|
| 58 | 84-95 s | 4-5 min | production, 4 parallel jobs |
| 603 | 1,520-1,840 s | 1.3-1.5 h | production, 4 parallel jobs |
| 1206 | 3,110-3,280 s | 2.6-2.7 h | production, 4 parallel jobs |
| 58 / 603 | 162 / 3,042 s | — | 1 s timing runs, before `cache_efficient` |

- **Scaling:** wall time grows as about N^1.2 (power fit to the production runs).
- **3k extrapolation:** about 10,700 s per simulated second at 3,073 cells, so 8.9 h per 3 s run. The six 3k size-series
  runs alone would take about 54 core-hours, about 13.4 h wall on 4 cores, above the ~10 h budget before any
  other runs. **The largest affordable size was therefore 1206 cells, not 3k.**
- **Actual cost:** the full set of 30 runs used 32.8 core-hours and finished in 8.2 h wall (12:52-21:06 UTC).

![wall time](fig4_walltime.png)

## 2. PD vs healthy across N (figure 1)

Seeds in the expected direction out of 3; values are seed means (healthy -> PD). **Required:** normalised beta and
synchrony. Rate, CV and bursting are reported only.

| feature | expected | 58 | 603 | 1206 |
|---|---|---|---|---|
| rate (Hz) | up | 3/3 (12.9 -> 25.1) | 3/3 (12.5 -> 24.6) | 3/3 (12.6 -> 24.5) |
| **normalised beta** | up | **3/3** (0.022 -> 0.180) | **3/3** (0.002 -> 0.167) | **3/3** (0.0004 -> 0.173) |
| **synchrony** | up | **3/3** (0.011 -> 0.108) | **3/3** (0.002 -> 0.098) | **3/3** (0.001 -> 0.098) |
| CV | down | 3/3 (0.78 -> 0.71) | 3/3 (0.78 -> 0.72) | 3/3 (0.78 -> 0.72) |
| bursting (fraction) | up | 3/3 (0.055 -> 0.080) | 3/3 (0.053 -> 0.076) | 3/3 (0.056 -> 0.075) |
| beta fraction | up | 3/3 (0.24 -> 0.73) | 3/3 (0.25 -> 0.89) | 3/3 (0.20 -> 0.93) |
| PPC (PD only) | > 0 | 0.163 | 0.166 | 0.168 |

By type (PV+ / PV−), PD rates are 35.7/22.4 Hz at 58 cells, 34.8/22.1 Hz at 603 and 35.0/21.9 Hz at 1206. Healthy
rates are 22.4/10.4, 21.9/10.2 and 22.0/10.2 Hz.

- **The PD signature survives scaling intact:** all seven rows go the expected way in 3/3 seeds at every size, and the
  PD values barely move with N (normalised beta 0.18 / 0.17 / 0.17, PPC 0.16-0.17).
- **What does change is the healthy baseline.** Healthy normalised beta falls from 0.022 to 0.0004, and synchrony
  from 0.011 to 0.001, as N grows. This is the shared-cortical-input caveat above, plus a smaller direct-coupling
  share per pair. The PD-healthy gap therefore *widens* with N, which strengthens rather than weakens the direction
  result. The 58-cell healthy beta was partly a small-network artefact.
- **Beta fraction rises with N in PD** (0.73 -> 0.93), because broadband shared variability shrinks while the global
  beta phase stays.
- **Estimator check:** at 603 and 1206 cells, normalised beta and synchrony use a random subsample of <= 5,000 pairs.
  The exact all-pairs values agree to within 0.001 in every PD run (for example 0.173 vs 0.175, 0.097 vs 0.097).

![directions](fig1_directions.png)

## 3. Axis profiles at 1206 cells (figure 2)

- **Rate:** rises along the axis in both states, from about 10 to 15 Hz healthy and from 21 to 27 Hz in PD. The
  shape follows the PV+ density profile.
- **Normalised beta (PD):** highest at axis 0.2-0.4 (0.19) and lower at the far end (0.15). Healthy is flat near 0.
- **PPC (PD):** peaks at about 0.3 (0.18) and falls to 0.15 at the far end.
- So in PD, beta and locking peak in the low-rate part of the axis rather than where rates are highest.
- **n_eff:** at least 175 cells per bin at 1206 cells, so no bin is flagged. For comparison, the 58-cell profiles have
  a minimum n_eff of 7.9 (**< 8, flagged**); this is one reason profiles are reported only at the largest N.

![profiles](fig2_profiles.png)

## 4. Interventions at 603 vs 58 cells (figure 3)

PD state, scale x1.0. Intervention minus untreated PD per seed; **toward** = toward healthy; gap = fraction of the
PD-healthy gap closed (negative = away).

| intervention | N | rate change | norm beta | PPC | synchrony | beta fraction | CV | bursting |
|---|---|---|---|---|---|---|---|---|
| HCN x0.5 | 58 | +0.6% | toward 3/3 (0.024) | mixed 2/3 (0.013) | mixed 1/3 (0.002) | mixed 2/3 | mixed 2/3 | mixed 1/3 |
| HCN x0.5 | 603 | +1.0% | toward 3/3 (0.027) | toward 3/3 (0.032) | toward 3/3 (0.021) | mixed 1/3 | toward 3/3 | away 0/3 (−0.21) |
| Kv3.1 x1.3 | 58 | −27% | **away 0/3 (−0.32)** | **away 0/3 (−0.27)** | toward 3/3 (0.18) | mixed 2/3 | mixed 2/3 | toward 3/3 (1.71) |
| Kv3.1 x1.3 | 603 | −26% | **away 0/3 (−0.27)** | **away 0/3 (−0.26)** | toward 3/3 (0.14) | toward 3/3 | mixed 2/3 | toward 3/3 (1.61) |

- **Directions hold from 58 to 603 cells.** No feature flips sign between sizes; magnitudes agree to within about 0.05
  of the gap.
- **HCN x0.5:** small and helpful on beta, PPC and synchrony (2-3% of the gap). At 603 cells all three reach 3/3,
  where at 58 PPC and synchrony were mixed; the larger network averages out cell-level noise. Bursting moves away.
- **Kv3.1 x1.3:** lowers rate by about a quarter. That pulls synchrony and bursting toward healthy (bursting
  overshoots, gap > 1) but pushes normalised beta and PPC **away**, by about a quarter to a third of the gap. This is
  the same rate-follows-direction pattern found in the F3b survey at the x1.45 state, now confirmed at the x1.0 state
  and at 603 cells.

![interventions](fig3_interventions.png)

## 5. Rate sanity check (603 vs 58 cells)

**603-cell rates are within ±20% of the 58-cell rates: yes.** Healthy is −2.8% overall (PV+ −2.2%, PV− −2.0%) and PD is
−2.0% (PV+ −2.6%, PV− −1.3%). 1206 cells is similar (−2.5% and −2.3%). Nothing was recalibrated.

## 6. Limits

- **Preliminary:** one wiring per size, 3 seeds, 3 s runs. Seed counts out of 3 cannot separate small effects from
  wiring-specific ones.
- **No 3k run:** cost (section 1).
- **Shared-input scaling:** the cortical shared fraction per random pair falls with N (caveat above). A
  constant-shared-fraction variant (assembly size growing as N) would test whether the healthy-baseline change
  matters.
- **STN-STN in-degree** is about 6% lower at 603/1206 than at 58 (edge effects).

## Files

- `sweeps/scaleup.py`, `sweeps/scaleup_common.py`, `sweeps/scaleup_timing.py`: run specs. Log: `sweeps/scaleup.log`.
- `results/scaleup/analyze_scaleup.py`: analysis. Outputs: `per_run.csv`, `directions.csv`, `interventions.csv`,
  `timing.csv`, `profiles.json`, `analysis_print.txt`, and `fig1`-`fig4`.
- Code changes: `cfg.stn_stn_ref_cells` (in-degree scaling, off by default) in `src/cfg.py` / `src/netParams.py`;
  in-degree logging in `src/init.py`.

