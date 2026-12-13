# Per-cell lognormal K_ATP density fitted to McIver 2019: no fit exists (Phase C, item 1), 2026-12-02

**Request.** Give each cell its own K_ATP density from a lognormal, with the same distribution for PV+ and PV− (k_Ca 20 µM). Fit the median and σ in isolated cells
to McIver's two targets together:
- population autonomous rate ×0.29 (2.7 / 9.4 Hz = 0.287);
- 55% of cells autonomously active.

The control mismatch is kept and stated: the model is 100% active at baseline, McIver 80%.

**Method**
1. **Lookup.** One isolated cell per density: 0, then 80 log-spaced values from 1e-8 to 1e-3 S/cm², per type.
   - Tool: `src/katp_population.py --grid 1 1e-8 1e-3 80`. It is checked against `single_cell.py`: 22.33 / 10.67 Hz and 6.67 / 0 Hz agree exactly.
   - Rate and CV over 2–6 s. Active = at least 2 spikes in 4 s.
   - Output: `lookup.npz`.
2. **Population expectations.** R(m, σ) = 0.2·E[r_PV+] + 0.8·E[r_PV−] and A(m, σ) = 0.2·P[PV+ active] + 0.8·P[PV− active], over g ~ LogN(m, σ).
   - Computed on 2001 normal quantiles: rate interpolated in log g, activity nearest-neighbour.
   - Code: `fit.py`.
   - Scan: log10 m from −9 to −2 and σ from 0.02 to 8 (`frontier_grid.npy`).

**Lookup (isolated cells, no input)**

| density (S/cm²) | 0 | 1.2e-7 | 2.9e-7 | 4.4e-7 | 6.9e-7 | 1.1e-6 | 3.9e-6 | 9.4e-6 | 1.5e-5 | 3.5e-5 | 5.4e-5 | ≥ 8.4e-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PV+ Hz (CV) | 22.5 | 22.25 | 22.25 | 21.75 | 21.5 | 21.0 | 16.75 | 11.25 | 6.75 (0.28) | 11.5 (0.72) | 2.75 (0.27) | 0 |
| PV− Hz (CV) | 6.75 | 6.5 | 5.25 | **0** | 5.25 (0.70) | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

- PV− stops at about 4e-7 – 1e-6, and fires intermittently near that edge.
- PV+ stops only above about 8e-5, two decades higher. Between 1.5e-5 and 5e-5 its firing becomes irregular and non-monotone in density.

## Result

| constraint | best reachable |
|---|---|
| active fraction 0.53–0.57 | lowest rate ratio **×0.53** (target ×0.29), at median 10^−6.0 S/cm² and σ 7.9 (a spread over ~7 decades) |
| rate ratio 0.287 ± 0.01 | highest active fraction **0.29** (target 0.55) |
| both, least-squares compromise | ×0.34 at 34% active (median 10^−4.3, σ 8.0); both targets missed |

**No lognormal shared by both types reproduces McIver's rate loss and active fraction together.**
1. A shared distribution always silences PV− before PV+, because their thresholds are two decades apart. So the active fraction of PV+ is never below that of PV−.
2. Reaching 55% active then needs about half of the PV− cells plus most PV+ cells active.
3. Active PV+ cells fire at 7–22 Hz and active PV− cells at 5–6.75 Hz (no lower). With that mix the population rate stays at ×0.5 or more.
4. Restricting the scan to σ ≤ 3 makes this worse.

**Fallback, as instructed: uniform 6.5e-6 S/cm² in both types**
- In isolation, PV+ fires at 14.0 Hz (CV 0.01, 0% silent) and PV− is 100% silent. The population rate is ×0.285, and 20% of cells are active.
- This is the case you flagged: it removes PV− pacemaking entirely. The per-spike entrainment comparison in P1/P3 is biased by that, especially for PV−.
- The per-cell switch (`cfg.katp_dist`, `tools.katp_cell_densities`) is implemented and off by default.

**What would fit (not run):** per-type distributions.
- Rough arithmetic: silence nearly all PV+ and keep about 69% of PV− active at ~5.5 Hz. That gives about 55% active at about ×0.30.
- This inverts the bias: PV+ pacemaking would be removed instead.
- Neither choice keeps both types partly pacemaking at McIver's population numbers, because PV− cannot fire below about 5 Hz.
