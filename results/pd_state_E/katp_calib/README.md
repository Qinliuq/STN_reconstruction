# K_ATP calibration to McIver et al. 2019 in isolated cells (Phase B), 2026-12-01

**Setup**
- Ca²⁺-gated K_ATP (`mod/katp_stn.mod`), k_Ca = 20 µM (`katp_kca = 0.02` mM), pdscale 1, uniform in all sections.
- The same density is used in PV+ and PV−. Cells are configuration D/E: the cell parameters are identical in D and E.
- No synaptic input. Rates and CV are taken over 1–4 s of a 4 s run.

```
python src/single_cell.py --cell PVN --param katp_gbar --values 0 1e-7 2e-7 3e-7 4e-7 5e-7 7e-7 1e-6 2e-6 5e-6 1e-5 2e-5 --cfg katp_kca=0.02 --save ...
python src/single_cell.py --cell PVP --param katp_gbar --values (same) --cfg katp_kca=0.02 --save ...
python src/single_cell.py --cell PVP --param katp_gbar --values 6e-6 6.5e-6 7e-6 --cfg katp_kca=0.02
```

Full output: `PVP_kca20uM.txt`, `PVN_kca20uM.txt`, `PVP_kca20uM_refine.txt`. Spike times: `*.npz`.

## Autonomous (0 nA) firing

| gbar (S/cm²) | PV+ Hz (CV) | PV− Hz (CV) | population mean* (Hz) | ratio to gbar 0 | active fraction* |
|---|---|---|---|---|---|
| 0 | 22.3 (0.00) | 6.7 (0.01) | 9.82 | 1.00 | 1.00 |
| 1e-7 | 22.3 | 6.7 (0.04) | 9.82 | 1.00 | 1.00 |
| 2e-7 | 22.3 | 6.0 (0.31) | 9.26 | 0.94 | 1.00 |
| 3e-7 | 22.0 | 6.0 (0.30) | 9.20 | 0.94 | 1.00 |
| 4e-7 | 22.0 | **2.0 (0.46)** | 6.00 | 0.61 | 1.00 |
| 5e-7 | 21.7 | 6.7 (0.01) | 9.70 | 0.99 | 1.00 |
| 7e-7 | 21.3 | 6.0 (0.30) | 9.06 | 0.92 | 1.00 |
| 1e-6 | 21.0 | **silent** | 4.20 | 0.43 | 0.20 |
| 2e-6 | 19.3 | silent | 3.86 | 0.39 | 0.20 |
| 5e-6 | 15.3 | silent | 3.06 | 0.31 | 0.20 |
| 6e-6 | 14.3 | silent | 2.86 | 0.29 | 0.20 |
| **6.5e-6** | **14.0 (0.01)** | **silent** | **2.80** | **0.285** | **0.20** |
| 7e-6 | 13.3 | silent | 2.66 | 0.27 | 0.20 |
| 1e-5 | 10.7 | silent | 2.14 | 0.22 | 0.20 |
| 2e-5 | 7.0 (0.01) | silent | 1.40 | 0.14 | 0.20 |

\* Population of the network's type mix: 20% PV+ and 80% PV− (`netParams.PVPproportion`). Within a type all isolated cells are identical,
so the active fraction can only be 1.0, 0.2 or 0.

**McIver targets** (Table S1)
- Control median 9.4 Hz with 80% active; 6-OHDA median 2.7 Hz with 55% active.
- So the rate ratio is ×0.29, and the active fraction goes 0.80 → 0.55 (×0.69).
- The model's control population mean (9.8 Hz) is close to McIver's control median, but 100% of model cells are active against 80%.

## Result: no single density reproduces both McIver measures

- **PV− cells are silenced by 1e-6 S/cm².** Below that, their firing is irregular and non-monotonic in density (2.0–6.7 Hz, CV up to 0.46).
  - PV− is a marginal pacemaker at 6.7 Hz: it is silent at CaT ≤ 1.0 (`cfg.py`). K_ATP pushes it across the edge of its pacemaking range.
  - The 4e-7 point (2.0 Hz) sits between 3e-7 and 5e-7, which both fire at 6–6.7 Hz. It is not a usable calibration point.
- **PV+ cells only slow, and stay perfectly regular (CV ≤ 0.01).** They never stop at these densities, as already found in `results/katp_single_cell_v2`.
- **The model cannot produce McIver's partial loss of active cells** (80 → 55%).
  - It has two states: all cells active, or only the 20% PV+ active.
  - At every density that reduces the rate substantially, the active fraction overshoots to 0.20 (×0.25 of control, against ×0.69 measured).
- **The model also cannot produce McIver's rise in irregularity in active PD cells** (CV 0.20 → 0.35). The surviving PV+ cells fire regularly.

**Density matching the rate loss: 6.5e-6 S/cm².** The population-mean autonomous rate falls ×0.285 (McIver ×0.29).
- Isolated PV+: 14.0 Hz (from 22.3), CV 0.01.
- Isolated PV−: silent (from 6.7 Hz).
- Active fraction: 0.20 (from 1.0).
- Bracket: 6e-6 gives ×0.29 and 7e-6 gives ×0.27. The match is robust in PV+ because PV− is silent everywhere above 1e-6.
- I propose **6.5e-6 S/cm²** for P1/P3, unless you want a different criterion.
  - The alternative, matching the active fraction, has no solution between 0.20 and 1.0 with identical cells per type.
  - Matching the median rate fails as well. The model's median is the PV− rate, so it needs a PV− rate near 1.9 Hz, and PV− only gives that at the unstable 4e-7 point.
- With synaptic input, K_ATP opens more, because [Ca]i is 30–80 µM while firing against 14–36 µM at rest. So the network effect at this density will be
  stronger than the isolated-cell rate suggests. P1 tests this, with the 2 Hz / depolarisation-block stop rules.

**K_ATP block (McIver glibenclamide).** Setting the density to 0 restores 22.3 / 6.7 Hz by construction. In the data, block brings 6-OHDA firing back to
control levels (7.1 Hz vs 9.4 Hz control, p = 0.50), so the model's block direction matches. This is what the Phase D items K_ATP ×0.5 / 0 test.
