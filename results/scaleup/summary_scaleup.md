# Scale-up — PRELIMINARY, single wiring per size

**Status: in progress.** Runs are still going; this page is filled in as they finish.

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
- **Geometry.** Axis geometry, the 0.3/0.7/1/.../0.7/0.3 bin profile and the 20% PV+ fraction are unchanged; cells per
  bin scale with N (`cfg.pop_order`).
- **Numerics.** `cfg.cache_efficient` is on for all runs. It changes only NEURON's memory layout: a 40 ms test at 603
  cells gave identical spikes (2790 of 2790) and ran 2.3x faster.

PLACEHOLDER_RESULTS
