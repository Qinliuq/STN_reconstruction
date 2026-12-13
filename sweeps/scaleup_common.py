# Scale-up (preliminary, single wiring per size): F3b with the GPe->STN PD synapse scale x1.0 as the primary PD state
# (results/gpe_openloop_F3/summary_F3b.md, section 4). Nothing retuned. Per-cell inputs fixed (95 GPe trains, 100 cortical
# trains, unitary conductances, depression); STN-STN in-degree held at the 58-cell value (cfg.stn_stn_ref_cells);
# N set by cfg.pop_order (cells per bin scale with N; bin profile and PV+ fraction unchanged). GPe trains are independent
# per (train, cell) at every N (shared input only via the common beta phase); cortical assemblies keep 31 cells each, so
# the assembly pool grows in proportion to N.
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

POP_ORDER = {58: 60, 600: 600, 1200: 1200}   # pop_order -> cells: 60 -> 58, 600 -> 603, 1200 -> 1206
# largest size from the timing step (results/scaleup/summary_scaleup.md): ~1200 cells fits ~10 h of 4-core compute with
# the 600-cell interventions; 3000 cells would need ~43 core-hours for the size series alone
# cache_efficient: NEURON memory layout only (identical spikes at 600 cells, 40 ms test; 2.3x faster)
BASE = {**configs.overrides('F3b'), 'stn_stn_ref_cells': 58, 'cache_efficient': True}
HEALTHY = {**BASE, 'gpe_state': 'healthy'}
PD = {**BASE, 'gpe_state': 'parkinsonian', 'gpe_duty': 'sustained',
      'gpe_params': {'beta_depth': configs.F2C_PD_DEPTH, 'synapse_scale': 1.0}}


def sized(cfg, n):
    return {**cfg, 'pop_order': POP_ORDER[n]}
