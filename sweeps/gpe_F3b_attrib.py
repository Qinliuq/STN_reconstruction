# F3b rate-direction attribution (PD only, 3 s, seeds 1-5; healthy reference = F3b_healthy 3 s in sweeps/out/gpe_F3b):
# - F3b_PD_scale1:   PD with the GPe->STN state synapse scale 1.0 instead of 1.45 (Chu et al. 2015), depression on
# - F3b_PD_nostd_matched: PD with depression off (cfg.gpe_std None) and the unitary conductance scaled so the analytic mean
#   delivered GPe conductance equals the F3b healthy mean (8.757 nS): 95 trains x 14.1 Hz x u x 1.45 x 9.055 ms -> u = 0.498 nS
#   (vs 6.82 nS with depression; without depression 6.82 nS would deliver ~120 nS in PD)
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 3000
seeds = [1, 2, 3, 4, 5]
outdir = 'sweeps/out/gpe_F3b_attrib'
PD = {**configs.overrides('F3b'), 'gpe_state': 'parkinsonian', 'gpe_duty': 'sustained', 'gpe_params': {'beta_depth': configs.F2C_PD_DEPTH}}
conditions = [
    {'label': 'F3b_PD_scale1', 'group': 'attrib', 'x': 1,
     'cfg': {**PD, 'gpe_params': {'beta_depth': configs.F2C_PD_DEPTH, 'synapse_scale': 1.0}}},
    {'label': 'F3b_PD_nostd_matched', 'group': 'attrib', 'x': 2,
     'cfg': {**PD, 'gpe_std': None, 'gpe_unitary_nS': configs.F3B_NOSTD_MATCHED_NS}},
]
