# PD-state programme on configuration E (src/configs.py: D + F1 + F2 + T1), results/pd_state_E.
# Phase A (P0, inputs only): healthy reference + PD under uniform and graded (configuration D) pallidal depth,
# input seeds 1-8 (ctx_seed s, gpe_seed 100 + s) on one fixed network (loc 1, conn 4), 3 s per run (as earlier specs).
# Healthy GPe depth is 0.1 in every group whatever beta_width is, so each seed's healthy run is the matched reference
# for both PD depths. Uniform depth = beta_width 1e9 (depth 1.0 in every group, as Dref_uni_pd / ctx_topography).
# PD_STATE_SEEDS restricts the seeds (e.g. PD_STATE_SEEDS=1 for a smoke run).
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 3000
seeds = [int(s) for s in os.environ.get('PD_STATE_SEEDS', '1,2,3,4,5,6,7,8').split(',')]
x_label = 'condition'
reference_group = 'healthy'
outdir = 'sweeps/out/pd_state_E'

E = configs.overrides('E')
PD = {'ctx_state': 'parkinsonian', 'gpe_state': 'parkinsonian'}
HEALTHY = {'ctx_state': 'healthy', 'gpe_state': 'healthy'}
DEPTH = {'graded': {}, 'uniform': {'gpe_params': {'beta_width': 1e9}}}
# supplementary control (added after the Phase A uniform/graded runs): uniform depth at the graded condition's mean group
# depth (0.498 ~ 0.5; depth = beta_floor 0.2 + (beta_modulation - 0.2) x 1 = 0.5), so uniform and graded deliver the same
# mean pallidal beta depth. The main 'uniform' condition (depth 1.0, as Dref_uni_pd) delivers ~2x the graded mean.
DEPTH['uniform05'] = {'gpe_params': {'beta_width': 1e9, 'beta_modulation': 0.5}}

conditions = [{'label': 'E_healthy', 'group': 'healthy', 'x': 0, 'cfg': {**E, **HEALTHY}}]
for i, (dep, dcfg) in enumerate(DEPTH.items()):
    conditions.append({'label': f'E_P0_{dep}', 'group': 'parkinsonian', 'x': i + 1, 'cfg': {**E, **PD, **dcfg}})
