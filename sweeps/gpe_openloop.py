# Open-loop GPe PD model (configuration F, src/gpe_openloop.py; parameters results/gpe_openloop/parameters.md).
# Healthy: independent Poisson GP-TI trains; PD: lower GP-TI rate + beta-locked fraction in episodes, GPe->STN x1.45.
# Cortex healthy (T1) in both, no STN->GPe feedback, K_ATP off, no spatial topography in the GPe drive.
# 8 input seeds, 3 s. GPE_OL_LABELS restricts the set (the healthy check runs first: GPE_OL_LABELS=F_healthy).
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 3000
seeds = [1, 2, 3, 4, 5, 6, 7, 8]
x_label = 'condition'
reference_group = 'healthy'
outdir = 'sweeps/out/gpe_openloop'
F = configs.overrides('F')
ALL = [{'label': 'F_healthy', 'group': 'healthy', 'x': 0, 'cfg': {**F, 'gpe_state': 'healthy'}},
       {'label': 'F_PD', 'group': 'parkinsonian', 'x': 1, 'cfg': {**F, 'gpe_state': 'parkinsonian'}}]
want = os.environ.get('GPE_OL_LABELS', 'F_healthy,F_PD').split(',')
conditions = [c for c in ALL if c['label'] in want]
