# F3b main (F3 combined corner with 100 near-quantal distal cortical trains, 0.5 nS; total rate from sweeps/gpe_F3b_scan.py), seeds 1-5:
# healthy 20 s (PPC reference), PD 10 s (Mallet GP-TI rate, sustained beta at the F2c depth, scale 1.45), healthy 3 s.
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 3000
seeds = [1, 2, 3, 4, 5]
outdir = 'sweeps/out/gpe_F3b'
PD = {'gpe_state': 'parkinsonian', 'gpe_duty': 'sustained', 'gpe_params': {'beta_depth': configs.F2C_PD_DEPTH}}
conditions = [
    {'label': 'F3b_healthy20', 'group': 'healthy', 'x': 0, 'cfg': {**configs.overrides('F3b'), 'duration': 20000}},
    {'label': 'F3b_PD_sustained', 'group': 'parkinsonian', 'x': 1, 'cfg': {**configs.overrides('F3b'), **PD, 'duration': 10000, 'save_gpe_arrivals': True}},
    {'label': 'F3b_healthy', 'group': 'healthy', 'x': 0, 'cfg': {**configs.overrides('F3b'), 'save_gpe_arrivals': True}},
]
