# F3 main (combined corner: data GPe unitary + depression + anatomical placement; cortical scalar 24), seeds 1-5:
# healthy 20 s (PPC reference), PD 10 s (Mallet GP-TI rate, sustained beta at the F2c depth, scale 1.45), healthy 3 s.
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 3000
seeds = [1, 2, 3, 4, 5]
outdir = 'sweeps/out/gpe_F3'
PD = {'gpe_state': 'parkinsonian', 'gpe_duty': 'sustained', 'gpe_params': {'beta_depth': configs.F2C_PD_DEPTH}}
conditions = [
    {'label': 'F3_healthy20', 'group': 'healthy', 'x': 0, 'cfg': {**configs.overrides('F3'), 'duration': 20000}},
    {'label': 'F3_PD_sustained', 'group': 'parkinsonian', 'x': 1, 'cfg': {**configs.overrides('F3'), **PD, 'duration': 10000, 'save_gpe_arrivals': True}},
    {'label': 'F3_healthy', 'group': 'healthy', 'x': 0, 'cfg': {**configs.overrides('F3'), 'save_gpe_arrivals': True}},
]
