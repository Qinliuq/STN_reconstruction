# PD runs for configuration F (open-loop GPe), 10 s, input seeds 1-8 (about 7 beta episodes per run at 0.70 /s).
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 10000
seeds = [1, 2, 3, 4, 5, 6, 7, 8]
outdir = 'sweeps/out/gpe_openloop'
conditions = [{'label': 'F_PD', 'group': 'parkinsonian', 'x': 0, 'cfg': {**configs.overrides('F'), 'gpe_state': 'parkinsonian'}}]
