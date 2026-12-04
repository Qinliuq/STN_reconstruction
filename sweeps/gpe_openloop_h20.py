# 20 s healthy references for configuration F (paired per-seed PPC), seeds 1-8; otherwise as F_healthy.
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 20000
seeds = [1, 2, 3, 4, 5, 6, 7, 8]
outdir = 'sweeps/out/gpe_openloop'
conditions = [{'label': 'F_healthy20', 'group': 'healthy', 'x': 0, 'cfg': {**configs.overrides('F'), 'gpe_state': 'healthy'}}]
