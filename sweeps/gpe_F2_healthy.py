# Configuration F2 healthy check: 95 GP-TI trains per STN cell (and the 57 / 130 bracket), healthy GPe, 3 s, seeds 1-8.
# Compared with F_healthy (sweeps/out/gpe_openloop) per seed; per-cell total GPe weight is F's by construction.
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 3000
seeds = [1, 2, 3, 4, 5, 6, 7, 8]
outdir = 'sweeps/out/gpe_F2'
conditions = [{'label': f'{c}_healthy', 'group': 'healthy', 'x': i, 'cfg': {**configs.overrides(c), 'save_gpe_arrivals': True}}
              for i, c in enumerate(('F2', 'F2_N57', 'F2_N130'))]
