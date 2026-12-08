# Configuration F2c healthy runs (recalibrated cortical drive), 95 / 57 / 130 trains, 3 s, seeds 1-8; arrivals logged.
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 3000
seeds = [1, 2, 3, 4, 5, 6, 7, 8]
outdir = 'sweeps/out/gpe_F2c'
conditions = [{'label': f'{c}_healthy', 'group': 'healthy', 'x': i, 'cfg': {**configs.overrides(c), 'save_gpe_arrivals': True}}
              for i, c in enumerate(('F2c', 'F2c_N57', 'F2c_N130'))]
