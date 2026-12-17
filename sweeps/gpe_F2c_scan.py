# Configuration F2c healthy recalibration scan: cortical conductance per arrival x s (cfg.ctx_drive_scale), F2 (95 trains),
# healthy, 3 s, seeds 1-4. Target: population-mean STN rate 13.8-14.6 Hz (Mallet et al. 2008a controls).
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 3000
seeds = [1, 2, 3, 4]
outdir = 'sweeps/out/gpe_F2c_scan'
conditions = [{'label': f'scan_{s:.2f}', 'group': 'healthy', 'x': s, 'cfg': {**configs.overrides('F2'), 'ctx_drive_scale': s}}
              for s in (0.80, 0.85, 0.90, 0.95)]
