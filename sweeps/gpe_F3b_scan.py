# F3b healthy scan: 100 cortical trains per cell at 0.5 nS (distal), total arrival rate x ctx_rate_scale (80/s per cell x s),
# 2 seeds, 3 s. Loose target: all-cell mean rate ~10-20 Hz.
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 3000
seeds = [1, 2]
outdir = 'sweeps/out/gpe_F3b_scan'
conditions = [{'label': f'rate_{s:g}', 'group': 'healthy', 'x': s, 'cfg': {**configs.overrides('F3b_base'), 'ctx_rate_scale': float(s)}}
              for s in (10, 20)]  # 40 and 80 dropped once 20 reached the target
