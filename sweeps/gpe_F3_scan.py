# F3 (combined corner: data GPe unitary + depression + anatomical placement) healthy cortical-scalar scan.
# Loose target (new working rule): population-mean STN rate ~10-20 Hz. 2 seeds, 3 s. Cortical conductance per
# arrival = 0.8 nS x ctx_drive_scale. 10 and 16 added after 1.5-6 saturated at ~4-6 Hz (beyond the compound EPSC).
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 3000
seeds = [1, 2]
outdir = 'sweeps/out/gpe_F3_scan'
conditions = [{'label': f'scan_{s:.2f}', 'group': 'healthy', 'x': s, 'cfg': {**configs.overrides('F3_both'), 'ctx_drive_scale': s}}
              for s in (1.5, 2.5, 4.0, 6.0, 10.0, 16.0)]
