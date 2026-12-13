# Scale-up (PRELIMINARY, single wiring per size), all production runs in one pool so the 4 cores stay busy; longest runs
# first. Size series: healthy and PD at 1200, 600 and 58 cells; interventions (HCN x0.5, Kv3.1 x1.3; PD) at 600 and at 58
# (the 58-cell F3b survey used the x1.45 PD state, so 58 is rerun on the primary x1.0 state for the comparison).
# 3 seeds, 3 s. Settings: sweeps/scaleup_common.py.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scaleup_common import HEALTHY, PD, sized  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/scaleup'
BLOCKS = {'hcn0.5': {'gHCN': 0.5}, 'kv31x1.3': {'gKv31': 1.3}}
conditions = []
for n in (1200, 600, 58):
    conditions += [{'label': f'N{n}_healthy', 'group': 'healthy', 'x': n, 'cfg': sized(HEALTHY, n)},
                   {'label': f'N{n}_PD', 'group': 'parkinsonian', 'x': n, 'cfg': sized(PD, n)}]
    if n in (600, 58):
        conditions += [{'label': f'N{n}_{k}', 'group': 'intervention', 'x': n, 'cfg': {**sized(PD, n), 'channel_block': v}}
                       for k, v in BLOCKS.items()]
