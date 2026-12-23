# PD direction, step 1: factorial core (58 cells, 3 s, 5 seeds). See sweeps/pd_direction_common.py.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pd_direction_common import HEALTHY, package  # noqa: E402

duration = 3000
seeds = [1, 2, 3, 4, 5]
outdir = 'sweeps/out/pd_direction'
P = [('G1',), ('G1', 'G2'), ('G1', 'G2', 'G3'), ('G1', 'G2', 'G3', 'C2')]
conditions = [{'label': 'healthy', 'group': 'healthy', 'x': 0, 'cfg': HEALTHY}]
conditions += [{'label': '+'.join(p), 'group': 'pd', 'x': k + 1, 'cfg': package(*p)} for k, p in enumerate(P)]
conditions += [{'label': f'G1+G2+G3+C2+C1_c{c:g}', 'group': 'pd', 'x': 5 + k, 'cfg': package('G1', 'G2', 'G3', 'C2', 'C1', c=c)}
               for k, c in enumerate((0.1, 0.2, 0.4))]
