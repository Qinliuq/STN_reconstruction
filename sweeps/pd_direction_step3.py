# PD direction, step 3: leave-one-out on the passing package G1+G2+G3+C2+C1 (c = 0.2), plus I1 (K_ATP) on top as a
# stress test. 58 cells, 3 s, 5 seeds; healthy and the full package (and full minus C1) are the step-1 runs.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pd_direction_common import package  # noqa: E402

duration = 3000
seeds = [1, 2, 3, 4, 5]
outdir = 'sweeps/out/pd_direction'
FULL = ('G1', 'G2', 'G3', 'C2', 'C1')
conditions = []
for drop in ('G1', 'G2', 'G3', 'C2'):
    comps = tuple(x for x in FULL if x != drop)
    conditions.append({'label': f'full_c0.2-{drop}', 'group': 'loo', 'x': len(conditions), 'cfg': package(*comps, c=0.2)})
conditions.append({'label': 'full_c0.2-C1beta', 'group': 'loo', 'x': 4, 'cfg': package(*FULL, c=0.2, c1_beta=False)})
conditions.append({'label': 'full_c0.2-C1corr', 'group': 'loo', 'x': 5, 'cfg': package(*FULL, c=0.2, c1_corr=False)})
conditions.append({'label': 'full_c0.2+I1', 'group': 'stress', 'x': 6, 'cfg': package(*FULL, 'I1', c=0.2)})
