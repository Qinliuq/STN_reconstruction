# PD direction, step 5: confirm the passing package G1+G2+G3+C2+C1 (c = 0.2) at 603 cells, healthy vs PD, seeds 1-3,
# open loop. Scale-up rules of sweeps/scaleup_common.py (STN-STN in-degree of the 58-cell network, cache_efficient).
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pd_direction_common import HEALTHY, package  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/pd_direction_603'
SIZE = {'pop_order': 600, 'stn_stn_ref_cells': 58, 'cache_efficient': True}
conditions = [
    {'label': 'healthy', 'group': 'healthy', 'x': 0, 'cfg': {**HEALTHY, **SIZE}},
    {'label': 'G1+G2+G3+C2+C1_c0.2', 'group': 'pd', 'x': 1, 'cfg': {**package('G1', 'G2', 'G3', 'C2', 'C1', c=0.2), **SIZE}},
]
