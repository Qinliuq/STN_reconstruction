# PD direction, step 3b: the minimal set suggested by the leave-one-out (step 3): G1 + C1 correlation only (no cortical
# beta, none of the measured synaptic changes), and G1 + full C1; c = 0.2, 58 cells, 3 s, 5 seeds; healthy from step 1.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pd_direction_common import package  # noqa: E402

duration = 3000
seeds = [1, 2, 3, 4, 5]
outdir = 'sweeps/out/pd_direction'
conditions = [
    {'label': 'G1+C1corr_c0.2', 'group': 'minimal', 'x': 0, 'cfg': package('G1', 'C1', c=0.2, c1_beta=False)},
    {'label': 'G1+C1_c0.2', 'group': 'minimal', 'x': 1, 'cfg': package('G1', 'C1', c=0.2)},
]
