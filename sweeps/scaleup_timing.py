# Scale-up step 1: wall time of one 1 s healthy run at 58 and ~600 cells (seed 1)
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scaleup_common import HEALTHY, sized  # noqa: E402

duration = 1000
seeds = [1]
outdir = 'sweeps/out/scaleup_timing'
conditions = [{'label': f'N{n}_healthy', 'group': 'healthy', 'x': n, 'cfg': sized(HEALTHY, n)} for n in (58, 600)]
