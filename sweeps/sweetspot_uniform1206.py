# Sweet-spot uniform-PV+ control at 1206 cells (results/sweetspot): divides the geometry out of the measured-Pvalb
# 1206-cell hump (sweeps/sweetspot_pvalb1206.py). Same network seeds as every earlier run (loc 1, conn 4), T1,
# PD + healthy, 3 input seeds, no LFP. Run with --jobs 2.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sweetspot_common import cond  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/sweetspot'
conditions = [cond(1200, 'healthy', 'uniform', 'T1'),
              cond(1200, 'PD', 'uniform', 'T1')]
