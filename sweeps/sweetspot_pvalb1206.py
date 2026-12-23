# Sweet-spot: measured Pvalb placement at 1206 cells (S2 at the larger size), PD + healthy, 3 seeds, no LFP.
# Checks whether the S2 maximum (0.50 at 603 cells) holds at 1206. Run with --jobs 2.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sweetspot_common import cond  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/sweetspot'
conditions = [cond(1200, 'healthy', 'pvalb', 'T1'), cond(1200, 'PD', 'pvalb', 'T1')]
