# Sweet-spot S1 at 1206 cells, exact (skew-normal PV+, T1, no LFP): re-simulates the seeded scale-up runs to recover
# spike trains and replaces the profile approximation (results/sweetspot). Run after sweeps/sweetspot_lfp.py; --jobs 2
# (memory).
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sweetspot_common import cond  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/sweetspot'
conditions = [cond(1200, 'healthy', 'skew', 'T1'), cond(1200, 'PD', 'skew', 'T1')]
