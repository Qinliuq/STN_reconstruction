# Sweet-spot test, S1-S4 in one pool, in priority order (settings: sweeps/sweetspot_common.py). 3 seeds, 3 s.
# S1  N600 / N1200, skew placement, T1: the scale-up runs re-simulated to recover spike trains (seeded, bit-identical
#     to sweeps/out/scaleup; checked on N58_PD_s1). No new model condition.
# S2  N600, measured Pvalb placement, T1           S3  N600, uniform PV+, T1
# S4  N600, Pvalb placement, T3 topography         S4u N600, uniform PV+, T3 topography (if time; last in the queue)
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sweetspot_common import cond  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/sweetspot'
conditions = []
# S4/S4u (T3) were stopped on 2026-12-14 (silent ventral cells; T3 conflated motor-cortex projection with total
# excitation) and are not interpreted; their partial runs are in sweeps/out/sweetspot_T3_stopped. Replaced by T3b and
# the 1206-cell S1 runs in sweeps/sweetspot_lfp.py.
for n, pl, tp in [(600, 'skew', 'T1'), (600, 'pvalb', 'T1'), (600, 'uniform', 'T1')]:
    conditions += [cond(n, 'healthy', pl, tp), cond(n, 'PD', pl, tp)]
