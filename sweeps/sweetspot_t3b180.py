# Sweet-spot, T3b at 180 deg (the main T3b condition; results/sweetspot; settings sweeps/sweetspot_common.py).
# 3 seeds, 3 s, 603 cells, LFP proxy recorded (same contacts as sweeps/sweetspot_lfp.py).
# Cortical motor-territory beta at 180 deg to the GPe rate oscillation: cortex in phase with STN firing, GPe antiphase
# (Mallet et al. 2008, 2012). The 0 deg runs (sweeps/sweetspot_lfp.py, ..._T3b_lfp) are the anti-physiological control.
# Healthy cortex is unchanged at either phase, so:
#   - measured Pvalb: T3b-180 PD - healthy uses the healthy S2-LFP runs (N600_healthy_pvalb_T1_lfp, same seeds), not rerun;
#   - uniform PV+: no LFP runs existed, so healthy uniform and uniform T1 PD are run here with LFP, completing the
#     composition (Pvalb / uniform) x input topography (T1 / T3b-180) 2 x 2 with the LFP proxy in every cell.
# Order = priority (the sweep runs conditions in list order). Run with --jobs 2 (~4.8 GB per LFP run).
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sweetspot_common import cond, lfp_contacts  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/sweetspot'
LFP = lfp_contacts(rows=(('mid', 0.5), ('above', 2.0)))
conditions = [cond(600, 'PD', 'pvalb', 'T3b180', extra=LFP, tag='_lfp'),
              cond(600, 'healthy', 'uniform', 'T1', extra=LFP, tag='_lfp'),
              cond(600, 'PD', 'uniform', 'T3b180', extra=LFP, tag='_lfp'),
              cond(600, 'PD', 'uniform', 'T1', extra=LFP, tag='_lfp')]
