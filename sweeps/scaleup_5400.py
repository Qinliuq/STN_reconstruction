# One whole mouse STN, 5400 cells (Sturrock 1991), MPI (results/scaleup_5400; launch with cluster/submit_sweep.py).
# Conditions are those of the 603-cell full-PD sweet spot (sweeps/sweetspot_fullPD.py: H-P, F-P, F-PT1) with only
# pop_order changed: pop_order 5400 with the measured Pvalb placement = 5400 cells (1080 PV+, 4320 PV-).
# Per-cell inputs, unitary conductances, STN-STN in-degree (cfg.stn_stn_ref_cells), assemblies of 31 cells, sheet and
# LFP contacts (0.1 spacing, two rows) as there. Nothing retuned. Metrics are computed after the MPI job, on one core.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sweetspot_common import cond  # noqa: E402
from sweetspot_fullPD import C, LFP, full  # noqa: E402

N = 5400
BIG = {'pop_order': N, 'metrics_in_run': False}
healthy = {**cond(600, 'healthy', 'pvalb', 'T1', extra=LFP)['cfg'], **BIG}
fp = {**full('pvalb', extra=LFP), **BIG}
fpt1 = {**full('pvalb', beta=False, extra=LFP), **BIG}

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/scaleup_5400'
conditions = [{'label': 'N5400_healthy_pvalb_T1_lfp', 'group': 'healthy', 'x': N, 'cfg': healthy},
              C('N5400_PD_pvalb_T3b_p180_full_lfp', fp),
              C('N5400_PD_pvalb_T1_full_lfp', fpt1, s=[1])]
