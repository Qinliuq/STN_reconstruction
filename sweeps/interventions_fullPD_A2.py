# Part A2 of results/interventions_fullPD: key interventions at 603 cells, 3 s, 3 seeds, full PD state (as
# sweeps/sweetspot_fullPD.full, measured Pvalb, T3b at 180 deg), LFP recorded with the sweet-spot contacts.
# HCN x0.5 and Kv3.1 x1.3, plus the two interventions that A1 (58 cells) showed to bring rate and bursting furthest
# toward healthy (results/interventions_fullPD/A2_pick.txt: kv31x1.5 and cat0.9_kv31x1.3, mean gap closed 0.59 and 0.58,
# no failed runs). Untreated full PD and healthy at 603 are the existing sweet-spot runs with the same contacts and seeds
# (sweeps/out/sweetspot: N600_PD_pvalb_T3b_p180_full_lfp, N600_healthy_pvalb_T1_lfp). Nothing retuned.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from interventions_fullPD_common import BLOCKS, C, full  # noqa: E402
from sweetspot_fullPD import LFP  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/interventions_fullPD'
A2 = ['hcn0.5', 'kv31x1.3', 'kv31x1.5', 'cat0.9_kv31x1.3']
conditions = [C(f'N600_PD_pvalb_full_lfp_{k}', full('pvalb', extra={**LFP, 'channel_block': BLOCKS[k]})) for k in A2]
