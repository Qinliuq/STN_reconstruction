# A1: 14-intervention survey at 58 cells, 3 s, seeds 1-5, full PD state, measured Pvalb (results/interventions_fullPD).
# Untreated full PD and healthy (F3b healthy, measured Pvalb) at 58 cells on the same seeds; each intervention is scored
# against the untreated run of the same seed. Settings: sweeps/interventions_fullPD_common.py.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from interventions_fullPD_common import BLOCKS, C, full  # noqa: E402
from sweetspot_common import cond  # noqa: E402


def full58(extra=None):
    c = full('pvalb', extra=extra)
    c['pop_order'] = 60  # 58 cells (scaleup_common.POP_ORDER)
    return c


duration = 3000
seeds = [1, 2, 3, 4, 5]
outdir = 'sweeps/out/interventions_fullPD'
conditions = [cond(58, 'healthy', 'pvalb', 'T1'), C('N58_PD_pvalb_full', full58())]
conditions += [C(f'N58_PD_pvalb_full_{k}', full58({'channel_block': v})) for k, v in BLOCKS.items()]
