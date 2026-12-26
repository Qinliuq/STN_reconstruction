# Volley jitter in the full PD state (results/burst_jitter): G1+G2+G3+C2+C1 (sweeps/pd_direction_common.package) with an
# independent Gaussian time jitter, SD sigma_j, on each copied spike of a cortical mother event (cfg.ctx_corr['jitter_ms']).
# 58 cells, 3 s, 5 seeds; sigma_j x c, and the matched healthy runs (F3b healthy, unchanged). Nothing else changed.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pd_direction_common import HEALTHY, package  # noqa: E402

duration = 3000
seeds = [1, 2, 3, 4, 5]
outdir = 'sweeps/out/burst_jitter'
SIGMAS, CS = (0, 2, 5, 10, 20), (0.2, 0.3)


def full(c, sj):
    return package('G1', 'G2', 'G3', 'C2', 'C1', c=c, extra={'ctx_corr': {'c': c, 'jitter_ms': float(sj)}})


conditions = [{'label': 'healthy', 'group': 'healthy', 'x': 0, 'cfg': HEALTHY}]
conditions += [{'label': f'c{c:g}_j{sj:g}', 'group': f'c = {c:g}', 'x': sj, 'cfg': full(c, sj)} for c in CS for sj in SIGMAS]
