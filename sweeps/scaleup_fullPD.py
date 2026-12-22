# Scale-up in the FULL PD state (results/scaleup_fullPD): full PD = G1+G2+G3+C2+C1 at c = 0.2, T3b 180 deg (built as
# sweeps/sweetspot_fullPD.full), 1206 cells, 3 s, seeds 1-3, no LFP. PV+ placement = the F3b default (skew-normal
# 'gradient'), the placement of the existing reduced-state 1206 runs (sweeps/scaleup.py), so that their healthy runs can
# be reused. Healthy reuse is checked by rerunning healthy seed 1 (label hcheck_N1200_healthy, the exact cfg of
# sweeps/scaleup.py) and comparing its readouts at full precision with results/scaleup/per_run/N1200_healthy_s1.json
# (the original run folders are no longer on disk). Nothing retuned.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scaleup_common import HEALTHY, sized  # noqa: E402
from sweetspot_fullPD import C, full  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/scaleup_fullPD'
pd1200 = full('skew')
pd1200['pop_order'] = 1200  # 1206 cells (scaleup_common.POP_ORDER)
conditions = [{'label': 'hcheck_N1200_healthy', 'group': 'healthy', 'x': 1200, 'cfg': sized(HEALTHY, 1200), 'seeds': [1]},
              C('N1200_PD_full', pd1200)]
