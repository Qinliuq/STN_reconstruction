# Confirmation of the picked volley-jitter package (results/burst_jitter/pick.json, written by analyze_sweep.py) at 603 cells:
# F-P of sweeps/sweetspot_fullPD.py (measured Pvalb, T3b 180 deg, LFP) with the picked c and sigma_j; 3 s, seeds 1-3.
# Healthy = the existing N600_healthy_pvalb_T1_lfp runs (unchanged). Run with --jobs 2 (~5 GB per LFP run).
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from pd_direction_common import package  # noqa: E402
from sweetspot_common import PLACEMENT, lfp_contacts, sized  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/sweetspot'
picked = json.load(open(os.path.join(HERE, '..', 'results', 'burst_jitter', 'pick.json')))['picked']
if not picked:
    raise SystemExit('no package was picked (results/burst_jitter/pick.json)')
c, sj = (float(v) for v in re.fullmatch(r'c([\d.]+)_j([\d.]+)', picked).groups())
cfg = {**sized(package('G1', 'G2', 'G3', 'C2', 'C1', c=c, extra={'ctx_corr': {'c': c, 'jitter_ms': sj}}), 600),
       'stn_stn_ref_cells': 58, 'cache_efficient': True, **PLACEMENT['pvalb'],
       **lfp_contacts(rows=(('mid', 0.5), ('above', 2.0)))}
conditions = [{'label': 'N600_PD_pvalb_T3b_p180_full_jitter_lfp', 'group': 'parkinsonian', 'x': 600, 'cfg': cfg}]
