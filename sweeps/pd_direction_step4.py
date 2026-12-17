# PD direction, step 4: closed loop. STN -> GPe feedback on top of healthy and of the passing package
# G1+G2+G3+C2+C1 (c = 0.2); 58 cells, 3 s, seeds 1-3. Feedback (src/gpe_openloop.py, fb_*): every GP-TI train's rate is
# its state rate + 0.5 Hz/Hz x (delayed STN population rate - 13.05 Hz), low-pass 20 ms, delay cfg.gpe_feedback_delay
# (5 ms). Gain = the v3 closed-loop default (src/gpe_feedback_v3.py); reference = the open-loop healthy STN mean rate
# (step 1), so the healthy GPe keeps 33.7 Hz on average. Not tuned.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pd_direction_common import HEALTHY, package  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/pd_direction'
FB = {'fb_gain': 0.5, 'fb_ref_hz': 13.05, 'fb_tau_s': 0.020}


def with_fb(cfg):
    return {**cfg, 'gpe_params': {**cfg.get('gpe_params', {}), **FB}}


conditions = [
    {'label': 'healthy_cl', 'group': 'healthy', 'x': 0, 'cfg': with_fb(HEALTHY)},
    {'label': 'G1+G2+G3+C2+C1_c0.2_cl', 'group': 'pd', 'x': 1, 'cfg': with_fb(package('G1', 'G2', 'G3', 'C2', 'C1', c=0.2))},
]
