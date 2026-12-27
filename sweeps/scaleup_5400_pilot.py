# Timing pilot of sweeps/scaleup_5400.py: healthy and full PD, seed 1, 0.5 s, LFP on. Timing only (no analysis: every
# readout starts at 500 ms). Submit once per rank count with cluster/submit_sweep.py --tag _r32 / _r64.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scaleup_5400 import conditions as _full  # noqa: E402

duration = 500
seeds = [1]
outdir = 'sweeps/out/scaleup_5400_pilot'
conditions = [{**c, 'seeds': [1]} for c in _full[:2]]
