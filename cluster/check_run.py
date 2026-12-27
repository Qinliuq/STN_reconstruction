"""Silent cells and cells below 1 Hz (t >= t0) of a run -> <run dir>/cell_check.json. Any such cell fails the run."""
import json
import os
import sys

import numpy as np

run = sys.argv[1]
d = np.load(os.path.join(run, 'model_output_spikes.npz'))
gids = np.concatenate([d['gids_PVP_pop'], d['gids_PVN_pop']])
n = np.bincount(d['spkid'][d['spkt'] >= d['t0']], minlength=gids.max() + 1)[gids]
rate = n / (float(d['t1'] - d['t0']) / 1000)
low = gids[rate < 1]
out = dict(cells=len(gids), silent=int((n == 0).sum()), below_1hz=len(low), gids=low.tolist(), min_hz=float(rate.min()),
           status='FAIL' if len(low) else 'ok')
json.dump(out, open(os.path.join(run, 'cell_check.json'), 'w'), indent=1)
print(run, out)
