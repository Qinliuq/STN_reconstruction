"""Compare two runs at full precision (serial vs MPI): python cluster/compare_runs.py <run dir A> <run dir B>"""
import os
import sys

import numpy as np

A, B = sys.argv[1:3]
a, b = (dict(np.load(os.path.join(p, 'model_output_spikes.npz'))) for p in (A, B))
sa, sb = (np.array(sorted(zip(d['spkt'], d['spkid']))) for d in (a, b))  # serial runs save spikes in firing order
same = sa.shape == sb.shape and np.array_equal(sa, sb)
print(f"spikes: {'identical' if same else 'DIFFERENT'} ({len(sa)} vs {len(sb)})")
if not same:
    n = min(len(sa), len(sb))
    k = np.flatnonzero((sa[:n] != sb[:n]).any(1))
    print(f'  first difference at {sa[k[0], 0]:.3f} ms' if len(k) else '  one run has extra spikes at the end')
eq = lambda x, y: x.shape == y.shape and np.array_equal(x, y, equal_nan=x.dtype.kind == 'f')
bad = [k for k in sorted(set(a) | set(b)) if k not in ('spkt', 'spkid') and not (k in a and k in b and eq(a[k], b[k]))]
print('other saved arrays that differ:', ', '.join(bad) or 'none')
lfp = [os.path.join(p, 'model_output_lfp.npz') for p in (A, B)]
if all(map(os.path.exists, lfp)):
    x, y = (np.load(f)['lfp'] for f in lfp)
    print(f'LFP: max |difference| {np.abs(x - y).max():.2g} mV, max |LFP| {np.abs(x).max():.2g} mV')
sys.exit(0 if same and not bad else 1)
