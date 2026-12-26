"""Why volley jitter does not lower the burst fraction (same runs as analyze_sweep.py; results/burst_jitter/why.csv).
burst_hz / single_hz: spikes per s per cell inside / outside detected bursts. isi10, isi20: share of ISIs < 10 / < 20 ms
(no burst detector). burst_phase_r: vector strength of burst onsets on the imposed GPe beta phase (all onsets pooled)."""
import os
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_sweep as S
D, NM = S.D, S.D.NM
rows = []
for lab in ['healthy'] + [f'c{c:g}_j{j:g}' for c in S.CS for j in S.SIGMAS]:
    for s in S.SEEDS:
        d, _ = D.load('burst_jitter', lab, s)
        t0, T = float(d['t0']), (float(d['t1']) - float(d['t0'])) / 1000
        g = np.r_[d['gids_PVP_pop'], d['gids_PVN_pop']]
        nb = n = 0
        isi, on = [], []
        for k in g:
            sp = np.sort(d['spkt'][d['spkid'] == k])
            B = [b for b in NM.find_bursts(sp) if b[0] >= t0]
            nb += sum(map(len, B)); on += [b[0] for b in B]
            sp = sp[sp >= t0]; n += len(sp); isi.append(np.diff(sp))
        isi = np.concatenate(isi)
        r = dict(label=lab, seed=s, rate=n / T / len(g), burst_hz=nb / T / len(g), single_hz=(n - nb) / T / len(g),
                 isi10=(isi < 10).mean(), isi20=(isi < 20).mean())
        if lab != 'healthy':
            i = np.minimum((np.array(on) / float(d['gpe_dt_ms'])).astype(int), len(d['gpe_beta_phase']) - 1)
            ph = np.asarray(d['gpe_beta_phase'])[i]
            r['burst_phase_r'] = abs(np.exp(1j * ph).mean())
        rows.append(r)
R = pd.DataFrame(rows)
R.to_csv(os.path.join(S.HERE, 'why.csv'), index=False, float_format='%.5g')
print(R.groupby('label', sort=False).mean().drop(columns='seed').round(3).to_string())
