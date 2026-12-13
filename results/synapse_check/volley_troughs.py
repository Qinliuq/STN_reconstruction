"""Somatic Vm troughs and T-type de-inactivation during the largest GPe volleys (recording reruns from record_run.py).

Per cell: summed GPe conductance g(t) (arrivals x per-arrival weight, GABA Exp2Syn kernel 2/8 ms, peak-normalised, 1 ms)
as in analyze_F2.py. Largest volleys = local maxima of g (>= 25 ms apart) above the cell's 99th percentile, from 0.5 s;
the 10 largest per cell are kept. Per volley: somatic Vm minimum in [peak - 10, peak + 25] ms, T availability s (CaT 's')
maximum in [peak, peak + 40] ms, and whether >= 3 spikes fall within 30 ms after the Vm minimum (rebound-like).
Control: the same windows at 200 random times per cell (shows the spike after-hyperpolarisation baseline).
Also per cell: whole-run 1st percentile of Vm, maximum s, and the longest time continuously below -65 mV.

    python results/synapse_check/volley_troughs.py
"""
import os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'gpe_openloop_F2'))
sys.argv = sys.argv[:1] + ['F2c']
from analyze_F2 import kernel  # noqa: E402

RUNS = {'healthy': ('run_H_s1', 'sweeps/out/gpe_F2c/F2c_healthy_s1'), 'PD sustained': ('run_PD_s1', 'sweeps/out/gpe_F2c/F2c_PD_sustained_s1')}
T0, TOPN = 500.0, 10


def longest_below(v, thr, dt):
    b = np.concatenate([[0], (v < thr).astype(int), [0]])
    d = np.diff(b)
    s, e = np.where(d == 1)[0], np.where(d == -1)[0]
    return float((e - s).max() * dt) if len(s) else 0.0


rng = np.random.default_rng(0)
cells, vol = [], []
for state, (rd, orig) in RUNS.items():
    tr = np.load(os.path.join(HERE, rd, 'traces.npz'))
    d = np.load(os.path.join(HERE, rd, 'model_output_spikes.npz'), allow_pickle=True)
    o = np.load(os.path.join(orig, 'model_output_spikes.npz'), allow_pickle=True)
    same = len(d['spkt']) == len(o['spkt']) and np.allclose(np.sort(d['spkt']), np.sort(o['spkt']))
    print(f'{state}: spikes identical to the original run: {same} ({len(d["spkt"])} vs {len(o["spkt"])})')
    gids = [int(g) for g in d['gids_PVP_pop']] + [int(g) for g in d['gids_PVN_pop']]
    row = {int(g): i for i, g in enumerate(tr['gids'])}
    dtv = float(tr['dt_ms'])
    cnt, w, dtg = d['gpe_arrival_counts'].astype(float), d['gpe_weight_cell_nS'], float(d['gpe_dt_ms'])
    k = kernel(dtg)
    for c, gid in enumerate(gids):
        typ = 'PV+' if c < len(d['gids_PVP_pop']) else 'PV-'
        V, S = tr['V_soma'][row[gid]], tr['s_CaT_soma'][row[gid]]
        Vd = tr['V_dend_distal'][row[gid]]
        sp = np.sort(d['spkt'][d['spkid'] == gid])
        g = np.convolve(cnt[c] * w[c], k)[:cnt.shape[1]]
        tg = np.arange(len(g)) * dtg
        m = tg >= T0
        thr = np.percentile(g[m], 99)
        pk = np.where((g[1:-1] > g[:-2]) & (g[1:-1] >= g[2:]) & (g[1:-1] > thr) & m[1:-1])[0] + 1
        pk = pk[np.argsort(-g[pk])]
        keep = []
        for p in pk:
            if all(abs(tg[p] - tg[q]) >= 25 for q in keep):
                keep.append(p)
            if len(keep) == TOPN:
                break
        iv = lambda t: int(round(t / dtv))
        def win(tc, kind):
            a, b = iv(tc - 10), iv(tc + 25)
            if a < 0 or b > len(V):
                return None
            j = a + int(np.argmin(V[a:b]))
            tmin = j * dtv
            return dict(state=state, type=typ, gid=gid, kind=kind, g_peak=float(np.interp(tc, tg, g)),
                        v_min=float(V[j]), vd_min=float(Vd[a:b].min()), s_max=float(S[iv(tc):iv(tc + 40)].max()),
                        spikes_30ms_after_min=int(((sp > tmin) & (sp <= tmin + 30)).sum()))
        for p in keep:
            r = win(tg[p], 'volley')
            if r: vol.append(r)
        for tc in rng.uniform(T0 + 20, len(V) * dtv - 50, 200):
            r = win(tc, 'random')
            if r: vol.append(r)
        mv = np.arange(len(V)) * dtv >= T0
        cells.append(dict(state=state, type=typ, gid=gid, g_mean=float(g[m].mean()), g_p99=float(thr),
                          v_p1=float(np.percentile(V[mv], 1)), v_min=float(V[mv].min()), s_max=float(S[mv].max()),
                          s_mean=float(S[mv].mean()), longest_below_m65_ms=longest_below(V[mv], -65, dtv),
                          longest_below_m70_ms=longest_below(V[mv], -70, dtv), vd_min=float(Vd[mv].min())))

C, Vo = pd.DataFrame(cells), pd.DataFrame(vol)
C.to_csv(os.path.join(HERE, 'cells.csv'), index=False, float_format='%.4g')
Vo.to_csv(os.path.join(HERE, 'volleys.csv'), index=False, float_format='%.4g')
pd.set_option('display.width', 220)
q = lambda x: f'{np.median(x):.3g} [{np.percentile(x, 10):.3g}, {np.percentile(x, 90):.3g}]'
print('\nper volley (median [10th, 90th percentile] over the 10 largest volleys of every cell) vs random windows:')
print(Vo.groupby(['state', 'type', 'kind']).agg(n=('v_min', 'size'), g_peak=('g_peak', q), v_min=('v_min', q), vd_min=('vd_min', q),
      s_max=('s_max', q), frac_3spk_30ms=('spikes_30ms_after_min', lambda x: f'{(x >= 3).mean():.3f}')).to_string())
print('\nper cell, whole run from 0.5 s (median [10th, 90th] over cells):')
print(C.groupby(['state', 'type']).agg(n=('gid', 'size'), v_p1=('v_p1', q), v_min=('v_min', q), s_max=('s_max', q), s_mean=('s_mean', q),
      below_m65_ms=('longest_below_m65_ms', q), below_m70_ms=('longest_below_m70_ms', q)).to_string())
