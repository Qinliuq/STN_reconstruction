"""Phase C additions on top of analyze.py (run that first: --out phaseC --seeds 1,2,3,4,5 --healthy-ppc E_healthy20 --pd ...).

1. Per-type entrainment vs P0: (state - P0) per seed, same depth, paired by input seed, for normalised beta and PPC per type
   (and population). z = mean / SE. Prediction tested: P1/P3 raise per-spike entrainment in BOTH types relative to P0.
2. Rate and ISI CV vs the held-out rat 6-OHDA STN units (results/heldout/H1/rat_features_recomputed.csv: 45 distinct
   units, urethane-anaesthetised, ~100 s trains). Rate and CV only (anaesthetised slow-wave recordings: no beta comparison).
   Model: per-cell rate and ISI CV over 0.5-3 s, cells pooled over the 5 seeds (CV only for cells with >= 3 spikes in the
   window; the trains are 2.5 s vs ~100 s, which limits CV); per type and all cells. Two-sided Mann-Whitney U (rank-sum)
   model vs rat; percentile of the model median within the rat distribution; fraction of model cells inside the rat range.
   Species and state differ (rat anaesthetised vs model without anaesthesia; model PV+/PV- rat-unlabelled): validation, not fit.
3. Stop rules: mean STN rate < 2 Hz; any cell type's mean rate outside the rat range (7.9-103.5 Hz); depolarisation-block
   proxy (spike data only, no Vm in sweep runs): cells that fired >= 5 spikes in 0.5-2 s and none in the last 1 s.
Outputs (results/pd_state_E/phaseC/): vs_P0.csv, rat_comparison.csv, stop_rules.csv
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
RUNS = os.path.join(ROOT, 'sweeps', 'out', 'pd_state_E')
OUT = os.path.join(HERE, sys.argv[1] if len(sys.argv) > 1 else 'phaseC')
SEEDS = [1, 2, 3, 4, 5]
RAT = pd.read_csv(os.path.join(ROOT, 'results', 'heldout', 'H1', 'rat_features_recomputed.csv'))
KEYS = ['norm_beta', 'norm_beta_PVP', 'norm_beta_PVN', 'ppc', 'ppc_PVP', 'ppc_PVN']


def cells(label, seed):
    f = os.path.join(RUNS, f'{label}_s{seed}', 'model_output_spikes.npz')
    if not os.path.exists(f):
        return None
    d = np.load(f)
    t0, t1 = float(d['t0']), float(d['t1'])
    rows = []
    for typ in ('PVP', 'PVN'):
        for g in d[f'gids_{typ}_pop']:
            s = np.sort(d['spkt'][(d['spkid'] == g) & (d['spkt'] >= t0)])
            isi = np.diff(s)
            early = ((s >= t0) & (s < 2000)).sum()
            late = (s >= t1 - 1000).sum()
            rows.append(dict(type=typ, rate=len(s) / ((t1 - t0) / 1000), cv=isi.std() / isi.mean() if len(s) >= 3 else np.nan,
                             silent=len(s) == 0, block_proxy=bool(early >= 5 and late == 0)))
    return pd.DataFrame(rows)


def main():
    per = pd.read_csv(os.path.join(OUT, 'per_seed.csv'))
    labels = [l for l in per.label.unique() if l.startswith('C_')]
    # 1. vs P0
    vs = []
    for lab in labels:
        st, dep = lab.split('_')[1], '_'.join(lab.split('_')[2:])
        base = f'C_P0_{dep}'
        if st == 'P0' or base not in labels:
            continue
        for k in KEYS:
            a = per[per.label == lab].set_index('seed')[k]
            b = per[per.label == base].set_index('seed')[k]
            s = [x for x in a.index if x in b.index and np.isfinite(a[x]) and np.isfinite(b[x])]
            d = np.array([a[x] - b[x] for x in s])
            se = d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else np.nan
            vs.append(dict(state=st, depth=dep, readout=k, n=len(d), p0=b[s].mean(), state_value=a[s].mean(), diff=d.mean(),
                           se=se, z=d.mean() / se if se and se > 0 else np.nan, rel_pct=100 * d.mean() / abs(b[s].mean())))
    pd.DataFrame(vs).to_csv(os.path.join(OUT, 'vs_P0.csv'), index=False, float_format='%.5g')
    # 2./3. rat comparison and stop rules
    rr, rc = RAT.rate_hz.values, RAT.cv.values
    lo, hi = rr.min(), rr.max()
    comp, stop = [], []
    for lab in ['E_healthy'] + labels:
        cs = [c for c in (cells(lab, s) for s in SEEDS) if c is not None]
        if not cs:
            continue
        C = pd.concat(cs)
        stop.append(dict(label=lab, mean_rate_all=C.rate.mean(), mean_rate_PVP=C[C.type == 'PVP'].rate.mean(),
                         mean_rate_PVN=C[C.type == 'PVN'].rate.mean(), silent_frac_PVP=C[C.type == 'PVP'].silent.mean(),
                         silent_frac_PVN=C[C.type == 'PVN'].silent.mean(), block_proxy_cells=int(C.block_proxy.sum()),
                         stop_mean_lt_2Hz=C.rate.mean() < 2,
                         stop_type_outside_rat_range=bool(any(not lo <= C[C.type == t].rate.mean() <= hi for t in ('PVP', 'PVN')))))
        for typ, M in (('all', C), ('PVP', C[C.type == 'PVP']), ('PVN', C[C.type == 'PVN'])):
            row = dict(label=lab, type=typ, n_cells=len(M))
            for k, ref in (('rate', rr), ('cv', rc)):
                v = M[k].dropna().values
                if len(v) < 3:
                    row.update({f'{k}_median': np.nan})
                    continue
                u = mannwhitneyu(v, ref, alternative='two-sided')
                row.update({f'{k}_n': len(v), f'{k}_median': np.median(v), f'{k}_q25': np.percentile(v, 25), f'{k}_q75': np.percentile(v, 75),
                            f'{k}_rat_percentile_of_median': 100 * (ref < np.median(v)).mean(), f'{k}_U': u.statistic, f'{k}_p': u.pvalue,
                            f'{k}_auc': u.statistic / (len(v) * len(ref))})
            row['frac_cells_in_rat_rate_range'] = float(((M.rate >= lo) & (M.rate <= hi)).mean())
            comp.append(row)
    pd.DataFrame(comp).to_csv(os.path.join(OUT, 'rat_comparison.csv'), index=False, float_format='%.4g')
    pd.DataFrame(stop).to_csv(os.path.join(OUT, 'stop_rules.csv'), index=False, float_format='%.4g')
    pd.set_option('display.width', 250)
    print(f'rat: n {len(rr)}, rate median {np.median(rr):.1f} [{np.percentile(rr, 25):.1f}, {np.percentile(rr, 75):.1f}], range {lo:.1f}-{hi:.1f}; '
          f'CV median {np.median(rc):.2f} [{np.percentile(rc, 25):.2f}, {np.percentile(rc, 75):.2f}]')
    print(pd.DataFrame(stop).round(3).to_string(index=False))
    cols = ['label', 'type', 'n_cells', 'rate_median', 'rate_rat_percentile_of_median', 'rate_p', 'rate_auc', 'cv_n', 'cv_median', 'cv_p', 'cv_auc',
            'frac_cells_in_rat_rate_range']
    print(pd.DataFrame(comp)[cols].round(4).to_string(index=False))
    if vs:
        V = pd.DataFrame(vs)
        print(V.pivot_table(index=['state', 'depth'], columns='readout', values='z').round(1).to_string())
        print(V.pivot_table(index=['state', 'depth'], columns='readout', values='rel_pct').round(0).to_string())


if __name__ == '__main__':
    main()
