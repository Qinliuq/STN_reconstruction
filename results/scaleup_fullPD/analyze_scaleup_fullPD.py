"""Scale-up in the FULL PD state (G1+G2+G3+C2+C1, c = 0.2, T3b 180 deg): 58 / 603 / 1206 cells.

Runs (sweeps/scaleup_fullPD.py, sweeps/out/scaleup_fullPD): N1200_PD_full_s1-3 (1206 cells, skew-normal PV+, no LFP)
and hcheck_N1200_healthy_s1-3 (healthy, the exact cfg of the reduced-state scale-up, sweeps/scaleup.py).
Reproduction check: each healthy rerun is analysed with results/scaleup/analyze_scaleup.analyse_run and compared, key
by key at full precision, with the cached readouts of the original run (results/scaleup/per_run/N1200_healthy_s*.json).
Readouts (all sizes, one definition: results/pd_direction/analyze_direction.readouts, t >= 500 ms): rate, norm_beta,
sync, cv, burst fraction (bursts), beta_frac, ppc (the seven of results/scaleup/directions.csv) plus burst rate.
  58  : results/pd_direction/per_seed.csv, package G1+G2+G3+C2+C1_c0.2 vs healthy, step 1, seeds 1-5 (skew-normal PV+)
  603 : results/sweetspot_fullPD/per_seed.csv, F-P (measured Pvalb), full PD vs healthy, seeds 1-3
  1206: this folder's runs, seeds 1-3 (skew-normal PV+)
Directions (PD vs matched healthy, per seed): seeds up / n. The reduced-state expected sign (results/scaleup) is shown
for reference: rate +, norm_beta +, sync +, CV -, bursts +, beta_frac +; PPC PD only.

Usage: python results/scaleup_fullPD/analyze_scaleup_fullPD.py
Outputs (this folder): hcheck.md, per_run.csv, directions.csv, summary_tables.md, fig1_directions.png
"""
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for p in ('src', 'results/pd_direction', 'results/scaleup'):
    sys.path.insert(0, os.path.join(ROOT, p))
import analyze_direction as D  # noqa: E402
import analyze_scaleup as SU  # noqa: E402

RUNS = os.path.join(ROOT, 'sweeps', 'out', 'scaleup_fullPD')
CACHE = os.path.join(HERE, 'per_run')
FEATS = ['rate', 'norm_beta', 'sync', 'cv', 'burst_frac', 'burst_rate', 'beta_frac', 'ppc']
EXPECT_RED = {'rate': 1, 'norm_beta': 1, 'sync': 1, 'cv': -1, 'burst_frac': 1, 'burst_rate': None, 'beta_frac': 1,
              'ppc': None}
LABEL = {'rate': 'rate (Hz)', 'norm_beta': 'normalised beta', 'sync': 'synchrony', 'cv': 'CV',
         'burst_frac': 'burst fraction', 'burst_rate': 'burst rate (/s/cell)', 'beta_frac': 'beta fraction',
         'ppc': 'PPC'}


def md(df):
    def f(v):
        if isinstance(v, (float, np.floating)):
            return 'nan' if not np.isfinite(v) else f'{v:.4g}'
        return str(v)
    cols = list(df.columns)
    return '\n'.join(['| ' + ' | '.join(map(str, cols)) + ' |', '|' + '---|' * len(cols)] +
                     ['| ' + ' | '.join(f(r[c]) for c in cols) + ' |' for _, r in df.iterrows()])


def done(p):
    return os.path.exists(os.path.join(p, 'model_output_metrics.json'))


def hcheck():
    rows = []
    for s in (1, 2, 3):
        p = os.path.join(RUNS, f'hcheck_N1200_healthy_s{s}')
        if not done(p):
            continue
        new, _ = SU.analyse_run(p)
        old = json.load(open(os.path.join(ROOT, 'results', 'scaleup', 'per_run', f'N1200_healthy_s{s}.json')))['out']
        keys = [k for k in old if isinstance(old[k], (int, float)) and not (isinstance(old[k], float) and np.isnan(old[k]))]
        diff = [k for k in keys if not np.isclose(new.get(k, np.nan), old[k], rtol=0, atol=0)]
        rows.append(dict(seed=s, keys_compared=len(keys), keys_different=len(diff), different=', '.join(diff),
                         rate_old=old['rate'], rate_new=new['rate'], status='identical' if not diff else 'DIFFERENT'))
    return pd.DataFrame(rows)


def readouts(lab, s, ref_lab=None):
    p = os.path.join(RUNS, f'{lab}_s{s}')
    if not done(p):
        return None
    os.makedirs(CACHE, exist_ok=True)
    cf = os.path.join(CACHE, f'{lab}_s{s}.json')
    if os.path.exists(cf) and os.path.getmtime(cf) > os.path.getmtime(os.path.join(p, 'model_output_metrics.json')):
        c = json.load(open(cf))
        v = c.get('ppc') if isinstance(c, dict) else None
        # a healthy run cached before its PD reference existed has no PPC: recompute once the reference is there
        stale = ref_lab and not np.isfinite(v if v is not None else np.nan) and done(os.path.join(RUNS, f'{ref_lab}_s{s}'))
        if not stale:
            return c
    print('analysing', lab, s, flush=True)
    d = dict(np.load(os.path.join(p, 'model_output_spikes.npz'), allow_pickle=True))
    m = json.load(open(os.path.join(p, 'model_output_metrics.json')))
    ref = None
    if ref_lab:
        rp = os.path.join(RUNS, f'{ref_lab}_s{s}')
        ref = dict(np.load(os.path.join(rp, 'model_output_spikes.npz'), allow_pickle=True)) if done(rp) else None
    r = {k: (float(v) if isinstance(v, (int, float, np.floating, np.integer)) else v) for k, v in D.readouts(d, m, ref).items()}
    json.dump(r, open(cf, 'w'), default=float)
    return r


def table():
    rows = []
    pdd = pd.read_csv(os.path.join(ROOT, 'results', 'pd_direction', 'per_seed.csv'))
    st = pdd[pdd.step.astype(str) == '1']
    for role, lab in (('healthy', 'healthy'), ('PD', 'G1+G2+G3+C2+C1_c0.2')):
        for _, r in st[st.label == lab].iterrows():
            rows.append(dict(N=58, state=role, seed=int(r.seed), placement='skew-normal', **{f: r[f] for f in FEATS}))
    sw = pd.read_csv(os.path.join(ROOT, 'results', 'sweetspot_fullPD', 'per_seed.csv'))
    sw = sw[(sw.condition.str.startswith('F-P (')) & (sw.era == 'full PD')]
    for _, r in sw.iterrows():
        rows.append(dict(N=603, state=r.role, seed=int(r.seed), placement='measured Pvalb', **{f: r[f] for f in FEATS}))
    for s in (1, 2, 3):
        for role, lab, ref in (('healthy', 'hcheck_N1200_healthy', 'N1200_PD_full'), ('PD', 'N1200_PD_full', None)):
            r = readouts(lab, s, ref)
            if r is not None:
                rows.append(dict(N=1206, state=role, seed=s, placement='skew-normal', silent=r['silent'],
                                 below1=r['below1'], **{f: r[f] for f in FEATS}))
    return pd.DataFrame(rows)


def directions(R):
    out = []
    for n in (58, 603, 1206):
        H, P = R[(R.N == n) & (R.state == 'healthy')].set_index('seed'), R[(R.N == n) & (R.state == 'PD')].set_index('seed')
        ss = sorted(set(H.index) & set(P.index))
        for f in FEATS:
            if not ss:
                continue
            d = P.loc[ss, f] - H.loc[ss, f]
            e = EXPECT_RED[f]
            out.append(dict(N=n, feature=f, reduced_expected={1: '+', -1: '-', None: 'n/a'}[e], healthy=H.loc[ss, f].mean(),
                            pd=P.loc[ss, f].mean(), ratio=(P.loc[ss, f] / H.loc[ss, f]).mean() if f != 'ppc' else np.nan,
                            n=len(ss), seeds_up=int((d > 0).sum()),
                            matches_reduced_expected=(None if e is None else bool(np.sign(d.mean()) == e))))
    return pd.DataFrame(out)


def figure(Dr):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    red = pd.read_csv(os.path.join(ROOT, 'results', 'scaleup', 'directions.csv')).rename(columns={'feature': 'f'})
    red['f'] = red.f.replace({'bursts': 'burst_frac'})
    sizes = [n for n in (58, 603, 1206) if len(Dr[Dr.N == n])]
    fig, ax = plt.subplots(figsize=(3.0 * len(sizes) + 2.6, 0.75 * len(FEATS) + 1.4))
    M = np.full((len(FEATS), len(sizes)), np.nan)
    for j, n in enumerate(sizes):
        for i, f in enumerate(FEATS):
            r = Dr[(Dr.N == n) & (Dr.feature == f)]
            if not len(r):
                continue
            r = r.iloc[0]
            M[i, j] = r.seeds_up / r.n
            txt = f'{r.seeds_up}/{r.n} up\n{r.healthy:.3g} -> {r.pd:.3g}'
            rr = red[(red.N == {603: 600, 1206: 1200}.get(n, n)) & (red.f == f)]
            ax.text(j, i + 0.08, txt, ha='center', va='bottom' if len(rr) else 'center', fontsize=7)
            if len(rr):  # reduced state, drawn faintly
                ax.text(j, i + 0.12, f'reduced: {rr.iloc[0].healthy:.3g} -> {rr.iloc[0].pd:.3g}', ha='center', va='top',
                        fontsize=7, color='0.45', style='italic')
    ax.imshow(M, cmap='RdBu_r', vmin=-0.2, vmax=1.2, aspect='auto', alpha=0.55)
    ax.set_xticks(range(len(sizes)))
    ax.set_xticklabels([f'N = {n}' for n in sizes])
    ax.set_yticks(range(len(FEATS)))
    ax.set_yticklabels([LABEL[f] for f in FEATS])
    ax.set_title('Full PD vs healthy: seeds up (colour), seed means healthy -> PD;\n'
                 'grey text = reduced state (results/scaleup); 603 = measured Pvalb, 58 / 1206 = skew-normal PV+',
                 fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig1_directions.png'), dpi=150)
    plt.close(fig)


def main():
    H = hcheck()
    open(os.path.join(HERE, 'hcheck.md'), 'w').write(
        '# 1206-cell healthy reproduction check\n\n' + (md(H) if len(H) else 'no reruns yet') + '\n')
    R = table()
    R.to_csv(os.path.join(HERE, 'per_run.csv'), index=False, float_format='%.6g')
    Dr = directions(R)
    Dr.to_csv(os.path.join(HERE, 'directions.csv'), index=False, float_format='%.5g')
    L = ['# Scale-up, full PD state: tables (analyze_scaleup_fullPD.py)', '', '## Healthy reproduction check (1206)', '',
         md(H) if len(H) else 'no reruns yet', '']
    fails = R[(R.get('silent', 0) > 0) | (R.get('below1', 0) > 0)] if 'silent' in R else R.iloc[:0]
    L += ['## 1206 runs with a silent cell or a cell < 1 Hz', '', md(fails) if len(fails) else 'none', '']
    rows = []
    for f in FEATS:
        row = {'readout': LABEL[f], 'reduced expected': EXPECT_RED[f] and {1: 'up', -1: 'down'}[EXPECT_RED[f]] or 'n/a'}
        for n in (58, 603, 1206):
            r = Dr[(Dr.N == n) & (Dr.feature == f)]
            row[f'N = {n}'] = (f'{r.iloc[0].seeds_up}/{r.iloc[0].n} up ({r.iloc[0].healthy:.3g} -> {r.iloc[0].pd:.3g})'
                               if len(r) else '')
        rows.append(row)
    L += ['## Full PD vs healthy across N (seeds up; healthy -> PD, seed means)', '', md(pd.DataFrame(rows)), '']
    open(os.path.join(HERE, 'summary_tables.md'), 'w').write('\n'.join(L) + '\n')
    if len(Dr):
        figure(Dr)
    print('\n'.join(L))


if __name__ == '__main__':
    main()
