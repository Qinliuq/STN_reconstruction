"""Configuration F2 analysis (on top of results/gpe_openloop/analyze_F.py helpers; paired per-spike separation comes
from results/pd_state_E/analyze.py, run per healthy/PD pair, see run_analysis.sh).

  healthy  F2 healthy (each convergence N) vs F_healthy per seed, by type (F's 10 % rule reported)
  ratio    PD/healthy STN rate by type, PD paired with the healthy run of the same N and seed; Mallet 2008a: 2.0-2.5
  rat      rate and ISI CV vs the 45 held-out rat units (Mann-Whitney)
  volley   per-cell summed GPe conductance g(t) = sum of arrivals x unitary weight convolved with the GABA Exp2Syn
           kernel (tau1 2 ms, tau2 8 ms, peak-normalised, so the weight is the peak conductance), 1 ms steps, from t0.
           Per cell: mean, SD, 99th percentile (peak volley size), and the 99th percentile / mean.
  pauses   ISI > max(2 x the cell's median ISI, 50 ms); rate per cell (/s)
  rebound  a pause followed by >= 3 spikes within 30 ms of the spike that ends it, with the first ISI after the pause
           < 0.5 x the cell's median ISI; rate per cell (/s) and fraction of pauses followed by a rebound
           (pause and rebound definitions are this analysis's, not data)
  phase    STN spike phase re the GP-TI rate peak inside beta (Mallet 2008b: 207 deg)
Paired statistics: per-seed mean over cells of each type, then z = mean(PD - H) / SE over seeds.
Usage: python results/gpe_openloop_F2/analyze_F2.py [F2|F2c]   (F2c: recalibrated healthy, outputs in main_F2c/;
healthy rates are then also compared with Mallet's control STN rates 13.8-14.6 Hz, and F / unretuned F2 are listed)
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'results', 'gpe_openloop'))
import analyze_F as A  # noqa: E402

PRE = sys.argv[1] if len(sys.argv) > 1 else 'F2'
OUT = os.path.join(HERE, 'main' if PRE == 'F2' else f'main_{PRE}')
F2R = os.path.join(ROOT, 'sweeps', 'out', 'gpe_F2' if PRE == 'F2' else f'gpe_{PRE}')
F2_UNRETUNED = os.path.join(ROOT, 'sweeps', 'out', 'gpe_F2')
SEEDS = range(1, 9)
TAU1, TAU2 = 2.0, 8.0
# (PD label, healthy label, description)
PAIRS = [(a.replace('F2', PRE), b.replace('F2', PRE), c) for a, b, c in [
         ('F2_PD_sustained', 'F2_healthy', 'N95 sustained (main)'),
         ('F2_PD_episodes', 'F2_healthy', 'N95 patient episodes (main)'),
         ('F2_N57_PD_sustained', 'F2_N57_healthy', 'N57 sustained (bracket)'),
         ('F2_N130_PD_sustained', 'F2_N130_healthy', 'N130 sustained (bracket)'),
         ('F2_PD_sustained_fulldepth', 'F2_healthy', 'N95 sustained, depth 1.0 (sensitivity bound)')]]
HEALTHY = [x.replace('F2', PRE) for x in ('F2_healthy', 'F2_N57_healthy', 'F2_N130_healthy')]


def kernel(dt):
    t = np.arange(0, 80, dt)
    k = np.exp(-t / TAU2) - np.exp(-t / TAU1)
    return k / k.max()


def volley(d):
    cnt = d['gpe_arrival_counts'].astype(float)
    dt, t0 = float(d['gpe_dt_ms']), float(d['t0'])
    w = d['gpe_weight_cell_nS'][:, None]
    k = kernel(dt)
    i0 = int(round(t0 / dt))
    rows = []
    for c in range(cnt.shape[0]):
        g = np.convolve(cnt[c] * w[c], k)[:cnt.shape[1]][i0:]
        rows.append(dict(g_mean=g.mean(), g_sd=g.std(), g_p99=np.percentile(g, 99), g_p99_over_mean=np.percentile(g, 99) / g.mean()))
    return pd.DataFrame(rows)


def pauses(d):
    t0, t1 = float(d['t0']), float(d['t1'])
    T = (t1 - t0) / 1000
    rows = []
    for typ in ('PVP', 'PVN'):
        for g in d[f'gids_{typ}_pop']:
            s = np.sort(d['spkt'][(d['spkid'] == g) & (d['spkt'] >= t0)])
            isi = np.diff(s)
            if len(isi) < 3:
                rows.append(dict(type=typ, pause_rate=np.nan, rebound_rate=np.nan, rebound_frac=np.nan)); continue
            med = np.median(isi)
            thr = max(2 * med, 50.0)
            pz = np.flatnonzero(isi > thr)  # pause between s[j] and s[j+1]
            nreb = 0
            for j in pz:
                e = s[j + 1]
                nxt = s[j + 1:]
                if len(nxt) >= 3 and nxt[2] - e <= 30.0 and nxt[1] - e < 0.5 * med:
                    nreb += 1
            rows.append(dict(type=typ, pause_rate=len(pz) / T, rebound_rate=nreb / T, rebound_frac=nreb / len(pz) if len(pz) else np.nan))
    return pd.DataFrame(rows)


def per_seed(label, root=F2R):
    out = []
    for s in SEEDS:
        x = A.load(root, label, s)
        if x is None:
            continue
        d = x[0]
        c = A.cells(d)
        p = pauses(d)
        row = dict(seed=s)
        types = c.type.values
        v = volley(d) if 'gpe_arrival_counts' in d else None
        for typ in ('PVP', 'PVN', 'all'):
            m = np.ones(len(c), bool) if typ == 'all' else types == typ
            row[f'rate_{typ}'] = c.rate[m].mean()
            row[f'cv_{typ}'] = c.cv[m].mean()
            for k in ('pause_rate', 'rebound_rate', 'rebound_frac'):
                row[f'{k}_{typ}'] = np.nanmean(p[k].values[m])
            if v is not None:
                for k in v.columns:
                    row[f'{k}_{typ}'] = v[k].values[m].mean()
        out.append(row)
    return pd.DataFrame(out)


def paired(H, P, keys):
    m = H.merge(P, on='seed', suffixes=('_H', '_PD'))
    rows = []
    for k in keys:
        if f'{k}_H' not in m:
            continue
        dlt = m[f'{k}_PD'] - m[f'{k}_H']
        se = dlt.std(ddof=1) / np.sqrt(len(dlt))
        rows.append(dict(readout=k, n=len(dlt), healthy=m[f'{k}_H'].mean(), pd=m[f'{k}_PD'].mean(), diff=dlt.mean(), se=se,
                         z=dlt.mean() / se if se > 0 else np.nan, rel_pct=100 * dlt.mean() / m[f'{k}_H'].mean(),
                         ratio=(m[f'{k}_PD'] / m[f'{k}_H']).mean(), ratio_se=(m[f'{k}_PD'] / m[f'{k}_H']).std(ddof=1) / np.sqrt(len(dlt))))
    return pd.DataFrame(rows)


def main():
    os.makedirs(OUT, exist_ok=True)
    pd.set_option('display.width', 250)
    log = []
    pr = lambda *a: (print(*a), log.append(' '.join(str(x) for x in a)))
    # healthy check vs F
    Fh = per_seed('F_healthy', A.FR)
    hc = []
    for lab in HEALTHY:
        H = per_seed(lab)
        if not len(H):
            continue
        m = Fh.merge(H, on='seed', suffixes=('_F', '_F2'))
        row = dict(label=lab, n=len(m))
        for typ in ('PVP', 'PVN', 'all'):
            row[f'F_{typ}'], row[f'F2_{typ}'] = m[f'rate_{typ}_F'].mean(), m[f'rate_{typ}_F2'].mean()
            row[f'change_{typ}_pct'] = 100 * (row[f'F2_{typ}'] / row[f'F_{typ}'] - 1)
            row[f'per_seed_change_{typ}_min_max'] = f"{(100 * (m[f'rate_{typ}_F2'] / m[f'rate_{typ}_F'] - 1)).min():.1f} / {(100 * (m[f'rate_{typ}_F2'] / m[f'rate_{typ}_F'] - 1)).max():.1f}"
        row['over_10pct'] = any(abs(row[f'change_{t}_pct']) > 10 for t in ('PVP', 'PVN', 'all'))
        hc.append(row)
    if hc:
        hc = pd.DataFrame(hc)
        hc.to_csv(os.path.join(OUT, 'healthy_check.csv'), index=False, float_format='%.4g')
        pr('HEALTHY CHECK vs F (rates Hz):'); pr(hc.round(2).to_string(index=False))
    # healthy references: F, unretuned F2, this configuration; vs Mallet 2008a control STN 13.8-14.6 Hz
    refs = [('F_healthy', A.FR), ('F2_healthy', F2_UNRETUNED)] + ([(h, F2R) for h in HEALTHY] if PRE != 'F2' else [])
    rows = []
    for lab, root in refs:
        H = per_seed(lab, root)
        if not len(H):
            continue
        sil = []
        for s in SEEDS:
            x = A.load(root, lab, s)
            if x is not None:
                c = A.cells(x[0]); sil.append([(c.rate < 1).sum(), (c.rate < 5).sum(), ((c.type == 'PVN') & (c.rate < 5)).sum()])
        sil = np.array(sil)
        rows.append(dict(label=lab, n=len(H), **{f'rate_{t}': H[f'rate_{t}'].mean() for t in ('PVP', 'PVN', 'all')},
                         rate_all_se=H.rate_all.std(ddof=1) / np.sqrt(len(H)), in_mallet_control_range=bool(13.8 <= H.rate_all.mean() <= 14.6),
                         cells_below_1Hz=int(sil[:, 0].sum()), cells_below_5Hz=int(sil[:, 1].sum()), PVN_below_5Hz=int(sil[:, 2].sum()),
                         cell_runs=int(58 * len(H))))
    if rows:
        rows = pd.DataFrame(rows)
        rows.to_csv(os.path.join(OUT, 'healthy_references.csv'), index=False, float_format='%.4g')
        pr('\nHEALTHY REFERENCES (Mallet 2008a control STN 13.8-14.6 Hz):'); pr(rows.round(2).to_string(index=False))
    # PD vs healthy
    keys = [f'{k}_{t}' for k in ('rate', 'cv', 'pause_rate', 'rebound_rate', 'rebound_frac', 'g_mean', 'g_sd', 'g_p99', 'g_p99_over_mean')
            for t in ('PVP', 'PVN', 'all')]
    allp = []
    for lp, lh, desc in PAIRS:
        H, P = per_seed(lh), per_seed(lp)
        if not len(P) or not len(H):
            continue
        t = paired(H, P, keys)
        t.insert(0, 'condition', desc); t.insert(1, 'pd_label', lp)
        allp.append(t)
        pr(f'\n== {desc}: {lp} vs {lh} (n = {t.n.iloc[0]})')
        pr(t[['readout', 'healthy', 'pd', 'z', 'rel_pct', 'ratio', 'ratio_se']].round(4).to_string(index=False))
    if allp:
        pd.concat(allp).to_csv(os.path.join(OUT, 'paired_extra.csv'), index=False, float_format='%.5g')
    # rat comparison
    rr_, rc = A.RAT.rate_hz.values, A.RAT.cv.values
    comp = []
    for lab in HEALTHY + [p[0] for p in PAIRS]:
        cs = [A.cells(x[0]) for x in (A.load(F2R, lab, s) for s in SEEDS) if x is not None]
        if not cs:
            continue
        C = pd.concat(cs)
        for typ, M in (('all', C), ('PVP', C[C.type == 'PVP']), ('PVN', C[C.type == 'PVN'])):
            row = dict(label=lab, type=typ, n_cells=len(M))
            for k, ref in (('rate', rr_), ('cv', rc)):
                v = M[k].dropna().values
                u = mannwhitneyu(v, ref, alternative='two-sided')
                row.update({f'{k}_median': np.median(v), f'{k}_rat_pct': 100 * (ref < np.median(v)).mean(), f'{k}_p': u.pvalue,
                            f'{k}_auc': u.statistic / (len(v) * len(ref))})
            comp.append(row)
    if comp:
        comp = pd.DataFrame(comp)
        comp.to_csv(os.path.join(OUT, 'rat_comparison.csv'), index=False, float_format='%.4g')
        pr(f'\nrat: rate median {np.median(rr_):.1f}, CV median {np.median(rc):.2f}'); pr(comp.round(4).to_string(index=False))
    # phase
    ph = []
    for lp, _, desc in PAIRS:
        for s in SEEDS:
            x = A.load(F2R, lp, s)
            if x is None:
                continue
            d = x[0]
            dt, t0 = float(d['gpe_dt_ms']), float(d['t0'])
            phase, inb = np.asarray(d['gpe_beta_phase'], float), np.asarray(d['gpe_in_burst'], bool)
            for typ in ('PVP', 'PVN'):
                sel = np.isin(d['spkid'], d[f'gids_{typ}_pop']) & (d['spkt'] >= t0)
                i = np.clip((d['spkt'][sel] / dt).astype(int), 0, len(phase) - 1)
                i = i[inb[i]]
                mu, r = A.circ(phase[i])
                ph.append(dict(pd_label=lp, seed=s, type=typ, phase_deg=mu, vector_length=r))
    if ph:
        ph = pd.DataFrame(ph)
        ph.to_csv(os.path.join(OUT, 'phase.csv'), index=False, float_format='%.4g')
        for (lp, typ), q in ph.groupby(['pd_label', 'type']):
            mu, r = A.circ(np.radians(q.phase_deg))
            pr(f'phase {lp} {typ}: {mu:.0f} deg after GP-TI peak (across-seed consistency {r:.2f}, within-seed vector length {q.vector_length.mean():.3f}); Mallet 207 deg')
    open(os.path.join(OUT, 'analyze_F2.txt'), 'w').write('\n'.join(log) + '\n')


if __name__ == '__main__':
    main()
