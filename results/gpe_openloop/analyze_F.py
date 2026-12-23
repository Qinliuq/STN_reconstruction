"""Configuration F (open-loop GPe) analysis, on top of results/pd_state_E/analyze.py (paired separation; run with
--runs sweeps/out/gpe_openloop --healthy F_healthy --pd F_PD --healthy-ppc F_healthy20 --ppc-ref-pd).

  healthy   F_healthy vs E_healthy per seed (same input seeds, 3 s): rates by type; stop rule |change| > 10 %
  ratio     PD/healthy STN rate by type (per seed, then mean +- SE) vs Mallet et al. 2008a: control 13.8-14.6 Hz,
            lesioned 29.5-34.0 Hz (cortical activation) -> ratio 2.0-2.5
  rat       per-cell rate and ISI CV vs the 45 held-out rat 6-OHDA units (Mann-Whitney), cells pooled over seeds;
            PD runs are 10 s (9.5 s analysed), healthy 3 s (2.5 s): CV windows differ
  phase     STN spike phase inside beta episodes relative to the GP-TI rate peak (phase 0 of the logged common phase;
            the per-train offsets have mean 0); Mallet 2008b: STN 244 +- 6 deg, GP-TI 37 +- 7 deg re cortical beta peak
            -> STN 207 deg after the GP-TI peak (= GP-TI lags STN by 153 deg)
Usage: python results/gpe_openloop/analyze_F.py [label_healthy label_pd]
Outputs: results/gpe_openloop/main/{healthy_check,rate_ratio,rat_comparison,phase}.csv and summary print.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
OUT = os.path.join(HERE, 'main')
FR = os.path.join(ROOT, 'sweeps', 'out', 'gpe_openloop')
ER = os.path.join(ROOT, 'sweeps', 'out', 'pd_state_E')
SEEDS = range(1, 9)
RAT = pd.read_csv(os.path.join(ROOT, 'results', 'heldout', 'H1', 'rat_features_recomputed.csv'))
MALLET = dict(control=(13.8, 14.6), lesioned=(29.5, 34.0))


def load(root, label, seed):
    d = os.path.join(root, f'{label}_s{seed}')
    if not os.path.exists(os.path.join(d, 'model_output_metrics.json')):
        return None
    return dict(np.load(os.path.join(d, 'model_output_spikes.npz'))), json.load(open(os.path.join(d, 'model_output_metrics.json')))


def cells(d):
    t0, t1 = float(d['t0']), float(d['t1'])
    rows = []
    for typ in ('PVP', 'PVN'):
        for g in d[f'gids_{typ}_pop']:
            s = np.sort(d['spkt'][(d['spkid'] == g) & (d['spkt'] >= t0)])
            isi = np.diff(s)
            rows.append(dict(type=typ, gid=int(g), rate=len(s) / ((t1 - t0) / 1000), cv=isi.std() / isi.mean() if len(s) >= 3 else np.nan))
    return pd.DataFrame(rows)


def type_rates(d):
    c = cells(d)
    return {t: c[c.type == t].rate.mean() for t in ('PVP', 'PVN')} | {'all': c.rate.mean()}


def circ(ph):
    z = np.exp(1j * np.asarray(ph)).mean()
    return np.degrees(np.angle(z)) % 360, np.abs(z)


def main():
    lh, lp = (sys.argv[1], sys.argv[2]) if len(sys.argv) > 2 else ('F_healthy', 'F_PD')
    os.makedirs(OUT, exist_ok=True)
    pd.set_option('display.width', 220)
    # healthy check
    hc = []
    for s in SEEDS:
        f, e = load(FR, lh, s), load(ER, 'E_healthy', s)
        if f is None or e is None:
            continue
        rf, re_ = type_rates(f[0]), type_rates(e[0])
        hc.append(dict(seed=s, **{f'E_{k}': v for k, v in re_.items()}, **{f'F_{k}': v for k, v in rf.items()},
                       gpe_rate_E=e[1].get('gpe_rate'), gpe_rate_F=f[1].get('gpe_rate')))
    hc = pd.DataFrame(hc)
    if len(hc):
        for k in ('PVP', 'PVN', 'all'):
            hc[f'change_{k}_pct'] = 100 * (hc[f'F_{k}'] - hc[f'E_{k}']) / hc[f'E_{k}']
        hc.to_csv(os.path.join(OUT, 'healthy_check.csv'), index=False, float_format='%.4g')
        m = hc.mean(numeric_only=True)
        print(f'HEALTHY CHECK (n={len(hc)}): E PV+ {m.E_PVP:.2f} PV- {m.E_PVN:.2f} all {m.E_all:.2f} | F PV+ {m.F_PVP:.2f} PV- {m.F_PVN:.2f} '
              f'all {m.F_all:.2f} | change PV+ {100 * (m.F_PVP / m.E_PVP - 1):+.1f}% PV- {100 * (m.F_PVN / m.E_PVN - 1):+.1f}% all '
              f'{100 * (m.F_all / m.E_all - 1):+.1f}% (GPe {m.gpe_rate_E:.1f} -> {m.gpe_rate_F:.1f} Hz)')
        stop = any(abs(100 * (m[f'F_{k}'] / m[f'E_{k}'] - 1)) > 10 for k in ('PVP', 'PVN', 'all'))
        print('STOP RULE (>10 %):', 'TRIGGERED' if stop else 'not triggered')
    # PD/healthy ratio
    rr = []
    for s in SEEDS:
        h, p = load(FR, lh, s), load(FR, lp, s)
        if h is None or p is None:
            continue
        a, b = type_rates(h[0]), type_rates(p[0])
        rr.append(dict(seed=s, **{f'H_{k}': v for k, v in a.items()}, **{f'PD_{k}': v for k, v in b.items()},
                       **{f'ratio_{k}': b[k] / a[k] for k in a}))
    if rr:
        rr = pd.DataFrame(rr)
        rr.to_csv(os.path.join(OUT, 'rate_ratio.csv'), index=False, float_format='%.4g')
        for k in ('PVP', 'PVN', 'all'):
            v = rr[f'ratio_{k}']
            print(f'PD/healthy rate {k}: {rr[f"H_{k}"].mean():.2f} -> {rr[f"PD_{k}"].mean():.2f} Hz, ratio {v.mean():.3f} +- {v.std(ddof=1) / np.sqrt(len(v)):.3f} '
                  f'(Mallet 2008a: 2.0-2.5; control {MALLET["control"]}, lesioned {MALLET["lesioned"]} Hz)')
    # rat comparison
    rr_, rc = RAT.rate_hz.values, RAT.cv.values
    comp = []
    for root, lab in ((ER, 'E_healthy'), (FR, lh), (FR, lp)):
        cs = [cells(x[0]) for x in (load(root, lab, s) for s in SEEDS) if x is not None]
        if not cs:
            continue
        C = pd.concat(cs)
        for typ, M in (('all', C), ('PVP', C[C.type == 'PVP']), ('PVN', C[C.type == 'PVN'])):
            row = dict(label=lab, type=typ, n_cells=len(M))
            for k, ref in (('rate', rr_), ('cv', rc)):
                v = M[k].dropna().values
                u = mannwhitneyu(v, ref, alternative='two-sided')
                row.update({f'{k}_median': np.median(v), f'{k}_q25': np.percentile(v, 25), f'{k}_q75': np.percentile(v, 75),
                            f'{k}_rat_pct': 100 * (ref < np.median(v)).mean(), f'{k}_p': u.pvalue, f'{k}_auc': u.statistic / (len(v) * len(ref))})
            row['frac_in_rat_range'] = float(((M.rate >= rr_.min()) & (M.rate <= rr_.max())).mean())
            comp.append(row)
    comp = pd.DataFrame(comp)
    comp.to_csv(os.path.join(OUT, 'rat_comparison.csv'), index=False, float_format='%.4g')
    print(f'rat: rate median {np.median(rr_):.1f} [{np.percentile(rr_, 25):.1f}, {np.percentile(rr_, 75):.1f}], range {rr_.min():.1f}-{rr_.max():.1f}; CV {np.median(rc):.2f}')
    print(comp.round(4).to_string(index=False))
    # phase of STN spikes re GP-TI rate peak
    ph = []
    for s in SEEDS:
        x = load(FR, lp, s)
        if x is None:
            continue
        d = x[0]
        dt, t0 = float(d['gpe_dt_ms']), float(d['t0'])
        phase, inb = np.asarray(d['gpe_beta_phase'], float), np.asarray(d['gpe_in_burst'], bool)
        for typ in ('PVP', 'PVN'):
            g = set(d[f'gids_{typ}_pop'].tolist())
            sel = np.isin(d['spkid'], list(g)) & (d['spkt'] >= t0)
            i = np.clip((d['spkt'][sel] / dt).astype(int), 0, len(phase) - 1)
            i = i[inb[i]]
            mu, r = circ(phase[i])
            ph.append(dict(seed=s, type=typ, n_spikes=len(i), phase_deg=mu, vector_length=r))
    if ph:
        ph = pd.DataFrame(ph)
        ph.to_csv(os.path.join(OUT, 'phase.csv'), index=False, float_format='%.4g')
        for typ in ('PVP', 'PVN'):
            q = ph[ph.type == typ]
            mu, r = circ(np.radians(q.phase_deg))
            print(f'STN {typ} preferred phase after the GP-TI rate peak: {mu:.0f} deg (across-seed consistency {r:.2f}; mean within-seed '
                  f'vector length {q.vector_length.mean():.3f}); Mallet 2008b: 207 deg (STN 244, GP-TI 37 re cortex)')


if __name__ == '__main__':
    main()
