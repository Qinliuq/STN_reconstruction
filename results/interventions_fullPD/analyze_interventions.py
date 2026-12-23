"""Channel interventions in the FULL PD state (G1+G2+G3+C2+C1, c = 0.2, T3b 180 deg), measured Pvalb, side by side
with the reduced-state results.

Runs
  A1 (sweeps/interventions_fullPD_A1.py), 58 cells, seeds 1-5, sweeps/out/interventions_fullPD:
     N58_healthy_pvalb_T1, N58_PD_pvalb_full (untreated), N58_PD_pvalb_full_<iv> (14 interventions of the F3b survey)
  A2 (sweeps/interventions_fullPD_A2.py), 603 cells, seeds 1-3, LFP recorded:
     N600_PD_pvalb_full_lfp_<iv> (sweeps/out/interventions_fullPD); untreated and healthy are the sweet-spot runs
     N600_PD_pvalb_T3b_p180_full_lfp and N600_healthy_pvalb_T1_lfp (sweeps/out/sweetspot), same contacts and seeds.

Readouts per run (t >= 500 ms), existing code only:
  results/pd_direction/analyze_direction.readouts: rate, burst_rate, burst_frac, cv, norm_beta, sync, beta_frac, ppc
     (healthy PPC against the same seed's untreated PD phase series), silent, below1;
  results/sweetspot/analyze_sweetspot.analyse_run: raw_beta (population pairwise raw beta cross-power, Hz^2) and
     nu_m (per-cell rate x beta modulation depth m, population mean, Hz) = absolute beta output; axis profiles of
     raw beta and nu*m (kernel 0.12);
  results/sweetspot/lfp_analysis.analyse (603 only): bipolar beta of adjacent contacts per row (mid, above).
Scoring (as results/scaleup and the F3b survey): d_s = intervention_s - untreated_s (same seed). Toward healthy if
  sign(d_s) = sign(mean_s(healthy_s - untreated_s)); PPC: lower = toward. Verdict: toward if >= n-1 of n seeds toward
  (5 seeds: 4/5, as the F3b survey; 3 seeds: 3/3), away if <= 1 of 5 (0/3), mixed otherwise.
  gap = mean_s d_s / mean_s (healthy_s - untreated_s) (PPC: mean d / (0 - untreated)): fraction of the PD-healthy gap
  closed (> 0 toward, 1 = all the way, > 1 overshoot).
  A run with a silent cell or a cell < 1 Hz is a fail for that run (reported, kept out of nothing, not fixed).
Reduced-state reference for the sign table (sign of the seed-mean d):
  58 cells, all 14: the F3b survey (results/gpe_openloop_F3/survey_F3b/per_seed_all.csv; GPe change only, PD synapse
     scale x1.45, skew-normal PV+); raw beta there = raw_pair_all (same pairwise definition, other units; sign only).
  58 and 603 cells, HCN x0.5 and Kv3.1 x1.3: results/scaleup/per_run.csv (GPe change only, scale x1.0, skew-normal PV+).
  Reduced runs have no burst rate and no nu*m (marked n/a).

Usage: python results/interventions_fullPD/analyze_interventions.py
Outputs (this folder): per_run.csv, scores.csv, signs.csv, rule.csv, consistency.csv, sweetspot.csv, A2_pick.txt,
  summary_tables.md, fig3_interventions.png, fig_signs.png, fig_sweetspot.png
"""
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for p in ('src', 'results/pd_direction', 'results/sweetspot'):
    sys.path.insert(0, os.path.join(ROOT, p))
import analyze_direction as D  # noqa: E402
import analyze_sweetspot as A  # noqa: E402
import lfp_analysis as LA  # noqa: E402

OUT = os.path.join(ROOT, 'sweeps', 'out')
IV_DIR, SS_DIR = os.path.join(OUT, 'interventions_fullPD'), os.path.join(OUT, 'sweetspot')
CACHE = os.path.join(HERE, 'per_run')
POS = np.asarray(A.POS)
sys.path.insert(0, os.path.join(ROOT, 'sweeps'))
from gpe_F3b_survey import BLOCKS  # noqa: E402

IVS = list(BLOCKS)
FEATS = ['rate', 'burst_rate', 'burst_frac', 'cv', 'norm_beta', 'ppc', 'sync', 'beta_frac', 'nu_m', 'raw_beta']
LABEL = {'rate': 'rate', 'burst_rate': 'burst rate', 'burst_frac': 'burst fraction', 'cv': 'CV',
         'norm_beta': 'normalised beta', 'ppc': 'PPC', 'sync': 'synchrony', 'beta_frac': 'beta fraction',
         'nu_m': 'nu*m', 'raw_beta': 'population raw beta'}
SEEDS = {58: [1, 2, 3, 4, 5], 600: [1, 2, 3]}
A2_FIXED = ['hcn0.5', 'kv31x1.3']


def path_of(n, cond, s):
    if n == 58:
        lab = {'healthy': 'N58_healthy_pvalb_T1', 'PD': 'N58_PD_pvalb_full'}.get(cond, f'N58_PD_pvalb_full_{cond}')
        return os.path.join(IV_DIR, f'{lab}_s{s}')
    if cond == 'healthy':
        return os.path.join(SS_DIR, f'N600_healthy_pvalb_T1_lfp_s{s}')
    if cond == 'PD':
        return os.path.join(SS_DIR, f'N600_PD_pvalb_T3b_p180_full_lfp_s{s}')
    return os.path.join(IV_DIR, f'N600_PD_pvalb_full_lfp_{cond}_s{s}')


def done(p):
    return os.path.exists(os.path.join(p, 'model_output_metrics.json'))


def analyse(n, cond, s):
    p = path_of(n, cond, s)
    if not done(p):
        return None
    os.makedirs(CACHE, exist_ok=True)
    cf = os.path.join(CACHE, f'N{n}_{cond}_s{s}.json')
    if os.path.exists(cf) and os.path.getmtime(cf) > os.path.getmtime(os.path.join(p, 'model_output_metrics.json')):
        c = json.load(open(cf))
        # a healthy run cached before its PD reference existed has no PPC: recompute once the reference is there
        stale = cond == 'healthy' and not np.isfinite(c['r'].get('ppc') if c['r'].get('ppc') is not None else np.nan) and done(path_of(n, 'PD', s))
        if not stale:
            return c
    print('analysing', os.path.basename(p), flush=True)
    d = dict(np.load(os.path.join(p, 'model_output_spikes.npz'), allow_pickle=True))
    m = json.load(open(os.path.join(p, 'model_output_metrics.json')))
    ref = None
    if cond == 'healthy':
        rp = path_of(n, 'PD', s)
        ref = dict(np.load(os.path.join(rp, 'model_output_spikes.npz'), allow_pickle=True)) if done(rp) else None
    r = D.readouts(d, m, ref)
    out, prof = A.analyse_run(p)
    nP, nC = out['n_PVP'], out['n_cells']
    r.update(raw_beta=out['raw_beta_all'], nu_m=(out['nu_m_PVP'] * nP + out['nu_m_PVN'] * (nC - nP)) / nC)
    res = dict(r={k: (float(v) if isinstance(v, (int, float, np.floating, np.integer)) else v) for k, v in r.items()},
               prof={k: prof[k] for k in ('raw_beta', 'nu_m', 'rate')})
    if os.path.exists(os.path.join(p, 'model_output_lfp.npz')):
        res['lfp'] = LA.analyse(p)
        sp = d
        res['axis_cells'] = np.asarray(sp['axis'], float).tolist()
    json.dump(res, open(cf, 'w'), default=float)
    return res


def collect():
    rows, runs = [], {}
    for n in (58, 600):
        for cond in ['healthy', 'PD'] + IVS:
            for s in SEEDS[n]:
                x = analyse(n, cond, s)
                if x is None:
                    continue
                runs[(n, cond, s)] = x
                rows.append(dict(N=n, cond=cond, seed=s, **{k: v for k, v in x['r'].items() if k != 'config'}))
    return pd.DataFrame(rows), runs


def score(R, n, cond, feats=FEATS):
    """Per-intervention scores against untreated PD (same seed) at size n."""
    S = R[R.N == n]
    piv = {c: S[S.cond == c].set_index('seed') for c in ('healthy', 'PD', cond)}
    ss = sorted(set(piv['PD'].index) & set(piv[cond].index) & set(piv['healthy'].index))
    if not ss:
        return None
    o = dict(N=n, intervention=cond, n=len(ss),
             fail_runs=int(((piv[cond].loc[ss, 'silent'] > 0) | (piv[cond].loc[ss, 'below1'] > 0)).sum()),
             rate_change_pct=float(100 * (piv[cond].loc[ss, 'rate'] / piv['PD'].loc[ss, 'rate'] - 1).mean()))
    for f in feats:
        d = (piv[cond].loc[ss, f] - piv['PD'].loc[ss, f]).astype(float)
        gap_den = (0 - piv['PD'].loc[ss, f]) if f == 'ppc' else (piv['healthy'].loc[ss, f] - piv['PD'].loc[ss, f])
        sgn = np.sign(gap_den.mean())
        tw = int((np.sign(d) == sgn).sum())
        k = len(ss)
        o[f'{f}_d'] = float(d.mean())
        o[f'{f}_sign'] = int(np.sign(d.mean()))
        o[f'{f}_toward'] = f'{tw}/{k}'
        o[f'{f}_verdict'] = 'toward' if tw >= max(k - 1, 1) and (k > 3 or tw == k) else (
            'away' if tw <= (1 if k > 3 else 0) else 'mixed')
        o[f'{f}_gap'] = float(d.mean() / gap_den.mean()) if gap_den.mean() else np.nan
        o[f'{f}_pd'], o[f'{f}_healthy'] = float(piv['PD'].loc[ss, f].mean()), float(piv['healthy'].loc[ss, f].mean())
    return o


# ------------------------------------------------------------------ reduced reference (signs of seed-mean d)
def reduced():
    red = {}
    sv = pd.read_csv(os.path.join(ROOT, 'results', 'gpe_openloop_F3', 'survey_F3b', 'per_seed_all.csv'))
    sv = sv.rename(columns={'bursts': 'burst_frac', 'raw_pair_all': 'raw_beta'})
    base = sv[sv.label == 'F3b_PD_untreated'].set_index('seed')
    for iv in IVS:
        x = sv[sv.label == iv].set_index('seed')
        ss = sorted(set(x.index) & set(base.index))
        red[('survey58', iv)] = {f: (int(np.sign((x.loc[ss, f] - base.loc[ss, f]).mean())) if f in x else None) for f in FEATS}
        red[('survey58', iv)]['_n'] = len(ss)
    su = pd.read_csv(os.path.join(ROOT, 'results', 'scaleup', 'per_run.csv')).rename(columns={'bursts': 'burst_frac'})
    for n in (58, 600):
        b = su[(su.N == n) & (su.cond == 'PD')].set_index('seed')
        for iv in A2_FIXED:
            x = su[(su.N == n) & (su.cond == iv)].set_index('seed')
            ss = sorted(set(x.index) & set(b.index))
            red[(f'x1.0_{n}', iv)] = {f: (int(np.sign((x.loc[ss, f] - b.loc[ss, f]).mean())) if f in x else None) for f in FEATS}
    return red


SYM = {1: '+', -1: '-', 0: '0', None: 'n/a'}


def sign_table(Sc, red):
    rows = []
    for _, o in Sc[Sc.N == 58].iterrows():
        rs = red[('survey58', o.intervention)]
        row = dict(intervention=o.intervention, rate_change_full_pct=round(o.rate_change_pct, 1))
        for f in FEATS:
            fu, re_ = o[f'{f}_sign'], rs.get(f)
            row[f] = f'{SYM[re_]}/{SYM[fu]}' + (' FLIP' if re_ not in (None, 0) and fu != re_ else '')
        rows.append(row)
    return pd.DataFrame(rows)


def rule_table(Sc, red):
    """Reduced-state rule: an intervention that lowers rate raises per-spike beta (normalised beta, PPC), and vice
    versa. Holds for an intervention if sign(d rate) = -sign(d per-spike beta)."""
    rows = []
    for _, o in Sc[Sc.N == 58].iterrows():
        rs = red[('survey58', o.intervention)]
        row = dict(intervention=o.intervention)
        for st, sr in (('reduced', rs['rate']), ('full', o['rate_sign'])):
            for f in ('norm_beta', 'ppc'):
                sb = rs[f] if st == 'reduced' else o[f'{f}_sign']
                row[f'{st}_{f}'] = 'holds' if sr and sb and sr == -sb else 'breaks'
        rows.append(row)
    return pd.DataFrame(rows)


def a2_pick(Sc):
    """The two interventions (other than HCN x0.5 and Kv3.1 x1.3) whose mean gap closed over rate, burst rate and
    burst fraction is largest at 58 cells; runs with a silent cell or a cell < 1 Hz excluded."""
    S = Sc[(Sc.N == 58) & ~Sc.intervention.isin(A2_FIXED) & (Sc.fail_runs == 0)].copy()
    S['rb_gap'] = S[['rate_gap', 'burst_rate_gap', 'burst_frac_gap']].clip(upper=1.0).mean(1)
    S = S.sort_values('rb_gap', ascending=False)
    return S[['intervention', 'rb_gap', 'rate_gap', 'burst_rate_gap', 'burst_frac_gap', 'rate_change_pct']]


# ------------------------------------------------------------------ 603: sweet spot and LFP
def sweetspot(runs):
    rows = []
    for cond in ['PD'] + IVS:
        ss = [s for s in SEEDS[600] if (600, cond, s) in runs and (600, 'healthy', s) in runs]
        if not ss:
            continue
        P = np.asarray([np.asarray(runs[(600, cond, s)]['prof']['raw_beta']) -
                        np.asarray(runs[(600, 'healthy', s)]['prof']['raw_beta']) for s in ss])
        Q = np.asarray([runs[(600, cond, s)]['prof']['nu_m'] for s in ss])
        m = P.mean(0)
        row = dict(cond=cond, n=len(ss), raw_beta_x_max=float(POS[np.argmax(m)]),
                   raw_beta_x_max_seeds=' '.join(f'{POS[np.argmax(p)]:.2f}' for p in P),
                   raw_beta_dv=float(m[-1] / m[0]), raw_beta_dv_seeds=' '.join(f'{p[-1] / p[0]:.2f}' for p in P),
                   raw_beta_peak=float(m.max()), nu_m_x_max=float(POS[np.argmax(Q.mean(0))]),
                   nu_m_dv=float(Q.mean(0)[-1] / Q.mean(0)[0]))
        for rw in ('mid', 'above'):
            B = []
            for s in ss:
                a, h = runs[(600, cond, s)]['lfp'][rw], runs[(600, 'healthy', s)]['lfp'][rw]
                B.append(np.asarray(a['bip']) - np.asarray(h['bip']))
            a = runs[(600, cond, ss[0])]['lfp'][rw]
            edge, _ = LA.edge_mask(runs[(600, cond, ss[0])]['axis_cells'], a['mid'], a['axis'])
            det = LA.bipolar_detail(np.mean(B, 0), a['mid'], edge)
            per = [LA.bipolar_detail(b, a['mid'], edge)['where'] for b in B]
            row[f'lfp_{rw}_max_pair'] = det['x_max']
            row[f'lfp_{rw}_where'] = det['where']
            row[f'lfp_{rw}_where_seeds'] = ', '.join(per)
            row[f'lfp_{rw}_dorsal_over_interior'] = det['end_over_interior_max'].get('dorsal', np.nan)
            row[f'lfp_{rw}_x_max_interior'] = det['x_max_interior']
        rows.append(row)
    W = pd.DataFrame(rows)
    if len(W):
        b = W[W.cond == 'PD'].iloc[0]
        W['raw_beta_shift'] = W.raw_beta_x_max - b.raw_beta_x_max
        for rw in ('mid', 'above'):
            W[f'lfp_{rw}_shift'] = W[f'lfp_{rw}_max_pair'] - b[f'lfp_{rw}_max_pair']
        W['moves_sweet_spot'] = (W.raw_beta_shift.abs() > 0.1 + 1e-9) | (W.lfp_mid_shift.abs() > 0.1 + 1e-9) | \
            (W.lfp_above_shift.abs() > 0.1 + 1e-9)
        W['scale_vs_untreated'] = W.raw_beta_peak / b.raw_beta_peak
    return W


def consistency(Sc):
    rows = []
    for iv in A2_FIXED:
        a, b = Sc[(Sc.N == 58) & (Sc.intervention == iv)], Sc[(Sc.N == 600) & (Sc.intervention == iv)]
        if not len(a) or not len(b):
            continue
        a, b = a.iloc[0], b.iloc[0]
        for f in FEATS:
            rows.append(dict(intervention=iv, readout=f, sign_58=SYM[a[f'{f}_sign']], sign_603=SYM[b[f'{f}_sign']],
                             toward_58=a[f'{f}_toward'], toward_603=b[f'{f}_toward'],
                             gap_58=a[f'{f}_gap'], gap_603=b[f'{f}_gap'],
                             flip=a[f'{f}_sign'] != b[f'{f}_sign']))
    return pd.DataFrame(rows)


def absolute_ranking(Sc, n):
    S = Sc[Sc.N == n].copy()
    if not len(S):
        return S
    S['abs_gap'] = S[['nu_m_gap', 'raw_beta_gap']].mean(1)
    return S.sort_values('abs_gap', ascending=False)[
        ['intervention', 'abs_gap', 'nu_m_gap', 'nu_m_toward', 'raw_beta_gap', 'raw_beta_toward', 'rate_change_pct',
         'norm_beta_gap', 'norm_beta_toward', 'fail_runs']]


# ------------------------------------------------------------------ figures
def fig_interventions(Sc, red_su):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ivs = [iv for iv in IVS if len(Sc[(Sc.N == 58) & (Sc.intervention == iv)])]
    nc = 4
    nr = int(np.ceil(len(ivs) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(4.6 * nc, 3.2 * nr), sharey=True, squeeze=False)
    x = np.arange(len(FEATS))
    for ax, iv in zip(axs.flat, ivs):
        for k, (n, col) in enumerate(((58, '#2a78d6'), (600, '#eb6834'))):
            r = Sc[(Sc.N == n) & (Sc.intervention == iv)]
            if not len(r):
                continue
            r = r.iloc[0]
            g = np.clip([r[f'{f}_gap'] for f in FEATS], -2, 2)
            ax.bar(x + (k - 0.5) * 0.38, g, 0.38, color=col,
                   label=f'N = {"58" if n == 58 else "603"} full PD (rate {r.rate_change_pct:+.0f}%)')
            for xi, f, gi in zip(x, FEATS, g):
                ax.text(xi + (k - 0.5) * 0.38, gi + (0.05 if gi >= 0 else -0.15), r[f'{f}_toward'], ha='center', fontsize=5.5)
        ref = red_su.get(iv)
        if ref is not None:  # reduced state (F3b survey, 58 cells): faint
            ax.bar(x, np.clip([ref.get(f, np.nan) for f in FEATS], -2, 2), 0.85, color='0.6', alpha=0.25, zorder=0,
                   label='reduced state, 58 (survey)')
        ax.axhline(0, color='k', lw=0.6)
        ax.set_title(iv, fontsize=9)
        ax.set_xticks(x)
        ax.set_xticklabels([LABEL[f] for f in FEATS], rotation=40, ha='right', fontsize=6.5)
        ax.legend(fontsize=5.5, frameon=False, loc='upper left')
    for ax in axs.flat[len(ivs):]:
        ax.axis('off')
    axs[0, 0].set_ylabel('fraction of PD->healthy gap closed\n(> 0 toward healthy; labels: seeds toward; clipped +-2)',
                         fontsize=7)
    fig.suptitle('Interventions vs untreated full PD state (G1+G2+G3+C2+C1, measured Pvalb); faint = reduced state', fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig3_interventions.png'), dpi=150)
    plt.close(fig)


def fig_signs(T):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    M = np.zeros((len(T), len(FEATS)))
    for i, (_, r) in enumerate(T.iterrows()):
        for j, f in enumerate(FEATS):
            v = r[f]
            M[i, j] = 2 if 'FLIP' in v else (0 if v.startswith('n/a') else 1)
    fig, ax = plt.subplots(figsize=(10, 0.42 * len(T) + 1.6))
    ax.imshow(M, cmap=ListedColormap(['#eeeeee', '#d9ead3', '#f4b6a8']), vmin=0, vmax=2, aspect='auto')
    for i, (_, r) in enumerate(T.iterrows()):
        for j, f in enumerate(FEATS):
            ax.text(j, i, r[f], ha='center', va='center', fontsize=7)
    ax.set_xticks(range(len(FEATS)))
    ax.set_xticklabels([LABEL[f] for f in FEATS], rotation=30, ha='right', fontsize=8)
    ax.set_yticks(range(len(T)))
    ax.set_yticklabels(T.intervention, fontsize=8)
    ax.set_title('Sign of (intervention - untreated PD), reduced / full state, 58 cells; red = flip', fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig_signs.png'), dpi=150)
    plt.close(fig)


def fig_sweetspot(runs, W):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    conds = list(W.cond)
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    cols = plt.cm.tab10.colors
    for k, c in enumerate(conds):
        ss = [s for s in SEEDS[600] if (600, c, s) in runs]
        P = np.mean([np.asarray(runs[(600, c, s)]['prof']['raw_beta']) - np.asarray(runs[(600, 'healthy', s)]['prof']['raw_beta'])
                     for s in ss], 0)
        ax[0].plot(POS, P, color='k' if c == 'PD' else cols[k % 10], lw=2.2 if c == 'PD' else 1.4,
                   label='untreated full PD' if c == 'PD' else c)
        ax[1].plot(POS, P / P.max(), color='k' if c == 'PD' else cols[k % 10], lw=2.2 if c == 'PD' else 1.4)
        for rw, ls in (('mid', '-'),):
            B = np.mean([np.asarray(runs[(600, c, s)]['lfp'][rw]['bip']) - np.asarray(runs[(600, 'healthy', s)]['lfp'][rw]['bip'])
                         for s in ss], 0)
            mid = runs[(600, c, ss[0])]['lfp'][rw]['mid']
            ax[2].plot(mid, B / B.max(), ls, marker='.', color='k' if c == 'PD' else cols[k % 10],
                       lw=2.2 if c == 'PD' else 1.4)
    ax[0].set_title('spike raw beta, PD - healthy (Hz^2), 603 cells')
    ax[1].set_title('same, each / its own max (shape)')
    ax[2].set_title('bipolar LFP beta, mid row, PD - healthy / own max')
    ax[0].legend(fontsize=7, frameon=False)
    for a in ax:
        a.set_xlabel('model axis (1 = dorsolateral, assumed)')
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig_sweetspot.png'), dpi=150)
    plt.close(fig)


def md(df, floatfmt=3):
    def f(v):
        if isinstance(v, (float, np.floating)):
            return 'nan' if not np.isfinite(v) else f'{v:.{floatfmt}g}'
        return str(v)
    cols = list(df.columns)
    return '\n'.join(['| ' + ' | '.join(cols) + ' |', '|' + '---|' * len(cols)] +
                     ['| ' + ' | '.join(f(r[c]) for c in cols) + ' |' for _, r in df.iterrows()])


def main():
    R, runs = collect()
    R.to_csv(os.path.join(HERE, 'per_run.csv'), index=False, float_format='%.6g')
    Sc = pd.DataFrame([o for n in (58, 600) for iv in IVS if (o := score(R, n, iv)) is not None])
    Sc.to_csv(os.path.join(HERE, 'scores.csv'), index=False, float_format='%.5g')
    red = reduced()
    L = ['# Interventions, full PD state: tables (analyze_interventions.py)', '']
    # untreated PD vs healthy and fails
    fails = R[(R.silent > 0) | (R.below1 > 0)]
    L += ['## Runs with a silent cell or a cell < 1 Hz (fail for that run)', '',
          md(fails[['N', 'cond', 'seed', 'silent', 'below1', 'rate']]) if len(fails) else 'none', '']
    base = []
    for n in (58, 600):
        H, P = R[(R.N == n) & (R.cond == 'healthy')].set_index('seed'), R[(R.N == n) & (R.cond == 'PD')].set_index('seed')
        ss = sorted(set(H.index) & set(P.index))
        if ss:
            base.append(dict(N=n, seeds=len(ss), **{f: f'{H.loc[ss, f].mean():.3g} -> {P.loc[ss, f].mean():.3g} '
                                                       f'({int((P.loc[ss, f] > H.loc[ss, f]).sum())}/{len(ss)} up)'
                                                    for f in FEATS}))
    L += ['## Untreated full PD vs healthy (seed means; seeds up)', '', md(pd.DataFrame(base)), '']
    if len(Sc):
        T = sign_table(Sc, red)
        T.to_csv(os.path.join(HERE, 'signs.csv'), index=False)
        L += ['## Q1. Sign of (intervention - untreated PD): reduced / full, 58 cells', '',
              'Reduced = F3b survey (GPe change only, x1.45, skew-normal PV+), full = this run. FLIP = sign changes.', '',
              md(T), '']
        nflip = sum('FLIP' in str(v) for v in T[FEATS].values.ravel())
        nboth = sum(not str(v).startswith('n/a') for v in T[FEATS].values.ravel())
        L += [f'Flips: {nflip} of {nboth} comparable signs.', '']
        RU = rule_table(Sc, red)
        RU.to_csv(os.path.join(HERE, 'rule.csv'), index=False)
        L += ['### Rule "lower rate <-> higher per-spike beta"', '', md(RU), '']
        for c in RU.columns[1:]:
            L.append(f'- {c}: holds for {int((RU[c] == "holds").sum())}/{len(RU)} interventions')
        L.append('')
        # scaled table, full state
        cols = ['intervention', 'N', 'n', 'fail_runs', 'rate_change_pct'] + [f'{f}_toward' for f in FEATS]
        L += ['## Full state: seeds toward healthy per readout', '', md(Sc[cols]), '']
        cols = ['intervention', 'N'] + [f'{f}_gap' for f in FEATS]
        L += ['## Full state: fraction of the PD-healthy gap closed', '', md(Sc[cols]), '']
        for n in (58, 600):
            AR = absolute_ranking(Sc, n)
            if len(AR):
                AR.to_csv(os.path.join(HERE, f'absolute_ranking_N{n}.csv'), index=False, float_format='%.4g')
                L += [f'## Q2. Ranking on absolute beta output (mean gap closed of nu*m and population raw beta), '
                      f'N = {58 if n == 58 else 603}', '', md(AR), '']
        P2 = a2_pick(Sc)
        P2.to_csv(os.path.join(HERE, 'A2_pick.csv'), index=False, float_format='%.4g')
        open(os.path.join(HERE, 'A2_pick.txt'), 'w').write(' '.join(P2.intervention.head(2)) + '\n')
        L += ['## A2 pick: rate and bursting toward healthy (mean gap closed, rate / burst rate / burst fraction, '
              'each capped at 1), 58 cells', '', md(P2), '']
        C = consistency(Sc)
        if len(C):
            C.to_csv(os.path.join(HERE, 'consistency.csv'), index=False, float_format='%.4g')
            L += ['## Q3. 58 -> 603 consistency, full state', '', md(C), '',
                  f'Sign flips 58 -> 603: {int(C.flip.sum())} of {len(C)}.', '']
            rs = [dict(intervention=iv, size=n, **{f: SYM[red[(f'x1.0_{n}', iv)][f]] for f in FEATS})
                  for iv in A2_FIXED for n in (58, 600)]
            L += ['Reduced state (x1.0, results/scaleup) signs for the same two, for reference:', '',
                  md(pd.DataFrame(rs)), '']
        W = sweetspot(runs)
        if len(W):
            W.to_csv(os.path.join(HERE, 'sweetspot.csv'), index=False, float_format='%.4g')
            L += ['## Q4. Sweet spot at 603 cells (PD - healthy)', '', md(W), '']
            fig_sweetspot(runs, W)
        # reduced gap values for the faint bars: survey scores (58, x1.45)
        sv = pd.read_csv(os.path.join(ROOT, 'results', 'gpe_openloop_F3', 'survey_F3b', 'survey_scores.csv'))
        red_su = {r.intervention: {'norm_beta': r.norm_beta_gap, 'ppc': r.ppc_gap, 'sync': r.sync_gap,
                                   'cv': r.cv_gap, 'burst_frac': r.bursts_gap, 'beta_frac': r.beta_frac_gap}
                  for _, r in sv.iterrows()}
        fig_interventions(Sc, red_su)
        fig_signs(T)
    open(os.path.join(HERE, 'summary_tables.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
