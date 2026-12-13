"""F3 analysis (combined corner: data GPe unitary + short-term depression + anatomical placement), new working rule:
direction of PD changes and of channel-modulation effects, seed-consistency counts, loose rates.

  main    F3 PD (10 s, sustained beta) vs F3 healthy (3 s) and healthy20 (PPC), seeds 1-5; the same pipeline on F2c
          seeds 1-5 as the reference. Per-spike readouts from results/pd_state_E/analyze.py (norm_beta, PPC, sync,
          beta_frac, bursts, rates); ISI CV (mean over cells, 0.5 s onward), silent cells, delivered GPe conductance
          (after depression, logged per step by stn_inputs) and cortical conductance, relative to the resting
          conductance (~12 nS, resting_conductance.csv).
          Direction check: d_s = PD_s - healthy_s; a feature is consistent if >= 4 of 5 seeds have the expected sign
          (rate +, norm_beta +, PPC +, sync +, CV -, bursts +).
  survey  each intervention (3 s, PD) vs untreated F3 PD (3 s) of the same seed: d_s = interv_s - untreated_s; "toward
          healthy" if sign(d_s) = sign(healthy - PD) of the main comparison (mean over seeds). Seed count toward healthy;
          verdict toward (>= 4/5), away (<= 1/5), mixed otherwise. Rate change = mean over seeds of the all-cell rate
          change (%). Compared with v2 Table 6 (results/rescue_v2/gap_table.csv: gap > 0 = toward healthy) on the shared
          readouts: beta (norm_beta vs v2 beta power), beta fraction, synchrony, bursts, rate-change sign.

  attrib  (F3b only) rate-direction attribution, PD 3 s, seeds 1-5: untreated F3b PD, PD with GPe->STN synapse scale 1.0,
          PD without depression at a unitary conductance matched to the F3b healthy mean GPe conductance; each vs F3b
          healthy (3 s; PPC from healthy20). The healthy, healthy20 and untreated PD runs are symlinked into the
          attribution run folder. Reports the direction check per condition, PD/healthy rate ratio and delivered GPe
          conductance.

Usage: python results/gpe_openloop_F3/analyze_F3.py main|survey|attrib [F3|F3b]   (outputs main/, survey/ for F3; main_F3b/,
survey_F3b/ for F3b. F3b: required directions are norm_beta, PPC, sync; rate, CV and bursting are reported only)
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
ANALYZE = os.path.join(ROOT, 'results', 'pd_state_E', 'analyze.py')
SEEDS = [1, 2, 3, 4, 5]
G_REST = 12.0  # nS, resting input conductance (resting_conductance.csv)
FEATS = [('rate', +1), ('norm_beta', +1), ('ppc', +1), ('sync', +1), ('cv', -1), ('bursts', +1)]
CORE = ['norm_beta', 'ppc', 'sync', 'cv', 'bursts']
MODEL = sys.argv[2] if len(sys.argv) > 2 else 'F3'
REQUIRED = CORE if MODEL == 'F3' else ['norm_beta', 'ppc', 'sync']
EXTRA = ['beta_frac']


def area(t1, t2, dt=0.01):
    t = np.arange(0, 200, dt)
    k = np.exp(-t / t2) - np.exp(-t / t1)
    return (k / k.max()).sum() * dt


def run_dir(runs, lab, s):
    return os.path.join(ROOT, runs, f'{lab}_s{s}')


def extras(runs, lab, s, gaba_area, ctx_w_nS):
    p = os.path.join(run_dir(runs, lab, s), 'model_output_spikes.npz')
    if not os.path.exists(p):
        return None
    d = np.load(p)
    t0, t1 = float(d['t0']), float(d['t1'])
    out = {}
    cvs, rates = {}, {}
    for typ in ('PVP', 'PVN'):
        cv, r = [], []
        for g in d[f'gids_{typ}_pop']:
            sp = np.sort(d['spkt'][(d['spkid'] == g) & (d['spkt'] >= t0)])
            r.append(len(sp) / ((t1 - t0) / 1000))
            isi = np.diff(sp)
            cv.append(isi.std() / isi.mean() if len(sp) >= 3 else np.nan)
        cvs[typ], rates[typ] = np.array(cv), np.array(r)
    allr = np.concatenate([rates['PVP'], rates['PVN']])
    out.update(rate=allr.mean(), cv=np.nanmean(np.concatenate([cvs['PVP'], cvs['PVN']])), cv_PVP=np.nanmean(cvs['PVP']),
               cv_PVN=np.nanmean(cvs['PVN']), silent=int((allr == 0).sum()), below1=int((allr < 1).sum()))
    if 'gpe_delivered_w_cell' in d.files:
        g = d['gpe_delivered_w_cell'] * gaba_area / float(d['gpe_dt_ms'])
        out.update(g_gpe=g.mean(), g_gpe_PVP=g[:12].mean(), g_gpe_PVN=g[12:].mean())
    elif 'gpe_arrivals_cell' in d.files and 'gpe_weight_cell_nS' in d.files:  # fixed weight (F2c): arrivals x weight
        g = d['gpe_arrivals_cell'] / ((t1 - t0) / 1000) * d['gpe_weight_cell_nS'] * gaba_area / 1000
        out.update(g_gpe=g.mean(), g_gpe_PVP=g[:12].mean(), g_gpe_PVN=g[12:].mean())
    if 'ctx_rate' in d.files:
        cr = d['ctx_rate'][int(t0):int(t1)].mean()  # arrivals per cell per s
        out['g_ctx'] = cr * ctx_w_nS * area(1.0, 5.0) / 1000
    return out


def per_spike(runs, out, healthy, pds, h20=None):
    cmd = [sys.executable, ANALYZE, '--runs', os.path.join(ROOT, runs), '--out', os.path.relpath(out, os.path.dirname(ANALYZE)),
           '--healthy', healthy, '--pd', *pds, '--seeds', ','.join(map(str, SEEDS))]
    if h20:
        cmd += ['--healthy-ppc', h20, '--ppc-ref-pd']
    with open(out + '.log', 'w') as fh:
        subprocess.run(cmd, check=True, stdout=fh, stderr=subprocess.STDOUT, cwd=ROOT)
    return pd.read_csv(os.path.join(out, 'per_seed.csv'))


def table(runs, out, healthy, pds, h20, gaba_area, ctx_w):
    os.makedirs(out, exist_ok=True)
    ps = per_spike(runs, out, healthy, pds, h20)
    rows = []
    for lab in [healthy] + pds:
        for s in SEEDS:
            e = extras(runs, lab, s, gaba_area, ctx_w)
            if e is None:
                continue
            r = ps[(ps.label == lab) & (ps.seed == s)]
            base = r.iloc[0].to_dict() if len(r) else {}
            base = {k: v for k, v in base.items() if k not in ('label', 'seed')}
            if h20 and lab == healthy:  # PPC of the healthy state = healthy20 scored on the PD phase series
                q = ps[(ps.label == h20) & (ps.seed == s)]
                base['ppc'] = q.ppc.iloc[0] if len(q) else np.nan
            rows.append(dict(label=lab, seed=s, **base, **e))
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(out, 'per_seed_all.csv'), index=False, float_format='%.5g')
    return T


def directions(T, healthy, pd_lab):
    rows = []
    for k, sgn in FEATS + [(x, +1) for x in EXTRA]:
        H = T[T.label == healthy].set_index('seed')[k]
        P = T[T.label == pd_lab].set_index('seed')[k]
        d = (P - H).dropna()
        n_exp = int((np.sign(d) == sgn).sum())
        rows.append(dict(feature=k, expected='+' if sgn > 0 else '-', healthy=H.mean(), pd=P.mean(), diff=d.mean(),
                         se=d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else np.nan, n=len(d), seeds_expected=n_exp,
                         consistent=(n_exp >= 4) if k not in EXTRA else None, required=k in REQUIRED))
    return pd.DataFrame(rows)


def main_cmp():
    sys.path.insert(0, os.path.join(ROOT, 'src'))
    import configs
    gA = area(0.4, 7.7)
    out_rows = []
    cw = 0.8 * configs.F3_CTX_SCALE if MODEL == 'F3' else configs.F3B_CTX['ctx_unitary_nS']
    sub = 'main' if MODEL == 'F3' else f'main_{MODEL}'
    for name, runs, H, P, H20, ga, cw in (
            (MODEL, f'sweeps/out/gpe_{MODEL}', f'{MODEL}_healthy', f'{MODEL}_PD_sustained', f'{MODEL}_healthy20', gA, cw),
            ('F2c (seeds 1-5)', 'sweeps/out/gpe_F2c', 'F2c_healthy', 'F2c_PD_sustained', 'F2c_healthy20', area(2.0, 8.0), 0.8 * 0.82)):
        out = os.path.join(HERE, sub, name.split()[0])
        T = table(runs, out, H, [P], H20, ga, cw)
        D = directions(T, H, P)
        D.insert(0, 'model', name)
        out_rows.append(D)
        print(f'\n== {name}: PD vs healthy, per-seed d = PD - healthy')
        print(D.round(4).to_string(index=False))
        g = T.groupby('label')[[c for c in ('rate', 'cv', 'silent', 'below1', 'g_gpe', 'g_gpe_PVP', 'g_gpe_PVN', 'g_ctx',
                                            'rate_PVP', 'rate_PVN') if c in T]].mean()
        g['g_syn_over_rest'] = (g.get('g_gpe', 0) + g.get('g_ctx', 0)) / G_REST
        print(g.round(3).to_string())
        g.to_csv(os.path.join(out, 'conductance_rates.csv'), float_format='%.4g')
    pd.concat(out_rows).to_csv(os.path.join(HERE, sub, 'directions.csv'), index=False, float_format='%.5g')


SURVEY = ['hcn0.75', 'hcn0.5', 'hcn0', 'kir0.8', 'kir0.5', 'kir0', 'cat0.9', 'cat0.8', 'kv31x1.1', 'kv31x1.3', 'kv31x1.5',
          'hcn0.5_kv31x1.3', 'cat0.9_kv31x1.3', 'kir0.8_kv31x1.3']
V2MAP = {'norm_beta': 'gap_beta_pow', 'beta_frac': 'gap_beta_frac', 'sync': 'gap_sync', 'bursts': 'gap_bursts'}


def survey():
    sys.path.insert(0, os.path.join(ROOT, 'src'))
    import configs
    runs, U = f'sweeps/out/gpe_{MODEL}_survey', f'{MODEL}_PD_untreated'
    out = os.path.join(HERE, 'survey' if MODEL == 'F3' else f'survey_{MODEL}')
    cw = 0.8 * configs.F3_CTX_SCALE if MODEL == 'F3' else configs.F3B_CTX['ctx_unitary_nS']
    done = [lab for lab in SURVEY if all(os.path.exists(os.path.join(run_dir(runs, lab, s), 'model_output_metrics.json'))
                                         for s in SEEDS)]  # chunked launches: score the finished interventions
    T = table(runs, out, U, done, None, area(0.4, 7.7), cw)
    Dm = pd.read_csv(os.path.join(HERE, 'main' if MODEL == 'F3' else f'main_{MODEL}', 'directions.csv'))
    Dm = Dm[Dm.model == MODEL].set_index('feature')
    toward = {k: np.sign(Dm.loc[k, 'healthy'] - Dm.loc[k, 'pd']) for k in Dm.index}
    v2 = pd.read_csv(os.path.join(ROOT, 'results', 'rescue_v2', 'gap_table.csv')).set_index('label')
    Ut = T[T.label == U].set_index('seed')
    rows, diffs = [], []
    for lab in SURVEY:
        X = T[T.label == lab].set_index('seed')
        if X.empty:
            continue
        r = dict(intervention=lab, n=len(X), silent=int(X.silent.sum()),
                 rate_change_pct=100 * np.mean((X.rate - Ut.rate.loc[X.index]) / Ut.rate.loc[X.index]),
                 rate_PVP=X.rate_PVP.mean(), rate_PVN=X.rate_PVN.mean())
        for k, _ in FEATS[1:] + [(x, +1) for x in EXTRA]:
            d = (X[k] - Ut[k].loc[X.index]).dropna()
            nt = int((np.sign(d) == toward[k]).sum())
            r[f'{k}_toward'] = f'{nt}/{len(d)}'
            r[f'{k}_verdict'] = 'toward' if nt >= 4 else ('away' if nt <= len(d) - 4 else 'mixed')
            r[f'{k}_diff'] = d.mean()
            r[f'{k}_gap'] = d.mean() / (Dm.loc[k, 'healthy'] - Dm.loc[k, 'pd'])  # fraction of the PD->healthy gap closed (v2 scale)
        if lab in v2.index:
            v = v2.loc[lab]
            for k, col in V2MAP.items():
                f3 = r[f'{k}_verdict']
                v2dir = 'toward' if v[col] > 0 else 'away'
                if f3 != 'mixed' and f3 != v2dir:
                    diffs.append(dict(intervention=lab, feature=k, F3=f3 + f' ({r[k + "_toward"]}, gap {r[k + "_gap"]:+.3f})', v2=f'{v2dir} (gap {v[col]:+.2f})'))
                elif f3 == 'mixed':
                    diffs.append(dict(intervention=lab, feature=k, F3=f'mixed ({r[k + "_toward"]}, gap {r[k + "_gap"]:+.3f})', v2=f'{v2dir} (gap {v[col]:+.2f})'))
            if np.sign(r['rate_change_pct']) != np.sign(v['rate_change_pct']) and abs(r['rate_change_pct']) > 2:
                diffs.append(dict(intervention=lab, feature='rate', F3=f"{r['rate_change_pct']:+.0f}%", v2=f"{v['rate_change_pct']:+.0f}%"))
            r['v2_rate_change_pct'] = v['rate_change_pct']
        else:
            r['v2_rate_change_pct'] = np.nan
        rows.append(r)
    S = pd.DataFrame(rows)
    S.to_csv(os.path.join(out, 'survey_scores.csv'), index=False, float_format='%.4g')
    pd.DataFrame(diffs).to_csv(os.path.join(out, 'v2_differences.csv'), index=False)
    pd.set_option('display.width', 250)
    cols = ['intervention', 'rate_change_pct', 'v2_rate_change_pct', 'silent'] + [f'{k}_toward' for k in CORE + EXTRA] + [f'{k}_gap' for k in CORE + EXTRA]
    print(S[cols].round(1).to_string(index=False))
    print('\ndirection differs from v2 Table 6 (or F3 mixed):')
    print(pd.DataFrame(diffs).to_string(index=False))
    print('\nuntreated:', Ut[['rate', 'rate_PVP', 'rate_PVN', 'cv', 'bursts', 'norm_beta', 'ppc', 'sync']].mean().round(4).to_dict())


ATTRIB = ['F3b_PD_untreated', 'F3b_PD_scale1', 'F3b_PD_nostd_matched']


def attrib():
    sys.path.insert(0, os.path.join(ROOT, 'src'))
    import configs
    runs = 'sweeps/out/gpe_F3b_attrib'
    for src, lab in (('sweeps/out/gpe_F3b', 'F3b_healthy'), ('sweeps/out/gpe_F3b', 'F3b_healthy20'),
                     ('sweeps/out/gpe_F3b_survey', 'F3b_PD_untreated')):
        for s in SEEDS:
            dst = run_dir(runs, lab, s)
            if not os.path.lexists(dst):
                os.symlink(os.path.relpath(run_dir(src, lab, s), os.path.dirname(dst)), dst)
    out = os.path.join(HERE, 'attrib_F3b')
    T = table(runs, out, 'F3b_healthy', ATTRIB, 'F3b_healthy20', area(0.4, 7.7), configs.F3B_CTX['ctx_unitary_nS'])
    H = T[T.label == 'F3b_healthy'].set_index('seed')
    allD, summ = [], []
    for lab in ATTRIB:
        D = directions(T, 'F3b_healthy', lab)
        D.insert(0, 'condition', lab)
        allD.append(D)
        P = T[T.label == lab].set_index('seed')
        ratio = (P.rate / H.rate.loc[P.index]).dropna()
        summ.append(dict(condition=lab, n=len(P), rate_pd=P.rate.mean(), rate_healthy=H.rate.loc[P.index].mean(),
                         rate_ratio=ratio.mean(), rate_ratio_min=ratio.min(), rate_ratio_max=ratio.max(),
                         rate_PVP=P.rate_PVP.mean(), rate_PVN=P.rate_PVN.mean(), g_gpe_pd=P.g_gpe.mean(),
                         g_gpe_healthy=H.g_gpe.loc[P.index].mean(), silent=int(P.silent.sum()), below1=int(P.below1.sum()),
                         **{f'{k}_seeds': f"{int(D.set_index('feature').loc[k, 'seeds_expected'])}/{len(P)}"
                            for k in ('rate', 'norm_beta', 'ppc', 'sync', 'cv', 'bursts')}))
    D, S = pd.concat(allD), pd.DataFrame(summ)
    D.to_csv(os.path.join(out, 'directions.csv'), index=False, float_format='%.5g')
    S.to_csv(os.path.join(out, 'attribution.csv'), index=False, float_format='%.4g')
    pd.set_option('display.width', 250)
    print(D.round(4).to_string(index=False))
    print(S.round(3).to_string(index=False))


if __name__ == '__main__':
    {'main': main_cmp, 'survey': survey, 'attrib': attrib}[sys.argv[1]]()
