"""PD direction (sweeps/pd_direction_*.py): per-seed readouts and PD vs matched-healthy directions per package.

Readouts per run (t >= metrics_t0 = 500 ms):
  rate, rate_PVP, rate_PVN       mean firing rate (Hz)
  burst_rate (+ _PVP/_PVN)       bursts per s per cell (mean over cells)
  burst_frac (+ _PVP/_PVN)       share of spikes in bursts (all spikes pooled)
  intraburst_hz                  mean over bursts of (n - 1) / (last - first spike) (Hz)
  burst_len, burst_dur_ms        mean spikes per burst, mean burst duration
  Burst detector: network_metrics.find_bursts, unchanged: a run of >= 3 spikes with every ISI < 20 ms, flanked on both
  sides by pauses > 3 x the run's mean intra-run ISI (runs touching the first or last spike are not counted); a burst
  counts if its first spike is at t >= 500 ms.
  cv                             ISI CV, mean over cells with >= 3 spikes
  norm_beta                      rate-normalised mean pairwise beta (13-30 Hz) cross-power (results/edge_artefacts)
  sync                           mean pairwise correlation of 10 ms counts (network_metrics)
  ppc                            PPC_1 to the imposed GPe beta phase (network_metrics.beta_ppc); healthy runs have no
                                 imposed beta, so they are scored against the same seed's phase series of the step's
                                 reference PD run (chance level expected)
  g_gpe, g_ctx (+ _PVP/_PVN)     mean delivered GPe conductance per cell after depression, and mean cortical conductance
                                 per cell (arrivals delivered x conductance per arrival x peak-normalised kernel area), nS
  silent, below1                 cells with 0 spikes / < 1 Hz (either is a fail for the run)
Pass (per package, vs the matched healthy of the same seed): rate, burst_rate, burst_frac, norm_beta and sync all up in
every seed. Sizes are reported, not gated.

Usage: python results/pd_direction/analyze_direction.py
Outputs (results/pd_direction/): per_seed.csv, directions.csv, packages.csv, fig_directions.png
"""
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
sys.path.insert(0, os.path.join(ROOT, 'results', 'edge_artefacts'))
import network_metrics as NM  # noqa: E402
import rate_normalised as RN  # noqa: E402

OUT = os.path.join(ROOT, 'sweeps', 'out')
GABA_K = (0.4, 7.7)   # Exp2SynD kinetics of the GPe synapse (configs.F3_DATA_GPE)
GLUT_K = (1.0, 5.0)   # netParams 'glut'
PASS_FEATS = ['rate', 'burst_rate', 'burst_frac', 'norm_beta', 'sync']
REPORT_FEATS = ['rate_PVP', 'rate_PVN', 'burst_rate_PVP', 'burst_rate_PVN', 'burst_frac_PVP', 'burst_frac_PVN',
                'intraburst_hz', 'burst_len', 'burst_dur_ms', 'cv', 'ppc', 'beta_frac', 'g_gpe', 'g_ctx']

# (step, runs dir under sweeps/out, healthy label, [PD labels], PPC reference PD label). Missing runs are skipped.
STEPS = [
    ('1', 'pd_direction', 'healthy',
     ['G1', 'G1+G2', 'G1+G2+G3', 'G1+G2+G3+C2', 'G1+G2+G3+C2+C1_c0.1', 'G1+G2+G3+C2+C1_c0.2', 'G1+G2+G3+C2+C1_c0.4'], 'G1'),
]
if os.path.exists(os.path.join(HERE, 'steps_extra.json')):  # later steps register themselves here
    STEPS += [tuple(x) for x in json.load(open(os.path.join(HERE, 'steps_extra.json')))]


def area(t1, t2, dt=0.01):
    t = np.arange(0, 300, dt)
    k = np.exp(-t / t2) - np.exp(-t / t1)
    return (k / k.max()).sum() * dt


A_GABA, A_GLUT = area(*GABA_K), area(*GLUT_K)


def load(runs, lab, s):
    d = os.path.join(OUT, runs, f'{lab}_s{s}')
    if not os.path.exists(os.path.join(d, 'model_output_metrics.json')):
        return None
    return dict(np.load(os.path.join(d, 'model_output_spikes.npz'), allow_pickle=True)), \
        json.load(open(os.path.join(d, 'model_output_metrics.json')))


def bursts(d):
    t0, t1 = float(d['t0']), float(d['t1'])
    T = (t1 - t0) / 1000
    out, allB = {}, []
    for pop, typ in (('PVP_pop', 'PVP'), ('PVN_pop', 'PVN')):
        nb, ns, rates = 0, 0, []
        for g in d[f'gids_{pop}']:
            s = np.sort(d['spkt'][d['spkid'] == g])
            B = [b for b in NM.find_bursts(s) if b[0] >= t0]
            allB += B
            nb += sum(len(b) for b in B)
            ns += int((s >= t0).sum())
            rates.append(len(B) / T)
        out[f'burst_frac_{typ}'] = nb / ns if ns else np.nan
        out[f'burst_rate_{typ}'] = float(np.mean(rates))
        out[f'_nb_{typ}'], out[f'_ns_{typ}'], out[f'_n_{typ}'] = nb, ns, len(rates)
    nP, nN = out.pop('_n_PVP'), out.pop('_n_PVN')
    out['burst_rate'] = (out['burst_rate_PVP'] * nP + out['burst_rate_PVN'] * nN) / (nP + nN)
    ns = out.pop('_ns_PVP') + out.pop('_ns_PVN')
    out['burst_frac'] = (out.pop('_nb_PVP') + out.pop('_nb_PVN')) / ns if ns else np.nan
    out['intraburst_hz'] = float(np.mean([(len(b) - 1) / (b[-1] - b[0]) * 1000 for b in allB])) if allB else np.nan
    out['burst_len'] = float(np.mean([len(b) for b in allB])) if allB else np.nan
    out['burst_dur_ms'] = float(np.mean([b[-1] - b[0] for b in allB])) if allB else np.nan
    return out


def readouts(d, m, ref=None):
    t0, t1 = float(d['t0']), float(d['t1'])
    T = (t1 - t0) / 1000
    nP = len(d['gids_PVP_pop'])
    r = {}
    rates, cvs = [], []
    for g in list(d['gids_PVP_pop']) + list(d['gids_PVN_pop']):
        sp = np.sort(d['spkt'][(d['spkid'] == g) & (d['spkt'] >= t0)])
        rates.append(len(sp) / T)
        isi = np.diff(sp)
        cvs.append(isi.std() / isi.mean() if len(sp) >= 3 else np.nan)
    rates = np.array(rates)
    r.update(rate=rates.mean(), rate_PVP=rates[:nP].mean(), rate_PVN=rates[nP:].mean(), cv=np.nanmean(cvs),
             silent=int((rates == 0).sum()), below1=int((rates < 1).sum()), rate_min=rates.min(), rate_max=rates.max())
    r.update(bursts(d))
    s = RN.per_seed(d)
    r.update(norm_beta=s['norm_pair_all'], sync=m['sync_corr10ms'], beta_frac=m['beta_frac'])
    q = d
    if 'gpe_beta_phase' not in d or not np.any(d['gpe_in_burst']):
        if ref is not None:
            q = dict(d)
            ph, ib = ref['gpe_beta_phase'], ref['gpe_in_burst']
            tmax = min(len(ph) * float(ref['gpe_dt_ms']), t1)
            keep = q['spkt'] < tmax
            q.update(gpe_beta_phase=ph, gpe_in_burst=ib, spkt=q['spkt'][keep], spkid=q['spkid'][keep], t1=tmax)
        else:
            q = None
    r['ppc'] = NM.beta_ppc(q, n_shuffle=0)['ppc_mean'] if q is not None else np.nan
    if 'gpe_delivered_w_cell' in d:
        g = np.asarray(d['gpe_delivered_w_cell'], float) * A_GABA / float(d['gpe_dt_ms'])
        r.update(g_gpe=g.mean(), g_gpe_PVP=g[:nP].mean(), g_gpe_PVN=g[nP:].mean())
    if 'ctx_delivered_hz_cell' in d and 'ctx_unitary_nS' in d:
        g = np.asarray(d['ctx_delivered_hz_cell'], float) * float(np.ravel(d['ctx_unitary_nS'])[0]) * A_GLUT / 1000
        r.update(g_ctx=g.mean(), g_ctx_PVP=g[:nP].mean(), g_ctx_PVN=g[nP:].mean())
    r['config'] = str(d.get('config_name', ''))
    return r


def main():
    rows, dirs, pk = [], [], []
    cache = {}
    for step, runs, hl, pds, refl in STEPS:
        seeds = sorted({int(x.rsplit('_s', 1)[1]) for x in os.listdir(os.path.join(OUT, runs)) if '_s' in x and
                        x.rsplit('_s', 1)[1].isdigit()}) if os.path.isdir(os.path.join(OUT, runs)) else []
        data = {}
        for lab in [hl] + pds:
            for s in seeds:
                key = (runs, lab, s)
                if key not in cache:
                    x = load(runs, lab, s)
                    if x is None:
                        cache[key] = None
                        continue
                    ref = None
                    if lab == hl:
                        rx = load(runs, refl, s)
                        ref = rx[0] if rx else None
                    cache[key] = readouts(*x, ref=ref)
                if cache[key] is None:
                    continue
                data[(lab, s)] = cache[key]
                rows.append(dict(step=step, runs=runs, label=lab, role='healthy' if lab == hl else 'pd', seed=s, **cache[key]))
        for lab in pds:
            ss = [s for s in seeds if (lab, s) in data and (hl, s) in data]
            if not ss:
                continue
            flags = []
            for s in ss:
                for who in (lab, hl):
                    if data[(who, s)]['silent'] or data[(who, s)]['below1']:
                        flags.append(f'{who} s{s}: {data[(who, s)]["silent"]} silent, {data[(who, s)]["below1"]} < 1 Hz')
            ok = {}
            for k in PASS_FEATS + REPORT_FEATS:
                H = np.array([data[(hl, s)].get(k, np.nan) for s in ss], float)
                P = np.array([data[(lab, s)].get(k, np.nan) for s in ss], float)
                v = np.isfinite(H) & np.isfinite(P)
                up = int((P[v] > H[v]).sum())
                dirs.append(dict(step=step, package=lab, healthy_label=hl, feature=k, criterion=k in PASS_FEATS,
                                 healthy=np.nanmean(H), pd=np.nanmean(P), diff=np.nanmean(P - H),
                                 ratio=np.nanmean(P) / np.nanmean(H) if np.nanmean(H) else np.nan,
                                 seeds_up=up, n=int(v.sum())))
                if k in PASS_FEATS:
                    ok[k] = up == len(ss) and v.sum() == len(ss)
            hh = lambda k: np.nanmean([data[(hl, s)].get(k, np.nan) for s in ss])
            pp = lambda k: np.nanmean([data[(lab, s)].get(k, np.nan) for s in ss])
            pk.append(dict(step=step, package=lab, n=len(ss), passes=all(ok.values()) and not flags,
                           **{f'{k}_up': ok[k] for k in PASS_FEATS},
                           rate_h=hh('rate'), rate_pd=pp('rate'), burst_rate_h=hh('burst_rate'), burst_rate_pd=pp('burst_rate'),
                           burst_frac_h=hh('burst_frac'), burst_frac_pd=pp('burst_frac'), norm_beta_h=hh('norm_beta'),
                           norm_beta_pd=pp('norm_beta'), sync_h=hh('sync'), sync_pd=pp('sync'),
                           g_gpe_h=hh('g_gpe'), g_gpe_pd=pp('g_gpe'), g_ctx_h=hh('g_ctx'), g_ctx_pd=pp('g_ctx'),
                           flags='; '.join(flags)))
    P = pd.DataFrame(rows)
    P.to_csv(os.path.join(HERE, 'per_seed.csv'), index=False, float_format='%.5g')
    D = pd.DataFrame(dirs)
    D.to_csv(os.path.join(HERE, 'directions.csv'), index=False, float_format='%.5g')
    K = pd.DataFrame(pk)
    K.to_csv(os.path.join(HERE, 'packages.csv'), index=False, float_format='%.4g')
    pd.set_option('display.width', 250)
    pd.set_option('display.max_columns', 40)
    print(K.round(4).to_string(index=False))
    figure(P, D, K)


def figure(P, D, K):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    if K.empty:
        return
    labs = [(r.step, r.package) for r in K.itertuples()]
    fig, axs = plt.subplots(2, 1, figsize=(max(7, 0.55 * len(labs) + 2), 7), sharex=True)
    for ax, k, nm in ((axs[0], 'rate', 'rate'), (axs[1], 'burst_rate', 'burst rate (bursts/s/cell)')):
        for i, (st, lab) in enumerate(labs):
            hl = next(x[2] for x in STEPS if x[0] == st)
            runs = next(x[1] for x in STEPS if x[0] == st)
            Q = P[(P.step == st) & (P.runs == runs)]
            H = Q[Q.label == hl].set_index('seed')[k]
            Pd = Q[Q.label == lab].set_index('seed')[k]
            r = (Pd / H).dropna()
            passed = bool(K[(K.step == st) & (K.package == lab)].passes.iloc[0])
            col = '#00b894' if passed else '#c0392b'
            ax.scatter(np.full(len(r), i) + np.linspace(-0.12, 0.12, len(r)), r.values, s=18, color=col, zorder=3)
            ax.plot([i - 0.25, i + 0.25], [r.mean()] * 2, color='#2c3e50', lw=1.5)
        ax.axhline(1, color='#888', lw=0.8)
        ax.set_yscale('log')
        ax.set_ylabel(f'PD / healthy\n{nm}')
    axs[1].set_xticks(range(len(labs)))
    axs[1].set_xticklabels([f'{st}: {lab}' for st, lab in labs], rotation=60, ha='right', fontsize=7)
    axs[0].set_title('PD / matched healthy per seed (points); green = package passes all five directions', fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig_directions.png'), dpi=130)
    plt.close(fig)


if __name__ == '__main__':
    main()
