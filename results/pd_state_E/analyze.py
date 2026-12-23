"""PD state on configuration E (sweeps/pd_state_E.py): per-spike readouts, PD - healthy as paired per-seed differences.

Readouts (per seed; population value, per type where meaningful):
  norm_beta      rate-normalised beta: mean pairwise beta (13-30 Hz) cross-power of spike-count trains each divided by its
                 own mean = C_ij / (nu_i nu_j), all active pairs (results/edge_artefacts/rate_normalised.py); also a
                 profile along x (kernel 0.12) and per-type pair means (PV+ pairs, PV- pairs)
  ppc            PPC_1 magnitude to the imposed GPe beta phase, in-episode spikes only, across-episode estimator
                 (network_metrics.beta_ppc, no shuffles), mean over cells with a valid PPC; per type; profile
  beta_frac      13-30 Hz / 1-100 Hz power of the STN population spike train (and per type)
  sync           mean pairwise correlation of 10 ms counts (and per type)
  bursts         fraction of spikes in bursts (and per type; same detector as network_metrics)
  rate           PV+ / PV- mean rates
  num            absolute modulated output nu*m = mean rate x sqrt(df x norm_beta), df = 1000/512 Hz (and profile)
  raw (comparison only)  beta_pow (population-rate beta power, as in earlier tables), raw pairwise cross-power
Delivered input (log): GPe arrivals per cell per s and delivered GPe conductance (arrivals x per-arrival weight), by type.

Paired statistic per readout: d_s = PD_s - healthy_s (same input seed); reported as mean(d) / SE(d), SE = sd/sqrt(n).
Seeds where a readout is NaN in either state are dropped from that pair (n reported).
PPC exception: healthy beta episodes are rare (0.5 Hz x 0.15 s), so on 3 s runs most healthy seeds have no valid per-seed
PPC (< 2 episodes with spikes per cell). PPC is therefore compared UNPAIRED: each PD seed against the healthy PPC pooled
over all healthy seeds (across-episode PPC_1 with spikes pooled per cell, as in results/ctx_topography); SE = SE of the PD
seeds only (the pooled healthy value has no seed SE). Rows are marked paired = False.
With --healthy-ppc LABEL (e.g. E_healthy20: same seeds, 20 s), PPC is instead PAIRED per seed against that label's per-seed
PPC (paired = True, reference 'healthy20'); seeds where either PPC is NaN are dropped (n reported).
Flags: profile bins with n_eff < 8 are flagged; population values use all cells (n = 58; PV+ 12, PV- 46).

Usage: python results/pd_state_E/analyze.py [--out phaseA] [--healthy E_healthy] [--pd E_P0_uniform E_P0_graded ...]
Outputs (results/pd_state_E/<out>/): per_seed.csv, paired.csv, profiles.json, profiles.png, delivered.csv
"""
import argparse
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

POS = NM.PROFILE_POSITIONS
DF = 1000 / 512
FLAG = 8.0
RUNS = os.path.join(ROOT, 'sweeps', 'out', 'pd_state_E')


def load(label, seed):
    d = os.path.join(RUNS, f'{label}_s{seed}')
    if not os.path.exists(os.path.join(d, 'model_output_metrics.json')):
        return None
    return dict(np.load(os.path.join(d, 'model_output_spikes.npz'))), json.load(open(os.path.join(d, 'model_output_metrics.json')))


def burst_frac_by_type(d):
    t0 = float(d['t0'])
    out = {}
    for pop in NM.STN_POPS:
        nb = ns = 0
        for g in d[f'gids_{pop}']:
            s = np.sort(d['spkt'][d['spkid'] == g])
            nb += sum(len(b) for b in NM.find_bursts(s) if b[0] >= t0)
            ns += (s >= t0).sum()
        out[pop] = nb / ns if ns else np.nan
    return out


def readouts(d, m):
    s = RN.per_seed(d)
    q = NM.beta_ppc(d, n_shuffle=0)
    T = (float(d['t1']) - float(d['t0'])) / 1000
    isP = s['isP']
    bt = burst_frac_by_type(d)
    rate_all = float(s['rate'].mean())
    r = dict(config=str(d.get('config_name', 'D')),
             norm_beta=s['norm_pair_all'], norm_beta_PVP=s['norm_pair_PVP'], norm_beta_PVN=s['norm_pair_PVN'],
             ppc=q['ppc_mean'], ppc_PVP=q['ppc_PVP'], ppc_PVN=q['ppc_PVN'], ppc_n_valid=q['n_valid'],
             beta_frac=m['beta_frac'], beta_frac_PVP=m['beta_frac_PVP_pop'], beta_frac_PVN=m['beta_frac_PVN_pop'],
             sync=m['sync_corr10ms'], sync_PVP=m['sync_PVP_pop'], sync_PVN=m['sync_PVN_pop'],
             bursts=m['frac_spikes_in_bursts'], bursts_PVP=bt['PVP_pop'], bursts_PVN=bt['PVN_pop'],
             rate_PVP=m['rate_PVP_pop'], rate_PVN=m['rate_PVN_pop'],
             num=rate_all * np.sqrt(max(s['norm_pair_all'], 0) * DF),
             num_PVP=float(s['rate'][isP].mean()) * np.sqrt(max(s['norm_pair_PVP'], 0) * DF),
             num_PVN=float(s['rate'][~isP].mean()) * np.sqrt(max(s['norm_pair_PVN'], 0) * DF),
             raw_beta_pow=m['beta_pow'], raw_pair_all=s['raw_pair_all'], raw_pair_PVP=s['raw_pair_PVP'], raw_pair_PVN=s['raw_pair_PVN'])
    # delivered GPe input (log): arrivals per cell per s and conductance (nS per s) by type
    if 'gpe_arrivals_cell' in d:
        a = np.asarray(d['gpe_arrivals_cell'], float) / T
        w = np.asarray(d['gpe_weight_cell_nS'], float) if 'gpe_weight_cell_nS' in d else np.full(len(a), np.nan)
        for typ, msk in (('PVP', isP), ('PVN', ~isP)):
            r[f'gpe_arr_hz_{typ}'] = float(a[msk].mean())
            r[f'gpe_g_nS_per_s_{typ}'] = float((a * w)[msk].mean())
    prof = dict(norm=s['norm_prof'], num=s['rate_prof_all'] * np.sqrt(np.clip(s['norm_prof'], 0, None) * DF),
                ppc=np.array(q['profile_ppc']), neff=s['neff'], ppc_neff=np.array(q['profile_ppc_n_eff']),
                raw=s['raw_prof'], rate=s['rate_prof_all'])
    return r, prof


PRIMARY = ['norm_beta', 'ppc', 'beta_frac', 'sync', 'bursts', 'rate_PVP', 'rate_PVN', 'num']
PER_TYPE = ['norm_beta_PVP', 'norm_beta_PVN', 'ppc_PVP', 'ppc_PVN', 'beta_frac_PVP', 'beta_frac_PVN', 'sync_PVP', 'sync_PVN',
            'bursts_PVP', 'bursts_PVN', 'num_PVP', 'num_PVN']
RAW = ['raw_beta_pow', 'raw_pair_all', 'raw_pair_PVP', 'raw_pair_PVN']


def paired(H, P, keys, Hpool=None):
    rows = []
    for k in keys:
        if Hpool is not None and k in Hpool:  # unpaired: PD seeds vs pooled healthy
            v = np.array([P[s][k] for s in P if np.isfinite(P[s][k])])
            n = len(v)
            se = v.std(ddof=1) / np.sqrt(n) if n > 1 else np.nan
            d = v.mean() - Hpool[k]
            rows.append(dict(readout=k, n=n, paired=False, healthy=Hpool[k], pd=v.mean(), diff=d, se=se,
                             z=d / se if n > 1 and se > 0 else np.nan, rel_pct=100 * d / abs(Hpool[k])))
            continue
        seeds = [s for s in P if s in H and np.isfinite(P[s][k]) and np.isfinite(H[s][k])]
        d = np.array([P[s][k] - H[s][k] for s in seeds])
        n = len(d)
        se = d.std(ddof=1) / np.sqrt(n) if n > 1 else np.nan
        rows.append(dict(readout=k, n=n, paired=True, healthy=np.mean([H[s][k] for s in seeds]) if n else np.nan,
                         pd=np.mean([P[s][k] for s in seeds]) if n else np.nan, diff=d.mean() if n else np.nan, se=se,
                         z=d.mean() / se if n > 1 and se > 0 else np.nan,
                         rel_pct=100 * d.mean() / abs(np.mean([H[s][k] for s in seeds])) if n else np.nan))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default='phaseA')
    ap.add_argument('--healthy', default='E_healthy')
    ap.add_argument('--pd', nargs='+', default=['E_P0_uniform', 'E_P0_graded'])
    ap.add_argument('--seeds', default='1,2,3,4,5,6,7,8')
    ap.add_argument('--healthy-ppc', default=None, help='label of long healthy runs for a paired per-seed PPC')
    ap.add_argument('--runs', default=None, help='sweep output directory (default sweeps/out/pd_state_E)')
    ap.add_argument('--ppc-ref-pd', action='store_true',
                    help='healthy has no imposed beta (configuration F): score the --healthy-ppc spikes against the SAME '
                         "seed's PD beta phase and episode series (first PD label), over the PD run's length")
    a = ap.parse_args()
    global RUNS
    if a.runs:
        RUNS = os.path.abspath(a.runs)
    seeds = [int(x) for x in a.seeds.split(',')]
    out = os.path.join(HERE, a.out)
    os.makedirs(out, exist_ok=True)
    per, profs = [], {}
    data = {}
    for lab in [a.healthy] + a.pd:
        data[lab] = {}
        for s in seeds:
            x = load(lab, s)
            if x is None:
                print(f'missing {lab} s{s}')
                continue
            r, p = readouts(*x)
            data[lab][s] = r
            profs[(lab, s)] = p
            per.append(dict(label=lab, seed=s, **r))
    pd.DataFrame(per).to_csv(os.path.join(out, 'per_seed.csv'), index=False, float_format='%.5g')
    configs = sorted({r['config'] for r in per})
    H = data[a.healthy]
    hp = NM.beta_ppc([load(a.healthy, s)[0] for s in seeds if s in H], n_shuffle=0)
    Hpool = dict(ppc=hp['ppc_mean'], ppc_PVP=hp['ppc_PVP'], ppc_PVN=hp['ppc_PVN'])
    Hpool_prof, Hpool_neff = np.array(hp['profile_ppc']), np.array(hp['profile_ppc_n_eff'])
    print(f"healthy PPC pooled over {len(H)} seeds: all {Hpool['ppc']:.4f}, PV+ {Hpool['ppc_PVP']:.4f}, PV- {Hpool['ppc_PVN']:.4f} "
          f"(valid cells {hp['n_valid']}); per-seed valid: {sum(np.isfinite(H[s]['ppc']) for s in H)}/{len(H)}")
    H20 = {}
    if a.healthy_ppc:
        for s in seeds:
            x = load(a.healthy_ppc, s)
            if x is None:
                print(f'missing {a.healthy_ppc} s{s}')
                continue
            if a.ppc_ref_pd:
                ref = load(a.pd[0], s)
                if ref is None:
                    print(f'missing {a.pd[0]} s{s} (PPC reference)')
                    continue
                d0 = dict(x[0])
                ph, ib = ref[0]['gpe_beta_phase'], ref[0]['gpe_in_burst']
                tmax = len(ph) * float(ref[0]['gpe_dt_ms'])
                keep = d0['spkt'] < tmax
                d0.update(gpe_beta_phase=ph, gpe_in_burst=ib, spkt=d0['spkt'][keep], spkid=d0['spkid'][keep], t1=tmax)
                x = (d0, x[1])
            q = NM.beta_ppc(x[0], n_shuffle=0)
            H20[s] = dict(ppc=q['ppc_mean'], ppc_PVP=q['ppc_PVP'], ppc_PVN=q['ppc_PVN'], prof=np.array(q['profile_ppc']))
            per.append(dict(label=a.healthy_ppc, seed=s, ppc=q['ppc_mean'], ppc_PVP=q['ppc_PVP'], ppc_PVN=q['ppc_PVN'], ppc_n_valid=q['n_valid']))
        print(f"healthy PPC from {a.healthy_ppc}: per-seed valid {sum(np.isfinite(v['ppc']) for v in H20.values())}/{len(H20)}, "
              f"mean {np.nanmean([v['ppc'] for v in H20.values()]):.4f}")
        pd.DataFrame(per).to_csv(os.path.join(out, 'per_seed.csv'), index=False, float_format='%.5g')
    rows, pjson = [], {'positions': POS.tolist(), 'config': configs}
    for lab in a.pd:
        P = data[lab]
        for grp, keys in (('primary', PRIMARY), ('per_type', PER_TYPE), ('raw (comparison only)', RAW)):
            if H20 and grp != 'raw (comparison only)':
                Hp = {**{s: dict(H[s]) for s in H}}
                for s in Hp:
                    for k in ('ppc', 'ppc_PVP', 'ppc_PVN'):
                        Hp[s][k] = H20[s][k] if s in H20 else np.nan
                rws = paired(Hp, P, keys)
                for r in rws:
                    if r['readout'].startswith('ppc'):
                        r['reference'] = 'healthy20'
            else:
                rws = paired(H, P, keys, Hpool)
            for r in rws:
                rows.append(dict(pd_state=lab, group=grp, **r))
        # profiles: paired per-seed differences along x
        ss = [s for s in P if s in H]
        for k in ('norm', 'num', 'ppc', 'raw'):
            if k == 'ppc' and H20:  # paired with the 20 s healthy run of the same seed
                D = np.array([profs[(lab, s)][k] - H20[s]['prof'] for s in P if s in H20])
            elif k == 'ppc':  # unpaired: PD seed profiles minus the pooled healthy profile
                D = np.array([profs[(lab, s)][k] - Hpool_prof for s in P])
            else:
                D = np.array([profs[(lab, s)][k] - profs[(a.healthy, s)][k] for s in ss])
            ne = np.mean([profs[(lab, s)]['ppc_neff' if k == 'ppc' else 'neff'] for s in ss], 0)
            se = np.nanstd(D, 0, ddof=1) / np.sqrt(np.isfinite(D).sum(0))
            pjson[f'{lab}|{k}'] = dict(diff=np.nanmean(D, 0).tolist(), se=se.tolist(), n_eff=ne.tolist(), flag=(ne < FLAG).tolist(),
                                       pd=np.mean([profs[(lab, s)][k] for s in ss], 0).tolist(),
                                       healthy=((np.nanmean([H20[s]['prof'] for s in H20], 0) if H20 else Hpool_prof) if k == 'ppc' else np.mean([profs[(a.healthy, s)][k] for s in ss], 0)).tolist(),
                                       paired=k != 'ppc' or bool(H20))
    df = pd.DataFrame(rows)
    df.insert(0, 'config', '+'.join(configs))
    df.to_csv(os.path.join(out, 'paired.csv'), index=False, float_format='%.5g')
    json.dump(pjson, open(os.path.join(out, 'profiles.json'), 'w'))
    dl = pd.DataFrame(per)
    dcols = [c for c in dl.columns if c.startswith('gpe_')]
    if dcols:
        dl.groupby('label')[dcols].agg(['mean', 'std']).to_csv(os.path.join(out, 'delivered.csv'), float_format='%.4g')
    figure(pjson, a.pd, out, configs)
    pd.set_option('display.width', 220)
    print(f'configuration(s): {configs}')
    print(df[df.group != 'per_type'].round(5).to_string(index=False))
    print(df[df.group == 'per_type'].round(5).to_string(index=False))
    if dcols:
        print(dl.groupby('label')[dcols].mean().round(2).to_string())


def figure(pj, labels, out, configs):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ks = [('norm', 'rate-normalised beta C/(ν_iν_j), PD − healthy'), ('ppc', 'PPC magnitude, PD − healthy'),
          ('num', 'ν·m (Hz), PD − healthy'), ('raw', 'raw cross-power, PD − healthy (comparison)')]
    fig, ax = plt.subplots(1, 4, figsize=(18, 4))
    for a_, (k, t) in zip(ax, ks):
        for lab in labels:
            p = pj[f'{lab}|{k}']
            y, se, fl = np.array(p['diff']), np.array(p['se']), np.array(p['flag'])
            l, = a_.plot(POS, y, '-', label=lab)
            a_.fill_between(POS, y - se, y + se, color=l.get_color(), alpha=0.2)
            a_.plot(POS[fl], y[fl], 'o', color='tab:red', ms=3)
        a_.axhline(0, color='0.6', lw=0.8)
        a_.set_title(t, fontsize=9)
        a_.set_xlabel('STN axis (red: n_eff < 8)')
    ax[0].legend(fontsize=7)
    fig.suptitle(f'configuration {"+".join(configs)}: paired PD − healthy (mean ± SE over seeds)', fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'profiles.png'), dpi=110)


if __name__ == '__main__':
    main()
