"""Scale-up analysis (PRELIMINARY, single wiring per size): F3b with the GPe->STN PD synapse scale x1.0.

Runs: sweeps/out/scaleup/N<n>_<cond>_s<seed> (cond: healthy, PD, hcn0.5, kv31x1.3); timing runs in sweeps/out/scaleup_timing.
Readouts per run (all t >= t0):
  by type (PV+, PV-, all): rate, ISI CV (mean over cells with >= 3 spikes), fraction of spikes in bursts
    (network_metrics.find_bursts);
  norm_beta: rate-normalised pairwise beta cross-power (13-30 Hz) of 1 ms count trains each divided by its own mean
    (as results/pd_state_E): mean over a random subsample of <= 5000 active pairs (all pairs if fewer); the exact
    all-pairs value (weighted-sum-minus-autos estimator, results/edge_artefacts/rate_normalised.py) is kept as a check;
  sync: mean pairwise correlation of 10 ms counts on the same kind of subsample (<= 5000 pairs of cells with non-zero
    count variance); the exact all-pairs value (computed in the run, model_output_metrics.json) as a check;
  beta_frac: from the run's metrics (population spike train);
  PPC (PD runs): across-episode PPC_1 to the imposed GPe beta phase (network_metrics.beta_ppc, no shuffles);
  axis profiles (kernel 0.12, positions 0.05..0.95): rate, norm_beta (exact estimator), PPC; n_eff < 8 flagged.
Scoring:
  PD vs healthy at each N: d_s = PD_s - healthy_s (same seed), seeds in the expected direction (rate +, norm_beta +,
    sync +, CV -, bursts +; required: norm_beta, sync; PPC is PD only, reported with its seed range).
  Interventions at each N where run: d_s = intervention_s - PD_s; toward healthy if sign(d_s) = sign(healthy - PD) at
    that N (mean over seeds); PPC: lower = toward healthy (no imposed-beta locking in healthy). Verdict with 3 seeds:
    toward = 3/3, away = 0/3, mixed otherwise; gap = mean d / (healthy - PD) (PPC: mean d / (0 - PD)).
Wall time: per run, NetPyNE's 'Total time' in run.log (4 parallel jobs in production, 2 in the timing runs).

Usage: python results/scaleup/analyze_scaleup.py
Outputs (results/scaleup/): per_run.csv, directions.csv, interventions.csv, timing.csv, profiles.json,
  fig1_directions.png, fig2_profiles.png, fig3_interventions.png, fig4_walltime.png
"""
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.signal import csd, welch

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
import network_metrics as NM  # noqa: E402

RUNS = os.path.join(ROOT, 'sweeps', 'out', 'scaleup')
TIMING_RUNS = os.path.join(ROOT, 'sweeps', 'out', 'scaleup_timing')
CACHE = os.path.join(HERE, 'per_run')
POS = NM.PROFILE_POSITIONS
K = NM.PROFILE_KERNEL
FLAG = 8.0
BETA = (13, 30)
MAX_PAIRS = 5000
LABEL = 'PRELIMINARY, single wiring per size'
EXPECTED = {'rate': +1, 'norm_beta': +1, 'sync': +1, 'cv': -1, 'bursts': +1, 'beta_frac': +1}
REQUIRED = ['norm_beta', 'sync']
INTERVENTIONS = ['hcn0.5', 'kv31x1.3']
RUN_RE = re.compile(r'N(\d+)_(.+)_s(\d+)$')


def sample_pairs(idx, rng):
    n = len(idx)
    total = n * (n - 1) // 2
    if total <= MAX_PAIRS:
        i, j = np.triu_indices(n, 1)
    else:
        i = rng.integers(0, n, 3 * MAX_PAIRS)
        j = rng.integers(0, n, 3 * MAX_PAIRS)
        keep = i < j
        pr = np.unique(np.stack([i[keep], j[keep]], 1), axis=0)
        pr = pr[rng.permutation(len(pr))[:MAX_PAIRS]]
        i, j = pr[:, 0], pr[:, 1]
    return idx[i], idx[j]


def analyse_run(path):
    d = dict(np.load(os.path.join(path, 'model_output_spikes.npz')))
    m = json.load(open(os.path.join(path, 'model_output_metrics.json')))
    t0, t1 = float(d['t0']), float(d['t1'])
    T = (t1 - t0) / 1000
    nP = len(d['gids_PVP_pop'])
    gids = np.concatenate([d['gids_PVP_pop'], d['gids_PVN_pop']])
    nC = len(gids)
    isP = np.arange(nC) < nP
    axis = np.asarray(d['axis'], float)
    keep = d['spkt'] >= t0
    spk, spkt = d['spkid'][keep], d['spkt'][keep]
    pos = {g: k for k, g in enumerate(gids)}
    cidx = np.array([pos.get(g, -1) for g in spk])
    ok = cidx >= 0
    cidx, spkt = cidx[ok], spkt[ok]
    order = np.lexsort((spkt, cidx))
    cidx, spkt = cidx[order], spkt[order]
    bounds = np.searchsorted(cidx, np.arange(nC + 1))
    rate, cv, nb, ns = np.zeros(nC), np.full(nC, np.nan), np.zeros(nC), np.zeros(nC)
    # bursts use the whole train (as network_metrics); spikes before t0 are only context, so re-read them per cell
    spkAll, spktAll = d['spkid'], d['spkt']
    allIdx = np.array([pos.get(g, -1) for g in spkAll])
    oA = np.lexsort((spktAll, allIdx))
    allIdx, spktAll = allIdx[oA], spktAll[oA]
    bA = np.searchsorted(allIdx, np.arange(nC + 1))
    for c in range(nC):
        s = spkt[bounds[c]:bounds[c + 1]]
        rate[c] = len(s) / T
        if len(s) >= 3:
            isi = np.diff(s)
            cv[c] = isi.std() / isi.mean()
        sa = spktAll[bA[c]:bA[c + 1]]
        nb[c] = sum(len(b) for b in NM.find_bursts(sa) if b[0] >= t0)
        ns[c] = len(s)
    out = dict(n_cells=nC, n_PVP=int(nP), silent=int((rate == 0).sum()), below1=int((rate < 1).sum()),
               beta_frac=m['beta_frac'], sync_exact=m['sync_corr10ms'], max_rate=float(rate.max()))
    for typ, msk in (('all', np.ones(nC, bool)), ('PVP', isP), ('PVN', ~isP)):
        sfx = '' if typ == 'all' else f'_{typ}'
        out[f'rate{sfx}'] = float(rate[msk].mean())
        out[f'cv{sfx}'] = float(np.nanmean(cv[msk]))
        out[f'bursts{sfx}'] = float(nb[msk].sum() / ns[msk].sum()) if ns[msk].sum() else np.nan
    # 1 ms trains, rate-normalised
    X = np.zeros((nC, int(round(t1 - t0))), np.float32)
    b = np.clip(np.floor(spkt - t0).astype(int), 0, X.shape[1] - 1)
    np.add.at(X, (cidx, b), 1.0)
    mu = X.mean(1)
    act = mu > 0
    Y = np.where(act[:, None], X / np.where(act, mu, 1)[:, None], 0.0).astype(np.float32)
    nper = min(512, X.shape[1])
    fB = None

    def bandp(x):
        nonlocal fB
        f, P = welch(x - x.mean(-1, keepdims=True), fs=1000, nperseg=nper, axis=-1)
        fB = (f >= BETA[0]) & (f <= BETA[1])
        return P[..., fB].sum(-1)
    autoY = bandp(Y)

    def pair_mean(w):  # exact all-pairs weighted mean of the pairwise beta cross-power
        if (w > 0).sum() < 2:
            return np.nan
        wn = w / w.sum()
        return float((bandp(wn @ Y) - (wn ** 2) @ autoY) / (1 - (wn ** 2).sum()))
    rng = np.random.default_rng(12345)
    for typ, msk in (('all', np.ones(nC, bool)), ('PVP', isP), ('PVN', ~isP)):
        sfx = '' if typ == 'all' else f'_{typ}'
        out[f'norm_beta_exact{sfx}'] = pair_mean((msk & act).astype(float))
        I, J = sample_pairs(np.flatnonzero(msk & act), rng)
        vals = []
        for k in range(0, len(I), 1000):
            f, C = csd(Y[I[k:k + 1000]] - Y[I[k:k + 1000]].mean(1, keepdims=True),
                       Y[J[k:k + 1000]] - Y[J[k:k + 1000]].mean(1, keepdims=True), fs=1000, nperseg=nper, axis=-1)
            vals.append(C[:, (f >= BETA[0]) & (f <= BETA[1])].real.sum(1))
        vals = np.concatenate(vals) if vals else np.array([])
        out[f'norm_beta{sfx}'] = float(vals.mean()) if len(vals) else np.nan
        out[f'n_pairs_beta{sfx}'] = int(len(vals))
    # 10 ms count correlation on a pair subsample
    nb10 = X.shape[1] // 10
    X10 = X[:, :nb10 * 10].reshape(nC, nb10, 10).sum(2)
    sd = X10.std(1)
    Z = (X10 - X10.mean(1, keepdims=True)) / np.where(sd > 0, sd, 1)[:, None]
    for typ, msk in (('all', np.ones(nC, bool)), ('PVP', isP), ('PVN', ~isP)):
        sfx = '' if typ == 'all' else f'_{typ}'
        I, J = sample_pairs(np.flatnonzero(msk & (sd > 0)), rng)
        out[f'sync{sfx}'] = float((Z[I] * Z[J]).mean(1).mean()) if len(I) else np.nan
        out[f'n_pairs_sync{sfx}'] = int(len(I))
    # PPC (only meaningful with beta episodes: PD)
    prof = {}
    if np.asarray(d['gpe_in_burst']).any():
        q = NM.beta_ppc(d, n_shuffle=0)
        out.update(ppc=q['ppc_mean'], ppc_PVP=q['ppc_PVP'], ppc_PVN=q['ppc_PVN'], ppc_n_valid=q['n_valid'])
        prof['ppc'], prof['ppc_neff'] = q['profile_ppc'], q['profile_ppc_n_eff']
    else:
        out.update(ppc=np.nan, ppc_PVP=np.nan, ppc_PVN=np.nan, ppc_n_valid=0)
    W = np.exp(-(axis[None, :] - POS[:, None]) ** 2 / (2 * K ** 2))
    prof['rate'] = ((W @ rate) / W.sum(1)).tolist()
    prof['norm_beta'] = [pair_mean(np.exp(-(axis - x) ** 2 / (2 * K ** 2)) * act) for x in POS]
    prof['neff'] = (W * act).sum(1).tolist()
    if 'stn_in_degree' in d:
        out['stn_in_degree'] = float(np.mean(d['stn_in_degree']))
    return out, prof


def wall_time(path):
    """'Total time' printed by NetPyNE in run.log (start of the run to the end of analysis); the config files of a
    sweep are all written at launch, so file times would include the queue wait."""
    log = os.path.join(path, 'run.log')
    if not os.path.exists(log):
        return np.nan
    txt = open(log, errors='replace').read().replace('\r', '\n')
    m = re.findall(r'Total time = ([0-9.]+) s', txt)
    return float(m[-1]) if m else np.nan


def collect():
    os.makedirs(CACHE, exist_ok=True)
    rows, profs = [], {}
    for path in sorted(glob.glob(os.path.join(RUNS, 'N*_s*'))):
        mt = RUN_RE.match(os.path.basename(path))
        if not mt or not os.path.exists(os.path.join(path, 'model_output_metrics.json')):
            continue
        n_nom, cond, seed = int(mt.group(1)), mt.group(2), int(mt.group(3))
        cache = os.path.join(CACHE, os.path.basename(path) + '.json')
        if os.path.exists(cache) and os.path.getmtime(cache) > os.path.getmtime(os.path.join(path, 'model_output_metrics.json')):
            c = json.load(open(cache))
            out, prof = c['out'], c['prof']
        else:
            print('analysing', os.path.basename(path), flush=True)
            out, prof = analyse_run(path)
            json.dump(dict(out=out, prof=prof), open(cache, 'w'), default=float)
        rows.append(dict(N=n_nom, cond=cond, seed=seed, wall_s=wall_time(path), **out))
        profs[(n_nom, cond, seed)] = prof
    return pd.DataFrame(rows), profs


def directions(R):
    rows = []
    for n in sorted(R.N.unique()):
        H = R[(R.N == n) & (R.cond == 'healthy')].set_index('seed')
        P = R[(R.N == n) & (R.cond == 'PD')].set_index('seed')
        seeds = sorted(set(H.index) & set(P.index))
        for k, sgn in EXPECTED.items():
            d = (P.loc[seeds, k] - H.loc[seeds, k]).dropna()
            rows.append(dict(N=n, feature=k, expected='+' if sgn > 0 else '-', healthy=H.loc[seeds, k].mean(),
                             pd=P.loc[seeds, k].mean(), diff=d.mean(), n=len(d), seeds_expected=int((np.sign(d) == sgn).sum()),
                             required=k in REQUIRED))
        if len(P):
            rows.append(dict(N=n, feature='ppc (PD only)', expected='>0', healthy=np.nan, pd=P.ppc.mean(), diff=np.nan,
                             n=int(P.ppc.notna().sum()), seeds_expected=int((P.ppc > 0).sum()), required=False))
    return pd.DataFrame(rows)


def interventions(R, D):
    rows = []
    for n in sorted(R.N.unique()):
        P = R[(R.N == n) & (R.cond == 'PD')].set_index('seed')
        Dn = D[D.N == n].set_index('feature')
        for iv in INTERVENTIONS:
            X = R[(R.N == n) & (R.cond == iv)].set_index('seed')
            if X.empty:
                continue
            seeds = sorted(set(X.index) & set(P.index))
            r = dict(N=n, intervention=iv, n=len(seeds),
                     rate_change_pct=float(np.mean((X.loc[seeds, 'rate'] - P.loc[seeds, 'rate']) / P.loc[seeds, 'rate']) * 100),
                     silent=int(X.silent.sum()))
            for k in ['norm_beta', 'sync', 'ppc', 'cv', 'bursts', 'beta_frac']:
                d = (X.loc[seeds, k] - P.loc[seeds, k]).dropna()
                if k == 'ppc':
                    tow = -1.0  # healthy has no imposed-beta locking: lower PPC = toward healthy
                    gapden = -P.loc[seeds, 'ppc'].mean()
                else:
                    tow = np.sign(Dn.loc[k, 'healthy'] - Dn.loc[k, 'pd'])
                    gapden = Dn.loc[k, 'healthy'] - Dn.loc[k, 'pd']
                nt = int((np.sign(d) == tow).sum())
                r[f'{k}_toward'] = f'{nt}/{len(d)}'
                r[f'{k}_verdict'] = 'toward' if nt == len(d) else ('away' if nt == 0 else 'mixed')
                r[f'{k}_gap'] = float(d.mean() / gapden) if gapden else np.nan
            rows.append(r)
    return pd.DataFrame(rows)


def timing():
    rows = []
    for base, kind in ((TIMING_RUNS, 'timing (1 s, 2 parallel jobs)'), (RUNS, 'production (3 s, 4 parallel jobs)')):
        for path in sorted(glob.glob(os.path.join(base, 'N*_s*'))):
            mt = RUN_RE.match(os.path.basename(path))
            w = wall_time(path)
            if not mt or not np.isfinite(w):
                continue
            sim_s = 1.0 if base == TIMING_RUNS else 3.0
            cfgp = os.path.join(path, 'cfg_run.py')
            dur = re.search(r"duration'?\]?\s*=\s*([0-9.]+)", open(cfgp).read()) if os.path.exists(cfgp) else None
            if dur:
                sim_s = float(dur.group(1)) / 1000
            rows.append(dict(kind=kind, N=int(mt.group(1)), cond=mt.group(2), seed=int(mt.group(3)), sim_s=sim_s, wall_s=w,
                             wall_per_sim_s=w / sim_s))
    return pd.DataFrame(rows)


def figures(R, D, I, Tm, profs):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    Ns = sorted(R.N.unique())
    # 1: direction table across N
    feats = list(EXPECTED) + ['ppc (PD only)']
    fig, ax = plt.subplots(figsize=(1.6 + 1.3 * len(Ns), 0.5 * len(feats) + 1.2))
    M = np.full((len(feats), len(Ns)), np.nan)
    for a, f in enumerate(feats):
        for b, n in enumerate(Ns):
            r = D[(D.N == n) & (D.feature == f)]
            if len(r) and r.n.iloc[0]:
                M[a, b] = r.seeds_expected.iloc[0] / r.n.iloc[0]
                req = ' *' if r.required.iloc[0] else ''
                ax.text(b, a, f"{r.seeds_expected.iloc[0]}/{r.n.iloc[0]}{req}\n{r.healthy.iloc[0]:.3g} → {r.pd.iloc[0]:.3g}"
                        if f != 'ppc (PD only)' else f"{r.seeds_expected.iloc[0]}/{r.n.iloc[0]}\nPD {r.pd.iloc[0]:.3g}",
                        ha='center', va='center', fontsize=7)
    ax.imshow(M, cmap='RdYlGn', vmin=0, vmax=1, aspect='auto')
    ax.set_xticks(range(len(Ns)), [f'N = {n}' for n in Ns])
    ax.set_yticks(range(len(feats)), [f"{f} ({EXPECTED.get(f, 0):+d})" if f in EXPECTED else f for f in feats])
    ax.set_title(f'PD vs healthy: seeds in the expected direction (* required)\n{LABEL}', fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig1_directions.png'), dpi=150)
    plt.close(fig)
    # 2: axis profiles at the largest N
    nL = max(n for n in Ns if not R[(R.N == n) & (R.cond == 'PD')].empty and not R[(R.N == n) & (R.cond == 'healthy')].empty)
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.4))
    for ax, key, ttl in zip(axs, ['rate', 'norm_beta', 'ppc'], ['rate (Hz)', 'normalised beta (exact)', 'PPC (PD)']):
        for cond, col in (('healthy', 'tab:blue'), ('PD', 'tab:red')):
            P = [profs[k][key] for k in profs if k[0] == nL and k[1] == cond and key in profs[k]]
            if not P:
                continue
            P = np.array(P, float)
            neff = np.mean([profs[k]['ppc_neff' if key == 'ppc' else 'neff'] for k in profs if k[0] == nL and k[1] == cond and key in profs[k]], 0)
            ax.plot(POS, np.nanmean(P, 0), color=col, label=f'{cond} (n = {len(P)} seeds)')
            ax.fill_between(POS, np.nanmin(P, 0), np.nanmax(P, 0), color=col, alpha=0.2)
            fl = np.asarray(neff) < FLAG
            if fl.any():
                ax.plot(POS[fl], np.nanmean(P, 0)[fl], 'kx')
        ax.set_xlabel('STN axis (x: n_eff < 8)')
        ax.set_title(ttl, fontsize=9)
        ax.legend(fontsize=7)
    fig.suptitle(f'Axis profiles at N = {nL} (mean, band = seed range); {LABEL}', fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig2_profiles.png'), dpi=150)
    plt.close(fig)
    # 3: intervention directions at 600 vs 58
    if len(I):
        keys = ['norm_beta', 'ppc', 'sync', 'beta_frac', 'cv', 'bursts']
        fig, axs = plt.subplots(1, len(INTERVENTIONS), figsize=(5.5 * len(INTERVENTIONS), 3.6), sharey=True)
        for ax, iv in zip(np.atleast_1d(axs), INTERVENTIONS):
            sub = I[I.intervention == iv]
            w = 0.8 / max(1, len(sub))
            for k, (_, r) in enumerate(sub.iterrows()):
                vals = [r[f'{f}_gap'] for f in keys]
                xs = np.arange(len(keys)) + (k - (len(sub) - 1) / 2) * w
                ax.bar(xs, vals, w, label=f"N = {r.N} (rate {r.rate_change_pct:+.0f}%)")
                for x, f, v in zip(xs, keys, vals):
                    ax.text(x, v, r[f'{f}_toward'], ha='center', va='bottom' if v >= 0 else 'top', fontsize=6)
            ax.axhline(0, color='k', lw=0.6)
            ax.set_xticks(range(len(keys)), keys, rotation=30, fontsize=8)
            ax.set_title(iv, fontsize=9)
            ax.legend(fontsize=7)
        np.atleast_1d(axs)[0].set_ylabel('fraction of PD→healthy gap closed\n(> 0 toward healthy; labels: seeds toward)')
        fig.suptitle(f'Interventions vs untreated PD (scale x1.0 state); {LABEL}', fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, 'fig3_interventions.png'), dpi=150)
        plt.close(fig)
    # 4: wall time against N
    if len(Tm):
        fig, ax = plt.subplots(figsize=(5, 3.8))
        for kind, mk in (('timing (1 s, 2 parallel jobs)', 'o'), ('production (3 s, 4 parallel jobs)', 's')):
            S = Tm[Tm.kind == kind]
            if len(S):
                ax.scatter(S.N, S.wall_per_sim_s, marker=mk, label=kind, alpha=0.7)
        S = Tm.groupby('N').wall_per_sim_s.median()
        if len(S) >= 2:
            p = np.polyfit(np.log(S.index.values), np.log(S.values), 1)
            xx = np.geomspace(min(S.index) * 0.8, 4000, 50)
            ax.plot(xx, np.exp(np.polyval(p, np.log(xx))), 'k--', lw=0.8, label=f'fit: wall ∝ N^{p[0]:.2f}')
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel('STN cells (N)')
        ax.set_ylabel('wall time per simulated second (s)')
        ax.set_title(f'Wall time (4-core container); {LABEL}', fontsize=8)
        ax.legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, 'fig4_walltime.png'), dpi=150)
        plt.close(fig)


def main():
    R, profs = collect()
    R.to_csv(os.path.join(HERE, 'per_run.csv'), index=False, float_format='%.5g')
    D = directions(R) if len(R) else pd.DataFrame()
    D.to_csv(os.path.join(HERE, 'directions.csv'), index=False, float_format='%.5g')
    I = interventions(R, D) if len(D) else pd.DataFrame()
    I.to_csv(os.path.join(HERE, 'interventions.csv'), index=False, float_format='%.4g')
    Tm = timing()
    Tm.to_csv(os.path.join(HERE, 'timing.csv'), index=False, float_format='%.4g')
    json.dump({f'{k[0]}|{k[1]}|{k[2]}': v for k, v in profs.items()}, open(os.path.join(HERE, 'profiles.json'), 'w'), default=float)
    pd.set_option('display.width', 250)
    cols = ['N', 'cond', 'seed', 'n_cells', 'silent', 'below1', 'rate', 'rate_PVP', 'rate_PVN', 'cv', 'bursts', 'norm_beta',
            'norm_beta_exact', 'sync', 'sync_exact', 'ppc', 'beta_frac', 'stn_in_degree', 'wall_s']
    print(R[[c for c in cols if c in R]].round(4).to_string(index=False))
    print(D.round(4).to_string(index=False))
    if len(I):
        print(I.round(3).to_string(index=False))
    print(Tm.round(1).to_string(index=False))
    if len(D):
        figures(R, D, I, Tm, profs)


if __name__ == '__main__':
    main()
