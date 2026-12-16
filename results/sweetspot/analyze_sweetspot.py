"""Sweet-spot test (results/sweetspot): axis profiles of ABSOLUTE vs per-spike beta measures.

Runs: sweeps/out/sweetspot/N<n>_<state>_<placement>_<topo>[tag]_s<seed> (spec sweeps/sweetspot.py, sweetspot_s5.py).
All readouts use t >= t0 (500 ms). Profiles: Gaussian kernel sigma 0.12 at positions 0.05..0.95 (step 0.05), the same
kernel and positions as every earlier profile (network_metrics.PROFILE_*). n_eff = sum of kernel weights over the cells
entering a measure (all cells, or one type); any position with n_eff < 8 is flagged.

Measures (per position x, weights w_i = exp(-(a_i - x)^2 / 2 sigma^2)):
  raw_beta    weighted mean pairwise beta (13-30 Hz) cross-power of the RAW 1 ms trains X_i in Hz (not rate-normalised;
              Welch nperseg 512, summed over the band bins; Hz^2). Exact all-pairs estimator: power of the
              weighted sum minus the weighted auto terms, divided by the pair weight (as norm_beta). For two cells with
              rates nu_i, nu_j and normalised cross-power c_ij, raw = nu_i nu_j c_ij, so raw ~ nu^2 x norm_beta locally.
  norm_beta   the same on rate-normalised trains Y_i = X_i / mean(X_i) (per-spike; identical to the scale-up profile).
  m           per-cell beta modulation loading: c_i = beta cross-power of Y_i with the leave-one-out mean of all other
              cells' Y; m_i = c_i / sqrt(B), B = all-pairs mean norm_beta of the run. Under one common beta source with
              cell loadings m_i (c_ij = m_i m_j) this gives c_i = m_i mean(m) and B = mean(m)^2, so m_i is the loading and
              the local mean of m_i m_j is norm_beta: m ~ sqrt(norm_beta). If B <= 0 (no network-shared beta; can
              happen in healthy runs) m = 0 by definition (flag m_set_zero in per_run.csv).
  nu_m        absolute modulated output: per-cell nu_i x m_i, kernel-averaged (Hz x sqrt(normalised beta power)).
  raw_beta_lfp, nu_m_lfp
              LFP-like sum: the per-cell profile x density (cells per unit axis length at x, kernel estimate), i.e.
              the total from the cells near x rather than the average per cell. raw_beta_lfp2 = raw_beta x density^2:
              sensitivity variant, since the power of a summed signal grows with the number of cell PAIRS.
  nu_m_ppc    PD only: nu_i x 2 sqrt(max(PPC_i, 0)) (PPC_1 to the imposed GPe beta phase; for nu(phi) = nu (1 + m cos phi),
              the spike vector strength is m/2 and PPC ~ (m/2)^2). Cross-check of nu_m.
  rate        kernel-weighted mean rate, all cells and per type (rate_PVP, rate_PVN; type n_eff reported).
  ppc         PD only: kernel-weighted mean PPC (network_metrics.beta_ppc, no shuffles).
  geometry    n_eff (cells per position), pvp_neff, pvp_frac = pvp_neff / n_eff (PV+ fraction of neurons),
              density / pvp_density = kernel density estimate (cells per unit axis length) of all / PV+ cells;
              also counts in 12 equal axis bins.
PD - healthy difference profiles (raw_beta, nu_m): per seed (same seed = same wiring and input seed), then mean +- sd.
Maximum of each seed-mean profile: position (model axis), position relative to the PV+ density peak of that condition
(x - x_pv), value / profile mean, value at the dorsal end (0.95) / max, interior (max not at 0.05 or 0.95) or edge;
seeds consistent if every seed's argmax lies within 0.10 of the seed-mean argmax and on the same side (interior/edge).
Match (sweet-spot criterion of the task): every seed's maximum interior AND in 0.55-0.85.

Orientation: model x = 1 is labelled dorsolateral. This is a LABELLING ASSUMPTION resting on Jeon et al. 2022's verbal
placement of PV+ neurons in the dorsolateral and middle STN, not a result.

Usage: python results/sweetspot/analyze_sweetspot.py [--approx]   (--approx: S1 preview from results/scaleup/profiles.json)
"""
import argparse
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
sys.path.insert(0, os.path.join(ROOT, 'sweeps'))
import network_metrics as NM  # noqa: E402

RUNS = os.path.join(ROOT, 'sweeps', 'out', 'sweetspot')
CACHE = os.path.join(HERE, 'per_run')
POS = NM.PROFILE_POSITIONS
K = NM.PROFILE_KERNEL
FLAG = 8.0
BETA = (13, 30)
NPER = 512
MATCH = (0.55, 0.85)
RUN_RE = re.compile(r'N(\d+)_(healthy|PD)_([a-z]+)_(T\d[a-z]?)(.*)_s(\d+)$')
DIFF_MEASURES = ['raw_beta', 'nu_m', 'raw_beta_lfp', 'nu_m_lfp', 'raw_beta_lfp2']
MEASURES = ['raw_beta', 'nu_m', 'raw_beta_lfp', 'nu_m_lfp', 'raw_beta_lfp2', 'nu_m_ppc', 'nu_sqrtbeta', 'rate', 'rate_PVP', 'rate_PVN', 'norm_beta', 'm', 'ppc',
            'n_eff', 'pvp_frac', 'pvp_density', 'density']


def kern(axis, x):
    return np.exp(-(np.asarray(axis)[None, :] - np.asarray(x)[:, None]) ** 2 / (2 * K ** 2))


def geometry(axis, isP):
    W = kern(axis, POS)
    n_eff = W.sum(1)
    pvp = (W * isP).sum(1)
    norm = np.sqrt(2 * np.pi) * K
    edges = np.linspace(0, 1, 13)
    return dict(n_eff=n_eff, pvp_neff=pvp, pvp_frac=pvp / n_eff, density=n_eff / norm, pvp_density=pvp / norm,
                bin_counts=np.histogram(axis, edges)[0].tolist(), bin_counts_pvp=np.histogram(axis[isP], edges)[0].tolist())


def analyse_run(path):
    d = dict(np.load(os.path.join(path, 'model_output_spikes.npz')))
    t0, t1 = float(d['t0']), float(d['t1'])
    T = (t1 - t0) / 1000
    nP = len(d['gids_PVP_pop'])
    gids = np.concatenate([d['gids_PVP_pop'], d['gids_PVN_pop']])
    nC = len(gids)
    isP = np.arange(nC) < nP
    axis = np.asarray(d['axis'], float)
    pos = {g: k for k, g in enumerate(gids)}
    keep = d['spkt'] >= t0
    cidx = np.array([pos.get(g, -1) for g in d['spkid'][keep]])
    spkt = d['spkt'][keep]
    ok = cidx >= 0
    cidx, spkt = cidx[ok], spkt[ok]
    nb = int(round(t1 - t0))
    X = np.zeros((nC, nb), np.float32)
    np.add.at(X, (cidx, np.clip(np.floor(spkt - t0).astype(int), 0, nb - 1)), 1.0)
    rate = X.sum(1) / T
    mu = X.mean(1)
    act = mu > 0
    Y = np.where(act[:, None], X / np.where(act, mu, 1)[:, None], 0.0).astype(np.float32)
    nper = min(NPER, nb)

    def bandp(x):
        f, P = welch(x - x.mean(-1, keepdims=True), fs=1000, nperseg=nper, axis=-1)
        return P[..., (f >= BETA[0]) & (f <= BETA[1])].sum(-1)
    X *= 1000.0  # spikes per 1 ms bin -> Hz, so raw_beta is in Hz^2
    autoX, autoY = bandp(X), bandp(Y)

    def pair_mean(Z, auto, w):
        if (w > 0).sum() < 2:
            return np.nan
        wn = w / w.sum()
        return float((bandp(wn @ Z) - (wn ** 2) @ auto) / (1 - (wn ** 2).sum()))
    B = pair_mean(Y, autoY, act.astype(float))
    # per-cell cross-power with the leave-one-out population mean of Y
    S = Y[act].sum(0)
    c = np.full(nC, np.nan)
    ia = np.flatnonzero(act)
    for k in range(0, len(ia), 200):
        I = ia[k:k + 200]
        f, C = csd(Y[I] - Y[I].mean(1, keepdims=True), (S - S.mean())[None, :], fs=1000, nperseg=nper, axis=-1)
        cr = C[:, (f >= BETA[0]) & (f <= BETA[1])].real.sum(1)
        c[I] = (cr - autoY[I]) / (len(ia) - 1)
    # B <= 0 (no beta shared across the network, healthy runs): no common beta source, m = 0 by definition
    m = c / np.sqrt(B) if B > 0 else np.zeros(nC)
    m[~act] = 0.0
    out = dict(n_cells=nC, n_PVP=int(nP), silent=int((rate == 0).sum()), below1=int((rate < 1).sum()),
               rate=float(rate.mean()), rate_PVP=float(rate[isP].mean()), rate_PVN=float(rate[~isP].mean()),
               norm_beta_all=B, m_set_zero=bool(B <= 0), raw_beta_all=pair_mean(X, autoX, act.astype(float)),
               m_PVP=float(np.nanmean(m[isP])), m_PVN=float(np.nanmean(m[~isP])),
               nu_m_PVP=float(np.nanmean((rate * m)[isP])), nu_m_PVN=float(np.nanmean((rate * m)[~isP])))
    W = kern(axis, POS)
    wmean = lambda v, msk=None: ((W * (msk if msk is not None else 1)) @ np.nan_to_num(v)) / (W * (msk if msk is not None else 1)).sum(1)
    prof = {k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in geometry(axis, isP).items()}
    prof['rate'] = wmean(rate).tolist()
    prof['rate_PVP'] = wmean(rate, isP).tolist()
    prof['rate_PVN'] = wmean(rate, ~isP).tolist()
    prof['pvn_neff'] = (W * ~isP).sum(1).tolist()
    prof['norm_beta'] = [pair_mean(Y, autoY, w * act) for w in W]
    prof['raw_beta'] = [pair_mean(X, autoX, w * act) for w in W]
    prof['m'] = wmean(m).tolist()
    prof['nu_m'] = wmean(rate * m).tolist()
    prof['nu_m_PVP'] = wmean(rate * m, isP).tolist()
    prof['nu_m_PVN'] = wmean(rate * m, ~isP).tolist()
    prof['nu_sqrtbeta'] = (np.array(prof['rate']) * np.sqrt(np.clip(prof['norm_beta'], 0, None))).tolist()
    if np.asarray(d.get('gpe_in_burst', [False])).any():
        q = NM.beta_ppc(d, n_shuffle=0)
        ppc = np.array(q['ppc_cell'])
        v = np.isfinite(ppc)
        out.update(ppc=q['ppc_mean'], ppc_PVP=q['ppc_PVP'], ppc_PVN=q['ppc_PVN'])
        prof['ppc'] = q['profile_ppc']
        mp = 2 * np.sqrt(np.clip(np.nan_to_num(ppc), 0, None))
        prof['nu_m_ppc'] = (((W * v) @ (rate * mp)) / (W * v).sum(1)).tolist()
    prof['axis'] = axis.tolist()
    prof['isP'] = isP.astype(int).tolist()
    return out, prof


def collect():
    os.makedirs(CACHE, exist_ok=True)
    rows, profs = [], {}
    for path in sorted(glob.glob(os.path.join(RUNS, 'N*_s*'))):
        mt = RUN_RE.match(os.path.basename(path))
        mf = os.path.join(path, 'model_output_metrics.json')
        if not mt or not os.path.exists(mf):
            continue
        n, state, pl, topo, tag, seed = mt.groups()
        cache = os.path.join(CACHE, os.path.basename(path) + '.json')
        if os.path.exists(cache) and os.path.getmtime(cache) > os.path.getmtime(mf):
            cc = json.load(open(cache))
        else:
            print('analysing', os.path.basename(path), flush=True)
            o, p = analyse_run(path)
            cc = dict(out=o, prof=p, config_name=json.load(open(mf))['config_name'])
            json.dump(cc, open(cache, 'w'))
        cond = f'N{n}_{pl}_{topo}{tag}'
        rows.append(dict(cond=cond, N=int(n), state=state, placement=pl, topo=topo, tag=tag, seed=int(seed),
                         config_name=cc['config_name'], **cc['out']))
        p = cc['prof']
        # LFP-like sums (derived here, not cached): per-cell profile x cells per unit axis length (kernel density);
        # raw_beta_lfp2 = x density^2 (summed-signal power of pairwise cross terms grows with the number of PAIRS)
        dens = np.asarray(p['density'])
        p['raw_beta_lfp'] = (np.asarray(p['raw_beta']) * dens).tolist()
        p['nu_m_lfp'] = (np.asarray(p['nu_m']) * dens).tolist()
        p['raw_beta_lfp2'] = (np.asarray(p['raw_beta']) * dens ** 2).tolist()
        profs[(cond, state, int(seed))] = p
    # T3b changes the PD cortex only: healthy T3b == healthy T1 (same configuration), so T3b's PD - healthy uses the
    # healthy run of the matching T1 condition and seed (S2-LFP rerun)
    for (c, st, sd) in list(profs):
        h = re.sub(r'_T3b(_p\d+)?', '_T1', c)
        if 'T3b' in c and st == 'PD' and (c, 'healthy', sd) not in profs and (h, 'healthy', sd) in profs:
            profs[(c, 'healthy', sd)] = profs[(h, 'healthy', sd)]
    return pd.DataFrame(rows), profs


def peak_stats(P, x_pv, xs=POS):
    """P: seeds x positions. Maximum of the seed mean and per seed."""
    P = np.asarray(P, float)
    mean = np.nanmean(P, 0)
    i = int(np.nanargmax(mean))
    per = [float(xs[int(np.nanargmax(p))]) for p in P if np.isfinite(p).any()]
    xm = float(xs[i])
    edge = lambda x: x <= xs[0] + 1e-9 or x >= xs[-1] - 1e-9
    consistent = all(abs(x - xm) <= 0.10 + 1e-9 and edge(x) == edge(xm) for x in per)
    sd_end = np.nanstd(P[:, -1] - P[:, i]) if len(P) > 1 else np.nan
    return dict(x_max=xm, x_rel_pv=round(xm - x_pv, 3), max_over_mean=float(mean[i] / np.nanmean(mean)),
                end_over_max=float(mean[-1] / mean[i]), dorsal_over_ventral=float(mean[-1] / mean[0]),
                where='edge' if edge(xm) else 'interior', seed_argmax=per, seeds_consistent=consistent,
                drop_to_end_sd=float((mean[i] - mean[-1]) / sd_end) if sd_end and np.isfinite(sd_end) and sd_end > 0 else np.nan,
                match=bool(all(not edge(x) and MATCH[0] <= x <= MATCH[1] for x in per)))


def neff_for(measure, prof):
    if measure in ('rate_PVP', 'nu_m_PVP'):
        return np.asarray(prof['pvp_neff'])
    if measure in ('rate_PVN', 'nu_m_PVN'):
        return np.asarray(prof['pvn_neff'])
    return np.asarray(prof['n_eff'])


def summarise(df, profs):
    rows, curves = [], {}
    for cond in sorted(df.cond.unique()):
        seeds = sorted(df[df.cond == cond].seed.unique())
        for state in ('PD', 'healthy', 'PD-healthy'):
            ms = MEASURES + ['nu_m_PVP', 'nu_m_PVN'] if state != 'PD-healthy' else DIFF_MEASURES
            for meas in ms:
                P, nf, pvx = [], [], []
                for s in seeds:
                    if state == 'PD-healthy':
                        a, b = profs.get((cond, 'PD', s)), profs.get((cond, 'healthy', s))
                        if a is None or b is None:
                            continue
                        P.append(np.asarray(a[meas], float) - np.asarray(b[meas], float))
                        g = a
                    else:
                        g = profs.get((cond, state, s))
                        if g is None or meas not in g:
                            continue
                        P.append(np.asarray(g[meas], float))
                    nf.append(neff_for(meas, g))
                    pvx.append(float(POS[int(np.argmax(g['pvp_density']))]))
                if not P:
                    continue
                st = peak_stats(P, float(np.mean(pvx)))
                flagged = POS[np.min(nf, 0) < FLAG].tolist()
                rows.append(dict(cond=cond, state=state, measure=meas, n_seeds=len(P), x_pv_density_peak=float(np.mean(pvx)),
                                 **st, flagged_positions=flagged))
                curves[(cond, state, meas)] = (np.nanmean(P, 0), np.nanstd(P, 0), len(P))
    return pd.DataFrame(rows), curves


def approx_s1():
    """S1 preview from the committed scale-up profiles (no spikes): rate, norm_beta, PPC per seed; nu*sqrt(norm_beta)
    and nu^2*norm_beta as approximations of nu*m and raw beta (they ignore the PV+/PV- rate mix within a window)."""
    import importlib
    tools = importlib.import_module('tools')
    pr = json.load(open(os.path.join(ROOT, 'results', 'scaleup', 'profiles.json')))
    out = []
    for n, po in ((1200, 1200), (600, 600)):
        P, N = tools.generate_locs(po, 0.2, seed=1, plot=False, grid='centred')
        axis = np.clip([(c['xnorm'] + c['ynorm']) / 2 for c in P + N], 0, 1)
        isP = np.arange(len(axis)) < len(P)
        g = geometry(axis, isP)
        xpv = float(POS[np.argmax(g['pvp_density'])])
        res = {}
        for st in ('PD', 'healthy'):
            r = np.array([pr[f'{n}|{st}|{s}']['rate'] for s in (1, 2, 3)])
            b = np.array([pr[f'{n}|{st}|{s}']['norm_beta'] for s in (1, 2, 3)])
            res[st] = dict(rate=r, norm_beta=b, nu_sqrtbeta=r * np.sqrt(np.clip(b, 0, None)), nu2beta=r ** 2 * b,
                           sqrtbeta=np.sqrt(np.clip(b, 0, None)))
            if st == 'PD':
                res[st]['ppc'] = np.array([pr[f'{n}|{st}|{s}']['ppc'] for s in (1, 2, 3)])
        res['PD-healthy'] = {k: res['PD'][k] - res['healthy'][k] for k in ('nu_sqrtbeta', 'nu2beta')}
        for st, dd in res.items():
            for k, P_ in dd.items():
                out.append(dict(N=len(axis), state=st, measure=k, x_pv_density_peak=xpv, **peak_stats(P_, xpv)))
        out.append(dict(N=len(axis), state='geometry', measure='pvp_density', x_pv_density_peak=xpv,
                        **peak_stats([g['pvp_density']], xpv)))
        out.append(dict(N=len(axis), state='geometry', measure='pvp_frac', x_pv_density_peak=xpv,
                        **peak_stats([g['pvp_frac']], xpv)))
        out.append(dict(N=len(axis), state='geometry', measure='n_eff', x_pv_density_peak=xpv,
                        **peak_stats([g['n_eff']], xpv)))
    return pd.DataFrame(out)


COND_NAMES = [('N600_skew_T1', 'S1 603, skew-normal PV+'), ('N1200_skew_T1', 'S1 1206, skew-normal PV+'),
              ('N600_pvalb_T1', 'S2 measured Pvalb'), ('N600_uniform_T1', 'S3 uniform PV+'),
              ('N600_pvalb_T1_lfp', 'S2-LFP rerun (Pvalb)'), ('N600_pvalb_T3b_p180_lfp', 'T3b 180 deg, Pvalb (main)'),
              ('N600_pvalb_T3b_lfp', 'T3b 0 deg, Pvalb (control)'), ('N600_uniform_T1_lfp', 'S3-LFP rerun (uniform)'),
              ('N600_uniform_T3b_p180_lfp', 'T3b 180 deg, uniform PV+'), ('N1200_pvalb_T1', 'S2 1206, measured Pvalb'),
              ('N1200_uniform_T1', 'S3 1206, uniform PV+')]
# S4/S4u (T3) stopped and not interpreted (sweeps/out/sweetspot_T3_stopped); S5 skipped (S3: the hump follows density)
COLORS = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#c0392b', '#008a17', '#6a4ce2', '#8e6c3a',
          '#2c3e50', '#7f8c8d']  # fixed order, one per COND_NAMES entry
STYLES = ['-', '-', '--', ':', '-.', '-', (0, (5, 1, 1, 1)), (0, (3, 1)), '-.', '--', ':']
TEXT, TEXT2, GRID = '#191919', '#666666', '#e6e6e6'


def cond_name(cond):
    for k, (key, name) in enumerate(COND_NAMES):
        if (key.startswith('_') and cond.endswith(key)) or cond == key:
            return k, name
    return None, cond


def make_figure(curves, profs):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    conds = sorted({c for (c, s, m) in curves if s == 'PD-healthy'}, key=lambda c: (cond_name(c)[0] is None, cond_name(c)[0]))
    conds = [c for c in conds if cond_name(c)[0] is not None]
    nc = len(conds)
    fig = plt.figure(figsize=(3.0 * max(nc, 4), 8.6), dpi=150)
    gs = fig.add_gridspec(3, max(nc, 4), height_ratios=[1.25, 1, 1], hspace=0.55, wspace=0.3)
    pvd = {}
    for c in conds:
        g = [profs[k] for k in profs if k[0] == c and k[1] == 'PD']
        pvd[c] = np.mean([np.asarray(x['pvp_density']) for x in g], 0)

    def style(ax):
        ax.grid(axis='y', color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        for sp in ('top', 'right'):
            ax.spines[sp].set_visible(False)
        for sp in ('left', 'bottom'):
            ax.spines[sp].set_color(TEXT2)
        ax.tick_params(colors=TEXT2, labelsize=8)
        for v in MATCH:
            ax.axvline(v, color=TEXT2, ls=(0, (2, 2)), lw=0.8, zorder=2)
    half = max(nc, 4) // 2
    for j, (meas, title) in enumerate([('raw_beta', 'PD - healthy raw beta cross-power'),
                                       ('nu_m', 'PD - healthy absolute modulated output nu*m')]):
        ax = fig.add_subplot(gs[0, j * half:(j + 1) * half])
        style(ax)
        # T3b 0 deg (control) has its own small multiples only: its U-shaped raw beta would squash the overlay, and
        # its nu*m is not meaningful (dorsal cells lock near antiphase to the population, so m < 0 there)
        ov = [c for c in conds if c != 'N600_pvalb_T3b_lfp']  # 0 deg control only below
        # PV+ density of the two non-flat placements, scaled to the panel (no axis): background only
        rng = [np.nanmax(np.abs(curves[(c, 'PD-healthy', meas)][0] / np.nanmean(curves[(c, 'PD-healthy', meas)][0]) - 1))
               for c in ov]
        span = max(0.15, 1.15 * max(rng))
        lo, hi = 1 - span, 1 + span
        for c, lab in (('N600_skew_T1', 'skew-normal'), ('N600_pvalb_T1', 'Pvalb')):
            if c in pvd:
                d = pvd[c] / pvd[c].max()
                ax.fill_between(POS, lo, lo + d * (hi - lo) * 0.9, color='#bdbdbd' if lab == 'Pvalb' else '#dcdcdc',
                                alpha=0.55, lw=0, zorder=1)
        for c in ov:
            k, name = cond_name(c)
            m, sd, n = curves[(c, 'PD-healthy', meas)]
            mu = np.nanmean(m)
            ax.plot(POS, m / mu, color=COLORS[k], ls=STYLES[k], lw=2, zorder=3, label=name)
            i = int(np.nanargmax(m))
            ax.plot(POS[i], m[i] / mu, 'o', ms=6, color=COLORS[k], mec='white', mew=1.5, zorder=4)
        ax.set_ylim(lo, hi)
        ax.set_xlim(0, 1)
        ax.set_title(title + '\neach profile / its own mean; dot = maximum; dashed = target 0.55-0.85\n'
                     'grey: PV+ density (light skew-normal, dark Pvalb); T3b 0 deg control only below',
                     fontsize=9, color=TEXT, loc='left')
        ax.set_xlabel('model axis (x = 1 labelled dorsolateral: assumption, Jeon 2022)', fontsize=8, color=TEXT2)
        ax.set_ylabel('value / profile mean', fontsize=8, color=TEXT2)
        if j == 0:
            ax.legend(fontsize=7, frameon=False, loc='upper left', ncol=1)
    for row, meas in ((1, 'raw_beta'), (2, 'nu_m')):
        for i, c in enumerate(conds):
            k, name = cond_name(c)
            ax = fig.add_subplot(gs[row, i])
            style(ax)
            m, sd, n = curves[(c, 'PD-healthy', meas)]
            top = np.nanmax(m + sd) * 1.08
            ax.fill_between(POS, 0, pvd[c] / pvd[c].max() * top * 0.95, color='#d9d9d9', lw=0, zorder=1)
            ax.fill_between(POS, m - sd, m + sd, color=COLORS[k], alpha=0.18, lw=0, zorder=2)
            ax.plot(POS, m, color=COLORS[k], ls=STYLES[k], lw=2, zorder=3)
            ia = int(np.nanargmax(m))
            ax.plot(POS[ia], m[ia], 'o', ms=6, color=COLORS[k], mec='white', mew=1.5, zorder=4)
            ax.set_ylim(0, top)
            ax.set_xlim(0, 1)
            if row == 1:
                ax.set_title(name, fontsize=8, color=TEXT)
            if i == 0:
                ax.set_ylabel(('raw beta, Hz$^2$' if meas == 'raw_beta' else 'nu*m') + '\n(PD - healthy)', fontsize=8,
                              color=TEXT2)
            ax.text(0.02, 0.97, f'max {POS[ia]:.2f}', transform=ax.transAxes, fontsize=7, color=TEXT, va='top')
            if meas == 'nu_m' and c == 'N600_pvalb_T3b_lfp':
                ax.text(0.98, 0.97, 'not meaningful:\nm < 0 where cells lock\nantiphase to the population',
                        transform=ax.transAxes, fontsize=6.5, color=TEXT2, va='top', ha='right')
    fig.text(0.01, 0.005, 'Grey fill in the small multiples: PV+ density of that condition (kernel 0.12), scaled to the '
             'panel; band: +-1 sd over 3 seeds. F3b, GPe->STN PD scale x1.0, nothing retuned.', fontsize=7, color=TEXT2)
    fig.savefig(os.path.join(HERE, 'fig_sweetspot.png'), bbox_inches='tight')
    plt.close(fig)


def make_decomposition(profs):
    """Per condition: the first seed whose PD - healthy nu*m maximum is interior; its PD rate, per-spike m and nu*m on
    one axis, each / its own profile mean. Shows whether the offset of the nu*m maximum from the PV+ density peak comes
    from rate (rising toward PV+) and m (falling toward PV+) pulling in opposite directions."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    conds = sorted({k[0] for k in profs}, key=lambda c: (cond_name(c)[0] is None, cond_name(c)[0] or 0))
    picks = []
    for c in conds:
        for s_ in sorted({k[2] for k in profs if k[0] == c}):
            a, b = profs.get((c, 'PD', s_)), profs.get((c, 'healthy', s_))
            if a is None or b is None:
                continue
            i = int(np.argmax(np.asarray(a['nu_m']) - np.asarray(b['nu_m'])))
            if 0 < i < len(POS) - 1:
                picks.append((c, s_, a))
                break
    if not picks:
        return []
    fig, axes = plt.subplots(1, len(picks), figsize=(4.2 * len(picks), 3.6), dpi=150, squeeze=False)
    series = [('rate', 'rate nu', '#257de0', '-'), ('m', 'per-spike m', '#f47230', '--'), ('nu_m', 'nu*m', '#00b894', '-')]
    out = []
    for ax, (c, s_, a) in zip(axes[0], picks):
        vals = {k: np.asarray(a[k]) / np.nanmean(a[k]) for k, *_ in series}
        lo = min(v.min() for v in vals.values())
        hi = max(v.max() for v in vals.values())
        pad = 0.08 * (hi - lo)
        lo, hi = lo - pad, hi + pad
        pv = np.asarray(a['pvp_density'])
        ax.fill_between(POS, lo, lo + pv / pv.max() * (hi - lo) * 0.92, color='#e3e3e3', lw=0, zorder=1)
        xpv = POS[int(np.argmax(pv))]
        ax.axvline(xpv, color=TEXT2, ls=(0, (2, 2)), lw=0.8, zorder=2)
        ax.text(xpv, hi, ' PV+ density peak', fontsize=7, color=TEXT2, va='top')
        rec = dict(cond=c, seed=s_, x_pv=float(xpv))
        for k, lab, col, ls in series:
            v = vals[k]
            i = int(np.argmax(v))
            ax.plot(POS, v, color=col, ls=ls, lw=2, zorder=3, label=f'{lab} (max {POS[i]:.2f})')
            ax.plot(POS[i], v[i], 'o', ms=6, color=col, mec='white', mew=1.5, zorder=4)
            rec[f'x_max_{k}'] = float(POS[i])
        out.append(rec)
        ax.set_ylim(lo, hi)
        ax.set_xlim(0, 1)
        ax.set_title(f'{cond_name(c)[1]}, PD seed {s_}', fontsize=8, color=TEXT, loc='left')
        ax.set_xlabel('model axis (x = 1 labelled dorsolateral)', fontsize=8, color=TEXT2)
        ax.grid(axis='y', color=GRID, lw=0.6)
        for sp in ('top', 'right'):
            ax.spines[sp].set_visible(False)
        ax.tick_params(colors=TEXT2, labelsize=8)
        ax.legend(fontsize=7, frameon=False, loc='lower right')
    axes[0][0].set_ylabel('value / profile mean (PD)', fontsize=8, color=TEXT2)
    fig.text(0.01, -0.08, 'First seed per condition whose PD - healthy nu*m maximum is interior. Grey: PV+ density '
             '(scaled to panel). m = per-cell beta loading (~ sqrt of per-spike normalised beta).', fontsize=7, color=TEXT2)
    fig.savefig(os.path.join(HERE, 'fig_decomposition.png'), bbox_inches='tight')
    plt.close(fig)
    return out


def write_table(tab):
    show = ['raw_beta', 'raw_beta_lfp', 'raw_beta_lfp2', 'nu_m', 'nu_m_lfp', 'nu_m_ppc', 'rate', 'rate_PVP', 'rate_PVN', 'norm_beta', 'ppc', 'm', 'pvp_density',
            'pvp_frac', 'n_eff']
    t = tab[tab.measure.isin(show)].copy()
    t['k'] = t.cond.map(lambda c: cond_name(c)[0] if cond_name(c)[0] is not None else 99)
    t['condition'] = t.cond.map(lambda c: cond_name(c)[1])
    t['mo'] = t.measure.map(show.index)
    t['so'] = t.state.map({'PD-healthy': 0, 'PD': 1, 'healthy': 2})
    t = t.sort_values(['mo', 'so', 'k'])
    L = ['| measure | state | condition | max (model x) | max - PV+ density peak | max/mean | dorsal end/max | '
         'interior/edge | seed maxima | seeds consistent | match 0.55-0.85 | n_eff<8 at |', '|' + '---|' * 12]
    for _, r in t.iterrows():
        L.append(f"| {r.measure} | {r.state} | {r.condition} | {r.x_max:.2f} | {r.x_rel_pv:+.2f} | {r.max_over_mean:.3f} | "
                 f"{r.end_over_max:.3f} | {r['where']} | {', '.join(f'{v:.2f}' for v in r.seed_argmax)} | "
                 f"{'yes' if r.seeds_consistent else 'no'} | {'yes' if r.match else 'no'} | "
                 f"{', '.join(f'{v:.2f}' for v in r.flagged_positions) or '-'} |")
    open(os.path.join(HERE, 'table_sweetspot.md'), 'w').write('\n'.join(L) + '\n')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--approx', action='store_true')
    a = ap.parse_args()
    pd.set_option('display.width', 250, 'display.max_columns', 30, 'display.max_rows', 500)
    if a.approx:
        t = approx_s1()
        t.to_csv(os.path.join(HERE, 's1_approx_from_profiles.csv'), index=False)
        print(t[['N', 'state', 'measure', 'x_max', 'x_rel_pv', 'max_over_mean', 'dorsal_over_ventral', 'end_over_max',
                 'where', 'seed_argmax', 'seeds_consistent']].round(3).to_string())
        sys.exit()
    df, profs = collect()
    df.to_csv(os.path.join(HERE, 'per_run.csv'), index=False)
    tab, curves = summarise(df, profs)
    tab.to_csv(os.path.join(HERE, 'peaks.csv'), index=False)
    json.dump({f'{c}|{s}|{m}': dict(mean=v[0].tolist(), sd=v[1].tolist(), n=v[2]) for (c, s, m), v in curves.items()},
              open(os.path.join(HERE, 'profiles_mean.json'), 'w'))
    make_figure(curves, profs)
    dec = make_decomposition(profs)
    json.dump(dec, open(os.path.join(HERE, 'decomposition.json'), 'w'), indent=1)
    print('decomposition:', dec)
    write_table(tab)
    print(df[['cond', 'state', 'seed', 'config_name', 'n_cells', 'n_PVP', 'silent', 'below1', 'rate', 'rate_PVP', 'rate_PVN',
              'norm_beta_all', 'raw_beta_all', 'nu_m_PVP', 'nu_m_PVN']].round(4).to_string())
    print(tab[['cond', 'state', 'measure', 'n_seeds', 'x_max', 'x_rel_pv', 'max_over_mean', 'dorsal_over_ventral',
               'end_over_max', 'where', 'seed_argmax', 'seeds_consistent', 'match', 'flagged_positions']].round(3).to_string())
