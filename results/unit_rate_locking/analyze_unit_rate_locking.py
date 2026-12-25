"""Per-unit firing rate against per-spike beta locking, across STN cells (full PD, reduced PD, healthy), from existing runs.

No simulations: reads model_output_{spikes,lfp}.npz under sweeps/out (RUNS below). Analysis window t0..t1 as in every
analysis here (0.5-3 s; the first 0.5 s is the transient).

PPC: the estimator of results/scaleup (network_metrics.beta_ppc: PPC_1, pairs of spikes from DIFFERENT beta segments,
at least 10 spikes). Its segments are the generator's phase segments. For the LFP and local-population references only the
phase changes; spikes and segments stay the same, so the three PPCs are directly comparable. Healthy runs have no pallidal
beta: the seed-matched full-PD run supplies phase and segments, so healthy 'pallidal' PPC is a null reference (~0).
The pallidal column is checked against network_metrics.beta_ppc cell by cell (assert).
ppc0_local is an extra column: the segment-free all-pairs PPC (Vinck 2010, validation/heldout/metrics/phase.ppc) to the
local reference, i.e. what can be computed without knowing the generator's segments (patient data).

References
  pallidal  generator phase (ground truth)
  lfp       nearest LFP-proxy contact (3-D distance), 603 cells only (the 1206-cell runs have no LFP)
  local     summed 1 ms spikes of the other cells within 0.1 of a point 0.1 away along the axis (axis units:
            a = (x+y)/2 along, b = (x-y)/2 across). Both sides are used where the point lies in 0..1 and has cells;
            the cell's value is the mean over its sides
  Each signal is band-passed at its own 13-30 Hz PSD peak +-3 Hz (Welch, 512 ms; existing zero-phase Butterworth of
  validation/heldout/metrics/phase.py), Hilbert phase.
beta_score: Welch PSD (512 ms) of the 1 ms train, max in 13-30 Hz / median in 200-400 Hz.

Positions: spikes.npz stores the axis position only; x, y, z are regenerated with src/tools.generate_locs (seeded, no
simulation) and must reproduce the stored axis.

Virtual tracks: 200 per run. Line through a random cell at a uniformly random angle in the sheet; the 10 cells nearest
the line; depth = position along it. PPC ~ log(rate) + depth + (1 | track). Tracks share cells, so seeds (not tracks) are
the replicates: signs are counted over runs. 'axis' tracks: same, but every line runs along the model axis.

Usage: python results/unit_rate_locking/analyze_unit_rate_locking.py [--root sweeps/out] [--out DIR]
"""
import argparse
import os
import sys
import types
import warnings
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np
import pandas as pd
from scipy.signal import hilbert, welch
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
for p in ('src', 'sweeps', 'validation/heldout/metrics'):
    sys.path.insert(0, os.path.join(ROOT, p))
sys.modules.setdefault('neuron', types.SimpleNamespace(h=None))  # tools.py imports it; generate_locs does not use it
import network_metrics as NM  # noqa: E402
import phase as PH  # noqa: E402
from sweetspot_common import HEALTHY, PLACEMENT, SIZE, sized  # noqa: E402
from tools import generate_locs  # noqa: E402

SEEDS = (1, 2, 3)
RUNS = {  # (size, state): (run label, PV+ placement)
    (603, 'full'): ('sweetspot/N600_PD_pvalb_T3b_p180_full_lfp', 'pvalb'),
    (603, 'reduced'): ('sweetspot/N600_PD_pvalb_T3b_p180_lfp', 'pvalb'),
    (603, 'healthy'): ('sweetspot/N600_healthy_pvalb_T1_lfp', 'pvalb'),
    (1206, 'full'): ('scaleup_fullPD/N1200_PD_full', 'skew'),
    (1206, 'reduced'): ('sweetspot/N1200_PD_skew_T1', 'skew'),
    (1206, 'healthy'): ('scaleup_fullPD/hcheck_N1200_healthy', 'skew'),
}
REFS = ('pallidal', 'lfp', 'local')
N_TRACKS, N_PER_TRACK, HALF_BW, NPERSEG = 200, 10, 3.0, 512


def load(root, size, state, seed, kind='spikes'):
    return dict(np.load(os.path.join(root, f'{RUNS[size, state][0]}_s{seed}', f'model_output_{kind}.npz'), allow_pickle=True))


def positions(size, placement):
    c = {**sized(HEALTHY, {603: 600, 1206: 1200}[size]), **PLACEMENT[placement]}
    a, b = generate_locs(c['pop_order'], 0.2, seed=1, plot=False, pvp_placement=c.get('pvp_placement', 'gradient'),
                         pvp_profile=c.get('pvp_profile'), grid=c.get('loc_grid', 'original'), bin_weights=c.get('cell_density'))
    return np.array([[q['xnorm'], q['ynorm'], q['znorm']] for q in a + b])


def segments(ref):
    """(phase, in-beta mask, segment number, dt, first step) of the generator, segments exactly as NM.beta_ppc."""
    dt, t0 = float(ref['gpe_dt_ms']), float(ref['t0'])
    i0 = int(np.ceil(t0 / dt))
    ph, ib = np.asarray(ref['gpe_beta_phase'], float)[i0:], np.asarray(ref['gpe_in_burst'], bool)[i0:]
    inc = np.diff(ph)
    inc0 = np.angle(np.exp(1j * np.median(inc)))
    reset = np.concatenate([[False], (np.abs(np.angle(np.exp(1j * (inc - inc0)))) > 1e-3) & ib[1:] & ib[:-1]])
    ep = np.cumsum((np.diff(np.concatenate([[0], ib.astype(int)])) == 1) | reset)
    if ib[0] and ib[-1]:
        ep[ep == ep[-1]] = ep[0]
    return ph, ib, ep, dt, i0


def ppc1(theta, e):
    if len(theta) < NM.PPC_MIN_SPIKES:
        return np.nan
    e = np.unique(e, return_inverse=True)[1]
    u = np.exp(1j * theta)
    se = (np.bincount(e, u.real) ** 2 + np.bincount(e, u.imag) ** 2).sum()
    n, sn = len(u), (np.bincount(e) ** 2).sum()
    return float((abs(u.sum()) ** 2 - se) / (n * n - sn)) if n * n > sn else np.nan


def beta_phase(x, fs, i0):
    """Hilbert phase of x band-passed at its 13-30 Hz peak +-3 Hz (peak from samples >= i0). Returns phase, peak."""
    f, P = welch(x[i0:] - x[i0:].mean(), fs=fs, nperseg=int(NPERSEG * fs / 1000))
    b = (f >= 13) & (f <= 30)
    pk = float(f[b][np.argmax(P[b])])
    return PH.band_phase(x - x.mean(), fs, (pk - HALF_BW, pk + HALF_BW)), pk


def analyse(args):
    root, size, state, seed = args
    d = load(root, size, state, seed)
    ref = d if state != 'healthy' else load(root, size, 'full', seed)
    t0, t1 = float(d['t0']), float(d['t1'])
    T = (t1 - t0) / 1000
    gids = np.concatenate([d['gids_PVP_pop'], d['gids_PVN_pop']])
    nC, nP = len(gids), len(d['gids_PVP_pop'])
    xyz = positions(size, RUNS[size, state][1])
    assert len(xyz) == nC and np.allclose(np.clip(xyz[:, :2].mean(1), 0, 1), d['axis'], atol=1e-6), 'positions do not match'
    a, b = xyz[:, :2].mean(1), (xyz[:, 0] - xyz[:, 1]) / 2
    gph, ib, ep, dt, g0 = segments(ref)
    trainsAll = np.zeros((nC, int(round(t1))), np.float32)
    S = []
    for c, g in enumerate(gids):
        s = np.sort(d['spkt'][d['spkid'] == g])
        S.append(s)
        np.add.at(trainsAll[c], np.clip(s.astype(int), 0, trainsAll.shape[1] - 1), 1)
    i0 = int(round(t0))
    f, P = welch(trainsAll[:, i0:] - trainsAll[:, i0:].mean(1, keepdims=True), fs=1000, nperseg=NPERSEG, axis=1)
    hi = np.median(P[:, (f >= 200) & (f <= 400)], axis=1)
    score = P[:, (f >= 13) & (f <= 30)].max(1) / np.where(hi > 0, hi, np.nan)
    lfpPh = None
    if size == 603:
        L = load(root, size, state, seed, 'lfp')
        x, ldt = np.asarray(L['lfp'], float), float(L['dt_ms'])
        lfpPh = [beta_phase(x[:, k], 1000 / ldt, int(round(t0 / ldt))) for k in range(x.shape[1])]
        near = np.argmin(((xyz[:, None] * np.array(SIZE) - np.asarray(L['contacts'], float)[None]) ** 2).sum(2), axis=1)
    rows = []
    for c in range(nC):
        s = S[c][S[c] >= t0]
        gi = np.clip(np.floor(s / dt).astype(int) - g0, 0, len(gph) - 1)
        ok = ib[gi]
        s1, e = s[ok], ep[gi[ok]]
        isi = np.diff(s)
        r = dict(size=size, state=state, seed=seed, cell=c, cell_type='PV+' if c < nP else 'PV-', x=xyz[c, 0], y=xyz[c, 1],
                 z=xyz[c, 2], axis=a[c], rate=len(s) / T, cv=isi.std() / isi.mean() if len(s) >= 3 else np.nan,
                 burst_frac=sum(len(q) for q in NM.find_bursts(S[c]) if q[0] >= t0) / len(s) if len(s) else 0.0,
                 beta_score=score[c], n_ppc=len(s1), ppc_pallidal=ppc1(gph[gi[ok]], e), ppc_lfp=np.nan, lfp_peak=np.nan)
        if lfpPh is not None:
            ph, r['lfp_peak'] = lfpPh[near[c]]
            r['ppc_lfp'] = ppc1(ph[np.clip((s1 / ldt).astype(int), 0, len(ph) - 1)], e)
        v, v0, pk, nn = [], [], [], []
        for side in (-0.1, 0.1):
            q = a[c] + side
            m = (a - q) ** 2 + (b - b[c]) ** 2 < 0.1 ** 2
            m[c] = False
            if not 0 <= q <= 1 or not m.any():
                continue
            ph, k = beta_phase(trainsAll[m].sum(0).astype(float), 1000.0, i0)
            th = ph[np.clip(s1.astype(int), 0, len(ph) - 1)]
            v.append(ppc1(th, e)); v0.append(PH.ppc(th) if len(th) >= NM.PPC_MIN_SPIKES else np.nan); pk.append(k); nn.append(m.sum())
        r.update(ppc_local=np.mean(v) if v else np.nan, ppc0_local=np.mean(v0) if v0 else np.nan,
                 local_peak=np.mean(pk) if pk else np.nan, local_n=np.mean(nn) if nn else 0)
        rows.append(r)
    R = pd.DataFrame(rows)
    dd = dict(d, gpe_beta_phase=ref['gpe_beta_phase'], gpe_in_burst=ref['gpe_in_burst'], gpe_dt_ms=ref['gpe_dt_ms'])
    assert np.allclose(NM.beta_ppc(dd, n_shuffle=0)['ppc_cell'], R.ppc_pallidal, equal_nan=True, atol=1e-9), 'PPC mismatch'
    return R


def tracks(R, seed, along_axis=False):
    rng = np.random.default_rng(seed)
    xy = R[['x', 'y']].to_numpy()
    out = []
    for t in range(N_TRACKS):
        o, th = xy[rng.integers(len(xy))], np.pi / 4 if along_axis else rng.uniform(-np.pi / 4, 3 * np.pi / 4)
        u = np.array([np.cos(th), np.sin(th)])  # u . (1, 1) >= 0: depth increases towards the dorsal end
        w = xy - o
        k = np.argsort(np.abs(w[:, 0] * u[1] - w[:, 1] * u[0]))[:N_PER_TRACK]
        q = R.iloc[k].copy()
        q['track'], q['depth'] = t, w[k] @ u
        out.append(q)
    return pd.concat(out)


def ols(y, *X):
    A = np.column_stack([np.ones(len(y)), *X])
    return np.linalg.lstsq(A, y, rcond=None)[0][1]


def mixed(Q, col):
    from statsmodels.regression.mixed_linear_model import MixedLM
    Q = Q[np.isfinite(Q[col]) & (Q.rate > 0)]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')  # random-intercept variance at 0 is expected for some runs
        m = MixedLM(Q[col].to_numpy(), np.column_stack([np.ones(len(Q)), np.log(Q.rate), Q.depth]), Q.track.to_numpy()).fit()
    return float(m.fe_params[1]), float(m.bse_fe[1]), bool(m.converged)


def stats(args):
    R, size, state, seed = args
    T = {k: tracks(R, seed, k == 'axis') for k in ('random', 'axis')}
    rows = []
    for ref in REFS + ('local_ppc0',):
        col = 'ppc0_local' if ref == 'local_ppc0' else f'ppc_{ref}'
        if not np.isfinite(R[col]).any():
            continue
        r = dict(size=size, state=state, seed=seed, reference=ref)
        for nm, m in (('all', R.rate > 0), ('PVpos', R.cell_type == 'PV+'), ('PVneg', R.cell_type == 'PV-')):
            q = R[m & np.isfinite(R[col]) & (R.rate > 0)]
            r[f'n_{nm}'] = len(q)
            r[f'rho_{nm}'], r[f'p_{nm}'] = spearmanr(q.rate, q[col])
            r[f'slope_{nm}'] = ols(q[col], np.log(q.rate))
            r[f'slope_axisadj_{nm}'] = ols(q[col], np.log(q.rate), q.axis)
            r[f'ppc_{nm}'], r[f'rate_{nm}'] = q[col].mean(), q.rate.mean()
            if nm == 'all':  # position and cell type both held fixed
                r['slope_axistypeadj_all'] = ols(q[col], np.log(q.rate), q.axis, (q.cell_type == 'PV+').astype(float))
        for k, Q in T.items():
            r[f'track_axis_span_{k}'] = Q.groupby('track').axis.agg(np.ptp).median()
            r[f'track_slope_{k}'], r[f'track_se_{k}'], r[f'track_converged_{k}'] = mixed(Q, col)
        rows.append(r)
    return rows


def export(root, out):
    for state in ('full', 'reduced'):
        d, L = load(root, 603, state, 1), load(root, 603, state, 1, 'lfp')
        xyz = positions(603, 'pvalb')
        np.savez_compressed(
            os.path.join(out, f'export_603_{state}_s1.npz'), spike_cell=np.searchsorted(
                (g := np.concatenate([d['gids_PVP_pop'], d['gids_PVN_pop']])), d['spkid']).astype(np.int32),
            spike_time_ms=d['spkt'], cell_type=np.array(['PV+'] * len(d['gids_PVP_pop']) + ['PV-'] * len(d['gids_PVN_pop'])),
            xyz_norm=xyz, xyz_um=xyz * np.array(SIZE), axis=d['axis'], t0_ms=d['t0'], t1_ms=d['t1'],
            lfp_mV=L['lfp'], lfp_dt_ms=L['dt_ms'], contacts_um=L['contacts'], contact_axis=L['contact_axis'],
            contact_row=np.asarray(L['contact_row']).astype(str), pallidal_phase=d['gpe_beta_phase'],
            pallidal_in_beta=d['gpe_in_burst'], pallidal_dt_ms=d['gpe_dt_ms'])
        assert (np.diff(g) > 0).all()


def figure(C, S, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 9, 'text.color': '#191919', 'axes.labelcolor': '#666666', 'xtick.color': '#666666',
                         'ytick.color': '#666666', 'axes.edgecolor': '#c8c8c8', 'axes.spines.top': False, 'axes.spines.right': False})
    names = {'pallidal': 'pallidal phase', 'lfp': 'nearest LFP contact', 'local': 'local population'}
    fig, ax = plt.subplots(3, 3, figsize=(10, 9), sharex=True, sharey='row')
    for j, st in enumerate(('full', 'reduced', 'healthy')):
        for i, ref in enumerate(REFS):
            q = C[(C['size'] == 603) & (C.state == st)]
            for t, c, mk in (('PV-', '#257de0', 'o'), ('PV+', '#f47230', '^')):
                p = q[q.cell_type == t]
                ax[i, j].scatter(p.rate, p[f'ppc_{ref}'], s=11, c=c, marker=mk, alpha=.45, lw=0, label=t.replace('-', '−'))
            rho = S[(S['size'] == 603) & (S.state == st) & (S.reference == ref)]
            ax[i, j].set_title(f'ρ all {rho.rho_all.mean():+.2f}   PV+ {rho.rho_PVpos.mean():+.2f}   PV− {rho.rho_PVneg.mean():+.2f}',
                               fontsize=8.5, color='#191919', loc='left')
            ax[i, j].axhline(0, color='#c8c8c8', lw=.8, zorder=0)
            ax[i, j].set_xscale('log')
            ax[i, j].set_xticks([5, 10, 20, 40], ['5', '10', '20', '40'])
            ax[i, j].minorticks_off()
        ax[0, j].annotate({'full': 'Full PD', 'reduced': 'Reduced PD', 'healthy': 'Healthy'}[st], (0, 1.16),
                          xycoords='axes fraction', fontsize=11, weight='bold')
        ax[2, j].set_xlabel('firing rate (Hz, log)')
    for i, ref in enumerate(REFS):
        ax[i, 0].set_ylabel(f'PPC, {names[ref]}')
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc='upper right', ncol=2, frameon=False, markerscale=2)
    fig.suptitle('Per-spike beta locking against firing rate, 603-cell runs, seeds 1–3 (ρ: Spearman, seed mean)', x=.01, ha='left', fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, .97))
    fig.savefig(os.path.join(out, 'fig_ppc_vs_rate.png'), dpi=180)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', default=os.path.join(ROOT, 'sweeps', 'out'))
    ap.add_argument('--out', default=HERE)
    o = ap.parse_args()
    keys = [(n, s, k) for n, s in RUNS for k in SEEDS]
    with ProcessPoolExecutor(4) as ex:
        res = list(ex.map(analyse, [(o.root, *k) for k in keys]))
        S = pd.DataFrame(sum(ex.map(stats, [(r, *k) for r, k in zip(res, keys)]), []))
    C = pd.concat(res)
    C.to_csv(os.path.join(o.out, 'per_cell.csv'), index=False, float_format='%.5g')
    S.to_csv(os.path.join(o.out, 'slopes.csv'), index=False, float_format='%.5g')
    export(o.root, o.out)
    figure(C, S, o.out)
    cols = ['rho_all', 'rho_PVpos', 'rho_PVneg', 'slope_all', 'slope_axisadj_all', 'slope_axistypeadj_all', 'track_slope_random', 'track_slope_axis']
    pd.set_option('display.width', 220)
    g = S.groupby(['size', 'state', 'reference'], sort=False)
    print(g[cols].mean().round(3).to_string())
    print('\nseeds with a positive value (of 3)\n', g[cols].agg(lambda v: int((v > 0).sum())).to_string())
    # test-retest: the three seeds are the same network under different input
    rel = []
    for (n, s), q in C.groupby(['size', 'state'], sort=False):
        for v in ('rate', 'ppc_pallidal', 'ppc_lfp', 'ppc_local'):
            W = q.pivot(index='cell', columns='seed', values=v)
            if W.notna().any().any():
                rel.append((n, s, v, W.corr('spearman').to_numpy()[np.triu_indices(3, 1)].mean()))
    print('\nseed-to-seed Spearman reliability per cell\n', pd.DataFrame(rel, columns=['size', 'state', 'measure', 'rho']).round(2).to_string())


if __name__ == '__main__':
    main()
