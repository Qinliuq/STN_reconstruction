"""Sweet-spot LFP proxy (results/sweetspot): monopolar and bipolar beta along the model axis, next to raw spike beta.

LFP PROXY. NetPyNE recordLFP (line-source approximation, extracellular conductivity 0.3 S/m), 11 contacts on the model
axis at 0.1 spacing (diagonal x = y = f * 850 um), row 'mid' (z = 50 um, mid-slab; the specified row) and row 'above'
(z = 200 um, 100 um above the slab; sensitivity to single-cell proximity). Positions are a 2-D abstraction of the STN
and the cell morphology is not anatomically oriented, so this is a proxy, not a prediction of a DBS recording.

Per run (t >= cfg.metrics_t0 = 500 ms; Welch, fs 4 kHz, 0.5 s Hann segments):
  monopolar beta  power of each contact's LFP in 15-30 Hz (uV^2)
  bipolar beta    power of (contact k+1 - contact k) in 15-30 Hz, at the midpoint (k + 0.5) * 0.1 (Horn et al. 2017)
  cancellation    1 - P_bip / (P_k + P_k+1) per adjacent pair: 0 = the two contacts' beta is independent,
                  1 = identical (fully cancelled by the bipolar reference), < 0 = anti-phase
PD - healthy profiles are formed per seed (T3b PD uses the healthy run of the S2-LFP rerun with the same seed:
same configuration), then averaged over seeds; maxima reported in model-axis coordinates and relative to the PV+
density peak (0.70 for measured Pvalb). Spike raw beta (13-30 Hz pairwise cross-power, kernel sigma 0.12;
analyze_sweetspot.py) from the same runs is shown alongside.
Outputs: lfp.json, lfp.md, fig_lfp.png.
"""
import glob
import json
import os
import sys

import numpy as np
from scipy.signal import welch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze_sweetspot as A  # noqa: E402

RUNS = A.RUNS
BAND = (15.0, 30.0)
T0 = 500.0
CONDS = {'S2-LFP (measured Pvalb, T1)': 'N600_pvalb_T1_lfp', 'T3b (Pvalb, motor-cortical beta)': 'N600_pvalb_T3b_lfp'}
X_PV = 0.70


def band_power(x, fs):
    f, P = welch(x - x.mean(0), fs=fs, nperseg=int(0.5 * fs), axis=0)
    b = (f >= BAND[0]) & (f <= BAND[1])
    return np.trapezoid(P[b], f[b], axis=0) * 1e6  # mV^2 -> uV^2


def analyse(path):
    L = np.load(os.path.join(path, 'model_output_lfp.npz'), allow_pickle=True)
    x, dt = np.asarray(L['lfp'], float), float(L['dt_ms'])
    fs = 1000.0 / dt
    x = x[int(T0 / dt):]
    ax, row = np.asarray(L['contact_axis'], float), np.asarray(L['contact_row']).astype(str)
    out = {}
    for r in dict.fromkeys(row):
        idx = np.flatnonzero(row == r)
        idx = idx[np.argsort(ax[idx])]
        mono = band_power(x[:, idx], fs)
        bip = band_power(x[:, idx[1:]] - x[:, idx[:-1]], fs)
        out[r] = dict(axis=ax[idx].tolist(), mid=((ax[idx][1:] + ax[idx][:-1]) / 2).tolist(), mono=mono.tolist(),
                      bip=bip.tolist(), cancel=(1 - bip / (mono[1:] + mono[:-1])).tolist())
    return out


def runs():
    res = {}
    for path in sorted(glob.glob(os.path.join(RUNS, 'N*_lfp_s*'))):
        if not os.path.exists(os.path.join(path, 'model_output_lfp.npz')):
            continue
        mt = A.RUN_RE.match(os.path.basename(path))
        n, state, pl, topo, tag, seed = mt.groups()
        res[(f'N{n}_{pl}_{topo}{tag}', state, int(seed))] = analyse(path)
    return res


def peak(P, xs):
    P = np.asarray(P, float)
    m = P.mean(0)
    i = int(np.argmax(m))
    xm = float(xs[i])
    edge = i in (0, len(xs) - 1)
    j = 1 + int(np.argmax(m[1:-1]))  # maximum excluding the two end positions (boundary contacts / pairs)
    return dict(x_max=xm, x_rel_pv=round(xm - X_PV, 3), where='edge' if edge else 'interior',
                x_max_interior=float(xs[j]), seed_argmax_interior=[float(xs[1 + int(np.argmax(p[1:-1]))]) for p in P],
                interior_over_max=float(m[j] / m[i]),
                seed_argmax=[float(xs[int(np.argmax(p))]) for p in P],
                max_over_mean=float(m[i] / m.mean()), dorsal_over_ventral=float(m[-1] / m[0]) if m[0] else np.nan)


def main():
    R = runs()
    _, profs = A.collect()
    summary, curves = {}, {}
    for name, cond in CONDS.items():
        seeds = sorted(s for (c, st, s) in R if c == cond and st == 'PD')
        hcond = cond.replace('T3b', 'T1')
        seeds = [s for s in seeds if (hcond, 'healthy', s) in R]
        if not seeds:
            continue
        summary[name] = dict(cond=cond, healthy_from=hcond, seeds=seeds)
        curves[name] = {}
        for row in R[(cond, 'PD', seeds[0])]:
            g = lambda st, c, s, k: np.asarray(R[(c, st, s)][row][k])
            ax_ = np.asarray(R[(cond, 'PD', seeds[0])][row]['axis'])
            mid = np.asarray(R[(cond, 'PD', seeds[0])][row]['mid'])
            dm = np.array([g('PD', cond, s, 'mono') - g('healthy', hcond, s, 'mono') for s in seeds])
            db = np.array([g('PD', cond, s, 'bip') - g('healthy', hcond, s, 'bip') for s in seeds])
            pm = np.array([g('PD', cond, s, 'mono') for s in seeds])
            pb = np.array([g('PD', cond, s, 'bip') for s in seeds])
            canc = np.array([g('PD', cond, s, 'cancel') for s in seeds])
            summary[name][row] = dict(
                monopolar_PD_minus_healthy=peak(dm, ax_), bipolar_PD_minus_healthy=peak(db, mid),
                monopolar_PD=peak(pm, ax_), bipolar_PD=peak(pb, mid),
                cancellation_PD_mean=float(canc.mean()), cancellation_PD_by_pair=canc.mean(0).tolist(),
                bipolar_over_monopolar_PD=float(pb.mean() / pm.mean()),
                profiles=dict(axis=ax_.tolist(), mid=mid.tolist(), mono_diff=dm.mean(0).tolist(),
                              mono_diff_sd=dm.std(0).tolist(), bip_diff=db.mean(0).tolist(),
                              bip_diff_sd=db.std(0).tolist(), mono_PD=pm.mean(0).tolist(), bip_PD=pb.mean(0).tolist()))
            curves[name][row] = (ax_, dm, mid, db)
        sp = [np.asarray(profs[(cond, 'PD', s)]['raw_beta']) - np.asarray(profs[(hcond, 'healthy', s)]['raw_beta'])
              for s in seeds if (cond, 'PD', s) in profs and (hcond, 'healthy', s) in profs]
        if sp:
            summary[name]['spike_raw_beta_PD_minus_healthy'] = peak(np.array(sp), np.asarray(A.POS))
            curves[name]['spike'] = (np.asarray(A.POS), np.array(sp))
            pv = np.asarray(profs[(cond, 'PD', seeds[0])]['pvp_density'])
            curves[name]['pv'] = pv
    json.dump(summary, open(os.path.join(HERE, 'lfp.json'), 'w'), indent=1)
    write_md(summary)
    if curves:
        make_fig(curves)


def write_md(S):
    L = ['# LFP proxy: beta (15-30 Hz) along the model axis (results/sweetspot/lfp_analysis.py)', '',
         'LFP PROXY: NetPyNE line-source LFP of a 2-D model; dendrites not anatomically oriented. Contacts at 0.1 '
         'spacing; bipolar = adjacent difference at the midpoint. PV+ density peak 0.70 (measured Pvalb). '
         'Spike raw beta = 13-30 Hz pairwise cross-power, kernel sigma 0.12, same runs.', '',
         '| condition | signal | row | max (model x) | rel. PV+ peak | seed maxima | max/mean | dorsal/ventral | '
         'max excl. end positions (seeds) | its height / overall max |',
         '|---|---|---|---|---|---|---|---|---|---|']
    for name, s in S.items():
        rows = [('spike raw beta, PD - healthy', '-', s.get('spike_raw_beta_PD_minus_healthy'))]
        for row in ('mid', 'above'):
            if row in s:
                rows += [('monopolar LFP beta, PD - healthy', row, s[row]['monopolar_PD_minus_healthy']),
                         ('bipolar LFP beta, PD - healthy', row, s[row]['bipolar_PD_minus_healthy'])]
        for sig, row, p in rows:
            if p:
                L.append(f"| {name} | {sig} | {row} | {p['x_max']:.2f} ({p['where']}) | {p['x_rel_pv']:+.2f} | "
                         f"{', '.join(f'{x:.2f}' for x in p['seed_argmax'])} | {p['max_over_mean']:.2f} | "
                         f"{p['dorsal_over_ventral']:.2f} | {p['x_max_interior']:.2f} "
                         f"({', '.join(f'{x:.2f}' for x in p['seed_argmax_interior'])}) | {p['interior_over_max']:.2f} |")
    L += ['', '| condition | row | bipolar/monopolar beta (PD, mean) | cancellation 1 - P_bip/(P_k + P_k+1), PD mean |',
          '|---|---|---|---|']
    for name, s in S.items():
        for row in ('mid', 'above'):
            if row in s:
                L.append(f"| {name} | {row} | {s[row]['bipolar_over_monopolar_PD']:.2f} | "
                         f"{s[row]['cancellation_PD_mean']:.2f} |")
    open(os.path.join(HERE, 'lfp.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


def make_fig(curves):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    pal = {'spike': '#257de0', 'mono': '#f47230', 'bip': '#00b894'}
    fig, axs = plt.subplots(1, len(curves), figsize=(5.2 * len(curves), 4), squeeze=False)
    for ax, (name, c) in zip(axs[0], curves.items()):
        if 'pv' in c:
            pv = c['pv'] / c['pv'].max()
            ax.fill_between(A.POS, 0, pv * 1.0, color='#e6e6e6', lw=0, zorder=0)
            ax.text(0.02, 0.97, 'grey: PV+ density (scaled)', transform=ax.transAxes, fontsize=7, color='#777', va='top')
        def draw(x, P, col, lab, ls='-', lw=2):
            m = P.mean(0)
            s = P.std(0)
            k = np.abs(m).max()
            ax.fill_between(x, (m - s) / k, (m + s) / k, color=col, alpha=0.12, lw=0)
            ax.plot(x, m / k, color=col, ls=ls, lw=lw, label=lab, marker='o' if ls != ':' else None, ms=3)
        if 'spike' in c:
            draw(*c['spike'], pal['spike'], 'spike raw beta', lw=2)
        if 'mid' in c:
            x, dm, mid, db = c['mid']
            draw(x, dm, pal['mono'], 'LFP monopolar (mid row)')
            draw(mid, db, pal['bip'], 'LFP bipolar (mid row)')
        if 'above' in c:
            x, dm, mid, db = c['above']
            draw(x, dm, pal['mono'], 'monopolar (row above slab)', ls=':', lw=1.2)
            draw(mid, db, pal['bip'], 'bipolar (row above slab)', ls=':', lw=1.2)
        ax.axvline(X_PV, color='#555', lw=0.8, ls='--')
        ax.axhline(0, color='#999', lw=0.6)
        ax.set_title(f'{name}\nPD - healthy beta, each scaled to its own max (+-1 sd, 3 seeds)', fontsize=8.5, loc='left')
        ax.set_xlabel('model axis (x = 1 labelled dorsolateral: assumption)', fontsize=8)
        ax.set_xlim(0, 1)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        ax.legend(fontsize=7, frameon=False, loc='lower center')
    fig.text(0.01, 0.005, 'LFP PROXY (line-source, 2-D model, non-anatomical dendrites). Dashed: PV+ density peak.',
             fontsize=7, color='#666')
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(HERE, 'fig_lfp.png'), dpi=150)


if __name__ == '__main__':
    main()
