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
PD - healthy profiles are formed per seed (T3b PD, at either cortical phase, uses the healthy T1 run of the same
placement and seed: the healthy cortex is unchanged, so it is the same configuration), then averaged over seeds; maxima
reported in model-axis coordinates and relative to the condition's PV+ density peak.
Edge pairs: a bipolar pair straddles the nucleus edge if either contact lies outside the 1st-99th percentile of the
cells' axis positions (per run). With contacts at 0, 0.1, ..., 1 that is the two outer pairs (midpoints 0.05, 0.95).
For every run: whether the bipolar maximum sits at an end pair (ventral, dorsal, both = both end pairs above every
interior pair) or inside; the interior-only bipolar profile and its maximum; the cancelled fraction per pair. Spike raw beta (13-30 Hz pairwise cross-power, kernel sigma 0.12;
analyze_sweetspot.py) from the same runs is shown alongside.
Outputs: lfp.json, lfp.md, fig_lfp.png.
"""
import glob
import json
import os
import re
import sys

import numpy as np
from scipy.signal import welch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze_sweetspot as A  # noqa: E402

RUNS = A.RUNS
BAND = (15.0, 30.0)
T0 = 500.0
# T3b 180 deg is the main T3b condition (cortex in phase with STN, GPe antiphase; Mallet 2008, 2012); 0 deg is the
# anti-physiological control (run dirs ..._T3b_lfp)
CONDS = {'S2-LFP (Pvalb, T1)': 'N600_pvalb_T1_lfp',
         'T3b 180 deg (Pvalb)': 'N600_pvalb_T3b_p180_lfp',
         'T3b 0 deg control (Pvalb)': 'N600_pvalb_T3b_lfp',
         'S3-LFP (uniform PV+, T1)': 'N600_uniform_T1_lfp',
         'T3b 180 deg (uniform PV+)': 'N600_uniform_T3b_p180_lfp'}


def healthy_of(cond):
    return re.sub(r'_T3b(_p\d+)?', '_T1', cond)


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


def peak(P, xs, x_pv):
    P = np.asarray(P, float)
    m = P.mean(0)
    i = int(np.argmax(m))
    xm = float(xs[i])
    edge = i in (0, len(xs) - 1)
    j = 1 + int(np.argmax(m[1:-1]))  # maximum excluding the two end positions (boundary contacts / pairs)
    return dict(x_max=xm, x_rel_pv=round(xm - x_pv, 3), where='edge' if edge else 'interior',
                x_max_interior=float(xs[j]), seed_argmax_interior=[float(xs[1 + int(np.argmax(p[1:-1]))]) for p in P],
                interior_over_max=float(m[j] / m[i]),
                seed_argmax=[float(xs[int(np.argmax(p))]) for p in P],
                max_over_mean=float(m[i] / m.mean()), dorsal_over_ventral=float(m[-1] / m[0]) if m[0] else np.nan)


def edge_mask(axis_cells, mid, contacts):
    """True for pairs that straddle the nucleus edge: a contact outside the 1st-99th percentile of cell positions."""
    lo, hi = np.percentile(axis_cells, [1, 99])
    c = np.asarray(contacts)
    out = (c < lo) | (c > hi)
    return out[:-1] | out[1:], (float(lo), float(hi))


def bipolar_detail(b, mid, edge):
    """b: one bipolar PD - healthy profile (pairs). Where the maximum is, relative to the edge pairs."""
    b, mid = np.asarray(b), np.asarray(mid)
    inner = ~edge
    imax = float(b[inner].max())
    ends = [k for k in np.flatnonzero(edge)]
    above = [k for k in ends if b[k] > imax]
    names = ['ventral' if k == 0 else 'dorsal' if k == len(b) - 1 else f'pair {mid[k]:.2f}' for k in above]
    where = ('both ends' if len(above) == 2 else f'{names[0]} end' if above else 'interior')
    ki = np.flatnonzero(inner)[int(np.argmax(b[inner]))]
    return dict(where=where, x_max=float(mid[int(np.argmax(b))]), x_max_interior=float(mid[ki]),
                end_over_interior_max={('ventral' if k == 0 else 'dorsal'): float(b[k] / imax) for k in ends},
                interior_profile=b[inner].tolist(), interior_mid=mid[inner].tolist())


def main():
    R = runs()
    _, profs = A.collect()
    summary, curves, per_run = {}, {}, []
    for name, cond in CONDS.items():
        hcond = healthy_of(cond)
        seeds = sorted(s for (c, st, s) in R if c == cond and st == 'PD')
        seeds = [s for s in seeds if (hcond, 'healthy', s) in R]
        if not seeds:
            continue
        pv = np.asarray(profs[(cond, 'PD', seeds[0])]['pvp_density'])
        x_pv = float(A.POS[int(np.argmax(pv))])
        axis_cells = np.asarray(profs[(cond, 'PD', seeds[0])]['axis'])
        summary[name] = dict(cond=cond, healthy_from=hcond, seeds=seeds, x_pv_density_peak=x_pv,
                             healthy_reused=hcond != cond)
        curves[name] = {'x_pv': x_pv}
        for row in R[(cond, 'PD', seeds[0])]:
            g = lambda st, c, s, k: np.asarray(R[(c, st, s)][row][k])
            ax_ = np.asarray(R[(cond, 'PD', seeds[0])][row]['axis'])
            mid = np.asarray(R[(cond, 'PD', seeds[0])][row]['mid'])
            edge, (lo, hi) = edge_mask(axis_cells, mid, ax_)
            dm = np.array([g('PD', cond, s, 'mono') - g('healthy', hcond, s, 'mono') for s in seeds])
            db = np.array([g('PD', cond, s, 'bip') - g('healthy', hcond, s, 'bip') for s in seeds])
            pm = np.array([g('PD', cond, s, 'mono') for s in seeds])
            pb = np.array([g('PD', cond, s, 'bip') for s in seeds])
            canc = np.array([g('PD', cond, s, 'cancel') for s in seeds])
            det = [bipolar_detail(b, mid, edge) for b in db]
            for s, d, cc in zip(seeds, det, canc):
                per_run.append(dict(condition=name, run=f'{cond}_s{s} (healthy {hcond}_s{s})', row=row, **d,
                                    cancellation_by_pair=cc.tolist()))
            summary[name][row] = dict(
                monopolar_PD_minus_healthy=peak(dm, ax_, x_pv), bipolar_PD_minus_healthy=peak(db, mid, x_pv),
                monopolar_PD=peak(pm, ax_, x_pv), bipolar_PD=peak(pb, mid, x_pv),
                bipolar_detail_mean=bipolar_detail(db.mean(0), mid, edge),
                bipolar_where_by_seed=[d['where'] for d in det],
                bipolar_interior_max_by_seed=[d['x_max_interior'] for d in det],
                edge_pairs=mid[edge].tolist(), cell_axis_p1_p99=[lo, hi],
                cancellation_PD_mean=float(canc.mean()), cancellation_PD_by_pair=canc.mean(0).tolist(),
                cancellation_PD_by_pair_sd=canc.std(0).tolist(),
                cancellation_PD_interior_mean=float(canc[:, ~edge].mean()),
                bipolar_over_monopolar_PD=float(pb.mean() / pm.mean()),
                profiles=dict(axis=ax_.tolist(), mid=mid.tolist(), mono_diff=dm.mean(0).tolist(),
                              mono_diff_sd=dm.std(0).tolist(), bip_diff=db.mean(0).tolist(),
                              bip_diff_sd=db.std(0).tolist(), mono_PD=pm.mean(0).tolist(), bip_PD=pb.mean(0).tolist()))
            curves[name][row] = (ax_, dm, mid, db, edge)
        sp = [np.asarray(profs[(cond, 'PD', s)]['raw_beta']) - np.asarray(profs[(hcond, 'healthy', s)]['raw_beta'])
              for s in seeds if (cond, 'PD', s) in profs and (hcond, 'healthy', s) in profs]
        if sp:
            sp = np.array(sp)
            summary[name]['spike_raw_beta_PD_minus_healthy'] = peak(sp, np.asarray(A.POS), x_pv)
            m = sp.mean(0)
            summary[name]['spike_raw_beta_PD_minus_healthy']['x_min'] = float(A.POS[int(np.argmin(m))])
            summary[name]['spike_raw_beta_PD_minus_healthy']['min_over_max'] = float(m.min() / m.max())
            curves[name]['spike'] = (np.asarray(A.POS), sp)
            curves[name]['pv'] = pv
    json.dump(dict(conditions=summary, per_run=per_run), open(os.path.join(HERE, 'lfp.json'), 'w'), indent=1)
    write_md(summary, per_run)
    if curves:
        make_fig(curves)


def write_md(S, per_run):
    f2 = lambda v: f'{v:.2f}'
    L = ['# LFP proxy: beta (15-30 Hz) along the model axis (results/sweetspot/lfp_analysis.py)', '',
         'LFP PROXY: NetPyNE line-source LFP of a 2-D model; dendrites not anatomically oriented. Contacts at 0.1 '
         'spacing; bipolar = adjacent difference at the midpoint. Spike raw beta = 13-30 Hz pairwise cross-power, '
         'kernel sigma 0.12, same runs. T3b 180 deg = main (cortex in phase with STN); 0 deg = anti-physiological '
         'control. Healthy runs: T3b PD - healthy uses the healthy T1 run of the same placement and seed (healthy cortex '
         'unchanged). Edge pairs = a contact outside the 1st-99th percentile of cell positions: the two outer pairs '
         '(0.05, 0.95).', '',
         '## Maxima (PD - healthy, mean over seeds)', '',
         '| condition | signal | row | max (model x) | rel. PV+ peak | seed maxima | max/mean | dorsal/ventral | '
         'max excl. end positions (seeds) | its height / overall max |',
         '|---|---|---|---|---|---|---|---|---|---|']
    for name, s in S.items():
        rows = [('spike raw beta', '-', s.get('spike_raw_beta_PD_minus_healthy'))]
        for row in ('mid', 'above'):
            if row in s:
                rows += [('monopolar LFP beta', row, s[row]['monopolar_PD_minus_healthy']),
                         ('bipolar LFP beta', row, s[row]['bipolar_PD_minus_healthy'])]
        for sig, row, p in rows:
            if p:
                extra = f" (min {p['x_min']:.2f}, {p['min_over_max']:.2f} of max)" if 'x_min' in p else ''
                L.append(f"| {name} | {sig} | {row} | {p['x_max']:.2f} ({p['where']}){extra} | {p['x_rel_pv']:+.2f} | "
                         f"{', '.join(map(f2, p['seed_argmax']))} | {p['max_over_mean']:.2f} | "
                         f"{p['dorsal_over_ventral']:.2f} | {p['x_max_interior']:.2f} "
                         f"({', '.join(map(f2, p['seed_argmax_interior']))}) | {p['interior_over_max']:.2f} |")
    L += ['', '## Bipolar maximum: end pairs or interior (PD - healthy)', '',
          '"ventral end" / "dorsal end" / "both ends" = that end pair (those end pairs) exceed every interior pair; '
          '"interior" = no end pair does. Interior pairs = 0.15 ... 0.85.', '',
          '| condition | row | mean profile | per seed | end pair / interior max (ventral, dorsal) | interior max (mean; seeds) |',
          '|---|---|---|---|---|---|']
    for name, s in S.items():
        for row in ('mid', 'above'):
            if row in s:
                d = s[row]['bipolar_detail_mean']
                e = d['end_over_interior_max']
                L.append(f"| {name} | {row} | {d['where']} | {', '.join(s[row]['bipolar_where_by_seed'])} | "
                         f"{e.get('ventral', np.nan):.2f}, {e.get('dorsal', np.nan):.2f} | {d['x_max_interior']:.2f}; "
                         f"{', '.join(map(f2, s[row]['bipolar_interior_max_by_seed']))} |")
    L += ['', '## Bipolar profile over interior pairs only (PD - healthy, mean over seeds, each row / its own interior max)', '']
    first = next(iter(S.values()))
    mids = first['mid']['bipolar_detail_mean']['interior_mid']
    L += ['| condition | row | ' + ' | '.join(f'{m:.2f}' for m in mids) + ' |', '|---|---|' + '---|' * len(mids)]
    for name, s in S.items():
        for row in ('mid', 'above'):
            if row in s:
                b = np.asarray(s[row]['bipolar_detail_mean']['interior_profile'])
                L.append(f'| {name} | {row} | ' + ' | '.join(
                    (f'**{v:.2f}**' if v == b.max() else f'{v:.2f}') for v in b / b.max()) + ' |')
    L += ['', '## Cancelled fraction per pair, 1 - P_bip / (P_k + P_k+1), PD, mean over seeds (edge pairs in italics)', '']
    allmid = first['mid']['profiles']['mid']
    L += ['| condition | row | ' + ' | '.join(f'{m:.2f}' for m in allmid) + ' | mean | interior mean | bip/mono |',
          '|---|---|' + '---|' * (len(allmid) + 3)]
    for name, s in S.items():
        for row in ('mid', 'above'):
            if row in s:
                c = s[row]['cancellation_PD_by_pair']
                ep = set(s[row]['edge_pairs'])
                cells = [(f'*{v:.2f}*' if m in ep else f'{v:.2f}') for m, v in zip(allmid, c)]
                L.append(f'| {name} | {row} | ' + ' | '.join(cells) + f" | {s[row]['cancellation_PD_mean']:.2f} | "
                         f"{s[row]['cancellation_PD_interior_mean']:.2f} | {s[row]['bipolar_over_monopolar_PD']:.2f} |")
    L += ['', '## Every run', '',
          '| run | row | bipolar max | where | interior max | cancellation per pair (0.05 ... 0.95) |', '|---|---|---|---|---|---|']
    for r in per_run:
        L.append(f"| {r['run']} | {r['row']} | {r['x_max']:.2f} | {r['where']} | {r['x_max_interior']:.2f} | "
                 + ' '.join(f'{v:.2f}' for v in r['cancellation_by_pair']) + ' |')
    open(os.path.join(HERE, 'lfp.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


def make_fig(curves):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    pal = {'spike': '#257de0', 'mono': '#f47230', 'bip': '#00b894'}
    nc = min(3, len(curves))
    nr = int(np.ceil(len(curves) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(5.2 * nc, 4 * nr), squeeze=False)
    for ax in axs.ravel()[len(curves):]:
        ax.axis('off')
    for ax, (name, c) in zip(axs.ravel(), curves.items()):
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
            x, dm, mid, db, edge = c['mid']
            for m in mid[edge]:
                ax.axvspan(m - 0.05, m + 0.05, color='#f3f3f3', lw=0, zorder=0)
            draw(x, dm, pal['mono'], 'LFP monopolar (mid row)')
            draw(mid, db, pal['bip'], 'LFP bipolar (mid row)')
        if 'above' in c:
            x, dm, mid, db, _ = c['above']
            draw(x, dm, pal['mono'], 'monopolar (row above slab)', ls=':', lw=1.2)
            draw(mid, db, pal['bip'], 'bipolar (row above slab)', ls=':', lw=1.2)
        ax.axvline(c['x_pv'], color='#555', lw=0.8, ls='--')
        ax.axhline(0, color='#999', lw=0.6)
        ax.set_title(f'{name}\nPD - healthy beta, each scaled to its own max (+-1 sd, 3 seeds)', fontsize=8.5, loc='left')
        ax.set_xlabel('model axis (x = 1 labelled dorsolateral: assumption)', fontsize=8)
        ax.set_xlim(0, 1)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        ax.legend(fontsize=7, frameon=False, loc='lower center')
    fig.text(0.01, 0.005, 'LFP PROXY (line-source, 2-D model, non-anatomical dendrites). Dashed: PV+ density peak of the '
             'condition. Light grey bands: bipolar pairs straddling the nucleus edge.',
             fontsize=7, color='#666')
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(HERE, 'fig_lfp.png'), dpi=150)


if __name__ == '__main__':
    main()
