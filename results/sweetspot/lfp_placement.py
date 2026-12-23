"""Sweet-spot placement seeds and soft boundary (results/sweetspot): LFP proxy and spike beta per network placement.

Placement p = network seeds loc = p, conn = 3 + p (p = 1: every earlier run). Conditions, measured Pvalb, 603 cells:
  S2       T1 (uniform cortical rate)                    p = 1 (runs ..._lfp), p = 2, 3 (runs ..._loc<p>_lfpx)
  T3b-180  motor-territory cortical beta at 180 deg      same
  + shell  p = 2 with the low-beta shell (cfg.lfp_shell; runs ..._loc2_lfpx_shell)
PD - healthy per input seed (T3b-180 uses the healthy T1 run of the same placement and seed), mean over 3 seeds.
LFP PROXY (see lfp_analysis.py). Two contact sets:
  core      contacts 0, 0.1, ..., 1 (all runs; p = 1 has only these). Same reading as lfp_analysis.py: edge pairs =
            a contact outside the 1st-99th percentile of the cells' axis positions (the pairs at 0.05 and 0.95);
            "which end wins" = the end pair(s) above every interior pair.
  extended  contacts -0.2 ... 1.2 (p = 2, 3 and shell): 0.2 beyond both ends of the nucleus, no STN cells there
            (with the shell: shell cells there). Bipolar pairs at -0.15 ... 1.15.
Spike raw beta: analyze_sweetspot.py profiles (kernel sigma 0.12, 13-30 Hz pairwise cross-power).
Outputs: placement.json, placement.md, fig_placement.png.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze_sweetspot as A  # noqa: E402
import lfp_analysis as LA  # noqa: E402

RUNS = A.RUNS
SEEDS = [1, 2, 3]
# name -> (PD condition, healthy condition, placement, has extended contacts)
CONDS = {}
for p in (1, 2, 3):
    tag = '_lfp' if p == 1 else f'_loc{p}_lfpx'
    CONDS[f'S2, placement {p}'] = (f'N600_PD_pvalb_T1{tag}', f'N600_healthy_pvalb_T1{tag}', p, p > 1)
    CONDS[f'T3b-180, placement {p}'] = (f'N600_PD_pvalb_T3b_p180{tag}', f'N600_healthy_pvalb_T1{tag}', p, p > 1)
CONDS['S2, placement 2 + shell'] = ('N600_PD_pvalb_T1_loc2_lfpx_shell', 'N600_healthy_pvalb_T1_loc2_lfpx_shell', 2, True)
CONDS['T3b-180, placement 2 + shell'] = ('N600_PD_pvalb_T3b_p180_loc2_lfpx_shell', 'N600_healthy_pvalb_T1_loc2_lfpx_shell', 2, True)


def have(d):
    return os.path.exists(os.path.join(RUNS, d, 'model_output_lfp.npz'))


def subset(r, keep):
    """Restrict one row of lfp_analysis.analyse output to contacts with axis in keep (adjacent pairs only)."""
    ax = np.asarray(r['axis'])
    i = np.flatnonzero(keep(ax))
    out = dict(axis=ax[i].tolist(), mono=np.asarray(r['mono'])[i].tolist())
    j = i[:-1][np.diff(i) == 1]  # pair k = (k, k+1)
    out['mid'] = np.asarray(r['mid'])[j].tolist()
    out['bip'] = np.asarray(r['bip'])[j].tolist()
    out['cancel'] = np.asarray(r['cancel'])[j].tolist()
    return out


def shell_rates(d):
    f = os.path.join(RUNS, d, 'model_output_shell.npz')
    if not os.path.exists(f):
        return None
    s = np.load(f)
    T = (float(s['t1']) - float(s['t0'])) / 1000
    k = s['spkt'] >= s['t0']
    r = np.array([(s['spkid'][k] == g).sum() / T for g in s['gids']])
    return dict(n=int(len(r)), mean=float(r.mean()), min=float(r.min()), max=float(r.max()), silent=int((r == 0).sum()))


def main():
    _, profs = A.collect()
    S, curves = {}, {}
    for name, (pdc, hc, p, ext) in CONDS.items():
        seeds = [s for s in SEEDS if have(f'{pdc}_s{s}') and have(f'{hc}_s{s}')]
        if not seeds:
            continue
        ck = lambda d: d.replace('_PD_', '_').replace('_healthy_', '_')
        cp, ch = ck(pdc), ck(hc)
        pr = profs.get((cp, 'PD', seeds[0]))
        axis_cells = np.asarray(pr['axis'])
        x_pv = float(A.POS[int(np.argmax(pr['pvp_density']))])
        x_dens = float(A.POS[int(np.argmax(pr['density']))])
        E = {'PD': {s: LA.analyse(os.path.join(RUNS, f'{pdc}_s{s}')) for s in seeds},
             'healthy': {s: LA.analyse(os.path.join(RUNS, f'{hc}_s{s}')) for s in seeds}}
        out = dict(pd_runs=pdc, healthy_runs=hc, placement=p, seeds=seeds, x_pv_density_peak=x_pv,
                   x_total_density_peak=x_dens, cell_axis_p1_p99=np.percentile(axis_cells, [1, 99]).tolist())
        sp = np.array([np.asarray(profs[(cp, 'PD', s)]['raw_beta']) - np.asarray(profs[(ch, 'healthy', s)]['raw_beta'])
                       for s in seeds])
        out['spike'] = LA.peak(sp, np.asarray(A.POS), x_pv)
        out['spike']['min_over_max'] = float(sp.mean(0).min() / sp.mean(0).max())
        neff = np.asarray(profs[(cp, 'PD', seeds[0])].get('n_eff', [np.inf]))
        out['n_eff_below_8_at'] = [float(x) for x, v in zip(A.POS, neff) if v < 8]
        curves[name] = dict(spike=(np.asarray(A.POS), sp), x_pv=x_pv)
        sh = [shell_rates(f'{d}_s{s}') for d in (pdc, hc) for s in seeds]
        if sh[0] is not None:
            out['shell_rates'] = dict(PD=[x for x in sh[:len(seeds)]], healthy=[x for x in sh[len(seeds):]])
        for row in E['PD'][seeds[0]]:
            res = {}
            sets = [('core', lambda a: (a > -1e-9) & (a < 1 + 1e-9))] + ([('extended', lambda a: np.ones(len(a), bool))] if ext else [])
            for setname, keep in sets:
                g = lambda st, s: subset(E[st][s][row], keep)
                ax_ = np.asarray(g('PD', seeds[0])['axis'])
                mid = np.asarray(g('PD', seeds[0])['mid'])
                dm = np.array([np.subtract(g('PD', s)['mono'], g('healthy', s)['mono']) for s in seeds])
                db = np.array([np.subtract(g('PD', s)['bip'], g('healthy', s)['bip']) for s in seeds])
                canc = np.array([g('PD', s)['cancel'] for s in seeds])
                r = dict(monopolar=LA.peak(dm, ax_, x_pv), bipolar=LA.peak(db, mid, x_pv),
                         profiles=dict(axis=ax_.tolist(), mid=mid.tolist(), mono=dm.mean(0).tolist(),
                                       bip=db.mean(0).tolist(), bip_sd=db.std(0).tolist()),
                         cancellation_by_pair=canc.mean(0).tolist())
                if setname == 'core':
                    edge, _ = LA.edge_mask(axis_cells, mid, ax_)
                    det = [LA.bipolar_detail(b, mid, edge) for b in db]
                    r['bipolar_where_mean'] = LA.bipolar_detail(db.mean(0), mid, edge)['where']
                    r['bipolar_where_by_seed'] = [d['where'] for d in det]
                    r['bipolar_end_over_interior'] = LA.bipolar_detail(db.mean(0), mid, edge)['end_over_interior_max']
                    r['bipolar_interior_max'] = LA.bipolar_detail(db.mean(0), mid, edge)['x_max_interior']
                else:
                    m = db.mean(0)
                    k95 = int(np.argmin(np.abs(mid - 0.95)))
                    k05 = int(np.argmin(np.abs(mid - 0.05)))
                    inner = (mid > 0.1) & (mid < 0.9)
                    r['bipolar_max_by_seed'] = [float(mid[int(np.argmax(b))]) for b in db]
                    r['pair_0.95_over_inner_max'] = float(m[k95] / m[inner].max())
                    r['pair_0.05_over_inner_max'] = float(m[k05] / m[inner].max())
                    r['dorsal_beyond'] = {f'{x:.2f}': float(v / m[k95]) for x, v in zip(mid, m) if x > 0.96}
                    r['ventral_beyond'] = {f'{x:.2f}': float(v / m[k05]) for x, v in zip(mid, m) if x < 0.04}
                    r['mono_beyond_over_max'] = {f'{x:.1f}': float(v / dm.mean(0).max()) for x, v in zip(ax_, dm.mean(0)) if x < 0 or x > 1}
                res[setname] = r
                curves[name].setdefault(row, {})[setname] = (ax_, dm, mid, db)
            out[row] = res
        S[name] = out
    json.dump(S, open(os.path.join(HERE, 'placement.json'), 'w'), indent=1)
    write_md(S)
    make_fig(curves)


def write_md(S):
    f2 = lambda v: f'{v:.2f}'
    seedl = lambda xs: ', '.join(f2(x) for x in xs)
    L = ['# Placement seeds and soft boundary (results/sweetspot/lfp_placement.py)', '',
         'Measured Pvalb, 603 cells, 3 input seeds; PD - healthy. Placement p: seeds loc = p, conn = 3 + p (p = 1: the '
         'earlier runs). LFP PROXY (line-source, 2-D model). "core" = contacts 0 ... 1 (comparable with every earlier '
         'run); "extended" = -0.2 ... 1.2 (no STN cells beyond 0 and 1; with the shell, shell cells there).', '',
         '## Maxima (model x)', '',
         '| condition | total density peak | PV+ density peak | spike raw beta max (seeds) | min/max | monopolar max mid / above (seeds) | bipolar core: where (per seed), mid / above | bipolar core interior max mid / above | n_eff < 8 |',
         '|---|---|---|---|---|---|---|---|---|']
    for n, o in S.items():
        mono = ' / '.join(f"{f2(o[r]['core']['monopolar']['x_max'])} ({seedl(o[r]['core']['monopolar']['seed_argmax'])})" for r in ('mid', 'above'))
        bw = ' / '.join(f"{o[r]['core']['bipolar_where_mean']} ({', '.join(o[r]['core']['bipolar_where_by_seed'])})" for r in ('mid', 'above'))
        bi = ' / '.join(f2(o[r]['core']['bipolar_interior_max']) for r in ('mid', 'above'))
        L.append(f"| {n} | {f2(o['x_total_density_peak'])} | {f2(o['x_pv_density_peak'])} | {f2(o['spike']['x_max'])} "
                 f"({seedl(o['spike']['seed_argmax'])}) | {f2(o['spike']['min_over_max'])} | {mono} | {bw} | {bi} | "
                 f"{', '.join(f2(x) for x in o['n_eff_below_8_at']) or '-'} |")
    L += ['', '## Bipolar end pair / interior max, core contacts (ventral, dorsal)', '',
          '| condition | mid | above |', '|---|---|---|']
    for n, o in S.items():
        L.append(f"| {n} | " + ' | '.join(', '.join(f"{k} {f2(v)}" for k, v in o[r]['core']['bipolar_end_over_interior'].items()) for r in ('mid', 'above')) + ' |')
    ext = {n: o for n, o in S.items() if 'extended' in o['mid']}
    if ext:
        L += ['', '## Extended row (-0.2 ... 1.2): does the dorsal-end bipolar peak survive, and where does it move?', '',
              '| condition | row | bipolar max (seeds) | pair 0.95 / inner max (0.15-0.85) | pairs beyond 1 / pair 0.95 | pair 0.05 / inner max | pairs below 0 / pair 0.05 | monopolar max | monopolar beyond the ends / max |',
              '|---|---|---|---|---|---|---|---|---|']
        for n, o in ext.items():
            for r in ('mid', 'above'):
                e = o[r]['extended']
                L.append(f"| {n} | {r} | {f2(e['bipolar']['x_max'])} ({seedl(e['bipolar_max_by_seed'])}) | "
                         f"{f2(e['pair_0.95_over_inner_max'])} | {', '.join(f'{k}: {f2(v)}' for k, v in e['dorsal_beyond'].items())} | "
                         f"{f2(e['pair_0.05_over_inner_max'])} | {', '.join(f'{k}: {f2(v)}' for k, v in e['ventral_beyond'].items())} | "
                         f"{f2(e['monopolar']['x_max'])} | {', '.join(f'{k}: {f2(v)}' for k, v in e['mono_beyond_over_max'].items())} |")
        L += ['', '## Extended bipolar profile (PD - healthy, mean over seeds, / its maximum)', '']
        mids = ext[next(iter(ext))]['mid']['extended']['profiles']['mid']
        L += ['| condition | row | ' + ' | '.join(f'{m:.2f}' for m in mids) + ' |', '|---|---|' + '---|' * len(mids)]
        for n, o in ext.items():
            for r in ('mid', 'above'):
                b = np.asarray(o[r]['extended']['profiles']['bip'])
                L.append(f'| {n} | {r} | ' + ' | '.join(f2(v) for v in b / b.max()) + ' |')
        L += ['', '## Cancelled fraction per pair, extended row, PD (mean over seeds)', '',
              '| condition | row | ' + ' | '.join(f'{m:.2f}' for m in mids) + ' |', '|---|---|' + '---|' * len(mids)]
        for n, o in ext.items():
            for r in ('mid', 'above'):
                L.append(f'| {n} | {r} | ' + ' | '.join(f2(v) for v in o[r]['extended']['cancellation_by_pair']) + ' |')
    sh = {n: o['shell_rates'] for n, o in S.items() if 'shell_rates' in o}
    if sh:
        L += ['', '## Shell cells (firing rate, Hz, t >= 500 ms)', '', '| condition | state | per seed: mean (min-max), silent |', '|---|---|---|']
        for n, d in sh.items():
            for st in ('PD', 'healthy'):
                L.append(f"| {n} | {st} | " + '; '.join(f"{x['mean']:.1f} ({x['min']:.1f}-{x['max']:.1f}), {x['silent']}" for x in d[st]) + ' |')
    open(os.path.join(HERE, 'placement.md'), 'w').write('\n'.join(L) + '\n')


def make_fig(curves):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    names = list(curves)
    nc = 3
    nr = int(np.ceil(len(names) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(5.2 * nc, 3.8 * nr), squeeze=False)
    for a, n in zip(axs.flat, names):
        c = curves[n]
        xs, sp = c['spike']
        m = sp.mean(0)
        a.plot(xs, m / m.max(), '-o', ms=3, color='#1f6feb', label='spike raw beta')
        for row, ls in (('mid', '-'), ('above', ':')):
            d = c.get(row, {})
            key = 'extended' if 'extended' in d else 'core'
            if key not in d:
                continue
            ax_, dm, mid, db = d[key]
            mm, bb = dm.mean(0), db.mean(0)
            a.plot(ax_, mm / mm.max(), ls, color='#e8590c', label=f'monopolar ({row})')
            a.plot(mid, bb / bb.max(), ls, color='#0ca678', marker='.' if ls == '-' else None, label=f'bipolar ({row})')
        a.axvspan(-0.25, 0, color='0.93'); a.axvspan(1, 1.25, color='0.93')
        a.axvline(c['x_pv'], color='0.4', ls='--', lw=0.8)
        a.set_xlim(-0.25, 1.25); a.set_ylim(-0.05, 1.1)
        a.set_title(f'{n}\nPD - healthy, each / its max (3 seeds)', fontsize=9, loc='left')
        a.set_xlabel('model axis (x = 1 labelled dorsolateral: assumption)', fontsize=8)
        a.tick_params(labelsize=8)
    for a in axs.flat[len(names):]:
        a.axis('off')
    axs.flat[0].legend(fontsize=7, frameon=False)
    fig.text(0.01, 0.005, 'LFP PROXY (line-source, 2-D model). Grey: beyond the nucleus ends (no STN cells; shell cells in '
             'the shell runs). Dashed: PV+ density peak.', fontsize=7, color='0.4')
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(os.path.join(HERE, 'fig_placement.png'), dpi=150)


if __name__ == '__main__':
    main()
