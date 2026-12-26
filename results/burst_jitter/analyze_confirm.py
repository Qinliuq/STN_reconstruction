"""603-cell confirmation of the picked volley-jitter package (sweeps/burst_jitter_603.py) against the current full PD
state (F-P, sigma_j = 0: N600_PD_pvalb_T3b_p180_full_lfp), same seeds, same healthy runs.

All estimators are the existing ones: analyze_direction.readouts (directions), analyze_sweetspot (spike profiles),
lfp_analysis (bipolar LFP), analyze_scaleup (per-type normalised beta, PPC). Labels = the status rule of
results/sweetspot_fullPD/analyze_fullPD.py (old = current full state, new = jittered):
  holds   = same direction in every seed, maximum within 0.10 of the old position (same edge / interior class)
  weakens = same direction in the seed mean but some seeds out, or the effect less than half the old size (log scale for ratios)
  fails   = direction flips in the seed mean, or the position moves by more than 0.10

Usage: python results/burst_jitter/analyze_confirm.py [--baseline-only]
--baseline-only: compares the current full state with itself and checks it against the published values.
Outputs: confirm_tables.md, confirm.json (confirm.md is written from these)
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for p in ('sweetspot_fullPD', 'scaleup', 'sweetspot', 'pd_direction'):
    sys.path.insert(0, os.path.join(ROOT, 'results', p))
import analyze_direction as D  # noqa: E402
import analyze_fullPD as F  # noqa: E402  (status rule)
import analyze_scaleup as SU  # noqa: E402
import analyze_sweetspot as A  # noqa: E402
import lfp_analysis as LA  # noqa: E402

SEEDS = (1, 2, 3)
H, OLD, NEW = 'N600_healthy_pvalb_T1_lfp', 'N600_PD_pvalb_T3b_p180_full_lfp', 'N600_PD_pvalb_T3b_p180_full_jitter_lfp'
POS = np.asarray(A.POS)
DIRS = [('rate', 'rate (Hz)'), ('burst_rate', 'burst rate (/s)'), ('burst_frac', 'burst fraction'), ('norm_beta', 'normalised beta'),
        ('sync', 'synchrony'), ('cv', 'CV'), ('intraburst_hz', 'intraburst rate (Hz)')]
PROF = [('raw_beta', True, 'raw beta, PD - healthy'), ('raw_beta', False, 'raw beta, PD'), ('nu_m', False, 'nu*m, PD'),
        ('norm_beta', False, 'normalised beta, PD'), ('ppc', False, 'PPC, PD'), ('rate', False, 'rate, PD')]


def one(a):
    lab, s = a
    p = os.path.join(A.RUNS, f'{lab}_s{s}')
    ref = D.load('sweetspot', OLD, s)[0] if lab == H else None
    r = D.readouts(*D.load('sweetspot', lab, s), ref=ref)
    _, prof = A.analyse_run(p)
    t = SU.analyse_run(p)[0] if lab != H else {}
    return a, dict(dir={k: float(v) for k, v in r.items() if k != 'config'}, prof=prof, lfp=LA.analyse(p),
                   type={k: float(t[k]) for k in ('norm_beta_PVP', 'norm_beta_PVN', 'ppc_PVP', 'ppc_PVN', 'rate_PVP', 'rate_PVN') if k in t})


def main():
    base = '--baseline-only' in sys.argv
    new = OLD if base else NEW
    with ProcessPoolExecutor(int(os.environ.get('JOBS', 3))) as ex:
        R = dict(ex.map(one, [(l, s) for l in dict.fromkeys((H, OLD, new)) for s in SEEDS]))
    g = lambda lab, *k: np.array([_get(R[(lab, s)], k) for s in SEEDS], float)
    L, J = [], {}
    f = lambda v: ', '.join(f'{x:.3g}' for x in v)

    def row(name, old, nw, st):
        L.append(f'| {name} | {old} | {nw} | {st} |')
        J[name] = dict(old=old, new=nw, status=st)

    def section(t):
        L.extend(['', f'### {t}', '', '| check | current full state | with jitter | status |', '|---|---|---|---|'])

    section('Directions (healthy -> PD, seed mean; PD/healthy per seed)')
    for k, name in DIRS:
        h, o, n = g(H, 'dir', k), g(OLD, 'dir', k), g(new, 'dir', k)
        ro, rn = o.mean() / h.mean(), n.mean() / h.mean()
        # status() on the PD/healthy ratio (log size); burst measures are MEANT to shrink, so for them only direction counts
        shrink = k in ('burst_rate', 'burst_frac', 'cv', 'intraburst_hz')
        st = F.status(ro > 1, list(n > h) + [rn > 1], mag_old=None if shrink else np.log(ro), mag_new=None if shrink else np.log(rn))
        row(name, f'{h.mean():.3g} -> {o.mean():.3g} (x{ro:.2f}: {f(o / h)})',
            f'{h.mean():.3g} -> {n.mean():.3g} (x{rn:.2f}: {f(n / h)}); {int((n > h).sum())}/3 up', st)
    lo = g(new, 'dir', 'below1')
    row('PD cells below 1 Hz (3 seeds)', f"{int(g(OLD, 'dir', 'below1').sum())}", f'{int(lo.sum())}', 'holds' if not lo.sum() else 'fails')

    section('Sweet spot, spikes (maximum on the model axis, 1 = dorsolateral; d/v = dorsal/ventral end; per seed)')
    for k, diff, name in PROF:
        c = lambda lab: g(lab, 'prof', k) - (g(H, 'prof', k) if diff else 0)
        o, n = c(OLD), c(new)
        xo, xn = POS[o.mean(0).argmax()], POS[n.mean(0).argmax()]
        (do, po), (dn, pn) = F.dv(o), F.dv(n)
        st = F.status(do > 1, [x > 1 for x in pn] + [dn > 1], xo, xn, np.log(do), np.log(dn), F.edge(xo), F.edge(xn))
        row(name, f'max {xo:.2f} ({f(POS[o.argmax(1)])}); d/v {do:.2f} ({f(po)})',
            f'max {xn:.2f} ({f(POS[n.argmax(1)])}); d/v {dn:.2f} ({f(pn)})', st)

    section('Bipolar LFP, PD - healthy (15-30 Hz)')
    for r in ('mid', 'above'):
        mid = np.array(R[(OLD, 1)]['lfp'][r]['mid'])
        edge, _ = LA.edge_mask(np.array(R[(OLD, 1)]['prof']['axis']), mid, R[(OLD, 1)]['lfp'][r]['axis'])
        d = {}
        for lab in (OLD, new):
            b = g(lab, 'lfp', r, 'bip') - g(H, 'lfp', r, 'bip')
            q = [LA.bipolar_detail(x, mid, edge) for x in [*b, b.mean(0)]]
            d[lab] = [(z['where'], z['x_max'], z['end_over_interior_max']['dorsal']) for z in q]
        o, n = d[OLD], d[new]
        st = F.status(o[-1][2] > 1, [z[2] > 1 for z in n], o[-1][1], n[-1][1], np.log(o[-1][2]), np.log(n[-1][2]), F.edge(o[-1][1]), F.edge(n[-1][1]))
        row(f'{r} row', *[f"max pair {z[-1][1]:.2f}, {z[-1][0]} ({f(y[1] for y in z[:-1])}); dorsal end/interior {z[-1][2]:.2f} ({f(y[2] for y in z[:-1])})"
                          for z in (o, n)], st)

    section('Cell types, per spike (PV- / PV+)')
    for k, name in (('norm_beta', 'normalised beta'), ('ppc', 'PPC')):
        (op, on), (np_, nn) = [(g(l, 'type', f'{k}_PVP'), g(l, 'type', f'{k}_PVN')) for l in (OLD, new)]
        ro, rn = on.mean() / op.mean(), nn.mean() / np_.mean()
        st = F.status(ro > 1, list(nn > np_) + [rn > 1], mag_old=np.log(ro), mag_new=np.log(rn))
        row(name, f'PV+ {op.mean():.3f}, PV- {on.mean():.3f}; ratio {ro:.2f} ({f(on / op)})',
            f'PV+ {np_.mean():.3f}, PV- {nn.mean():.3f}; ratio {rn:.2f} ({f(nn / np_)})', st)
    print('\n'.join(L))
    if base:
        return
    open(os.path.join(HERE, 'confirm_tables.md'), 'w').write('\n'.join(L).strip() + '\n')
    json.dump(J, open(os.path.join(HERE, 'confirm.json'), 'w'), indent=1)


def _get(x, ks):
    for k in ks:
        x = x[k]
    return x


if __name__ == '__main__':
    main()
