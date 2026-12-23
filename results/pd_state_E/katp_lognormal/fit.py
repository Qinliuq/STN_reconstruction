"""Fit a lognormal K_ATP density distribution (same for PV+ and PV-) to McIver et al. 2019 in isolated cells.

Targets (McIver Table S1): population autonomous rate x 2.7/9.4 = 0.287 of control, and 55% of cells autonomously active.
Model population = 20% PV+ / 80% PV- (netParams.PVPproportion). Control = no K_ATP (healthy state has none).
  R(m, s) = 0.2 E[r_PVP(g)] + 0.8 E[r_PVN(g)],  A(m, s) = 0.2 P[PVP active] + 0.8 P[PVN active],  g ~ LogN(median m, log-sd s)
using the isolated-cell lookup (lookup.npz, src/katp_population.py --grid: rate over 2-6 s; active = >= 2 spikes in 4 s).
Expectations by Gauss-Hermite-like quadrature on 2001 standard-normal quantiles; lookup interpolated in log10 g (rate linear,
activity nearest-neighbour). Loss = (R/R0 / 0.287 - 1)^2 + (A / 0.55 - 1)^2 over a (log10 m, s) grid, then refined.
Known stated mismatch: control model population is 100% active vs McIver 80%.
Usage: python results/pd_state_E/katp_lognormal/fit.py   (writes fit.json, fit.png)
"""
import json
import os

import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
FP = 0.2
T_RATE, T_ACT = 2.7 / 9.4, 0.55
L = np.load(os.path.join(HERE, 'lookup.npz'))
G = L['density']
lg = np.log10(G[1:])
Z = norm.ppf((np.arange(2001) + 0.5) / 2001)


def table(t):
    r, a = L[f'rate_{t}'], (L[f'nspk_{t}'] >= 2).astype(float)
    return r, a


TAB = {t: table(t) for t in ('PVP', 'PVN')}


def at(t, g):
    r, a = TAB[t]
    x = np.log10(np.maximum(g, 1e-30))
    rr = np.where(g < G[1], r[0], np.interp(x, lg, r[1:]))  # below the grid: the no-K_ATP value
    idx = np.clip(np.searchsorted(lg, x), 0, len(lg) - 1)
    idx = np.where((idx > 0) & (np.abs(lg[np.maximum(idx - 1, 0)] - x) < np.abs(lg[idx] - x)), idx - 1, idx)
    aa = np.where(g < G[1], a[0], a[1:][idx])
    return rr, aa


R0 = FP * TAB['PVP'][0][0] + (1 - FP) * TAB['PVN'][0][0]


def pop(m, s):
    g = m * np.exp(s * Z)
    rP, aP = at('PVP', g)
    rN, aN = at('PVN', g)
    return dict(R=FP * rP.mean() + (1 - FP) * rN.mean(), A=FP * aP.mean() + (1 - FP) * aN.mean(),
                rP=rP.mean(), rN=rN.mean(), aP=aP.mean(), aN=aN.mean())


def loss(p):
    q = pop(10 ** p[0], p[1])
    return (q['R'] / R0 / T_RATE - 1) ** 2 + (q['A'] / T_ACT - 1) ** 2


def main():
    lm = np.linspace(-8, -3, 101)
    ss = np.linspace(0.05, 5, 100)
    Lg = np.array([[loss((a, b)) for b in ss] for a in lm])
    i, j = np.unravel_index(np.argmin(Lg), Lg.shape)
    best = minimize(loss, [lm[i], ss[j]], method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-10))
    m, s = 10 ** best.x[0], best.x[1]
    q = pop(m, s)
    # other near-solutions: grid points with loss < 0.01 (both targets within ~7%)
    near = [(float(10 ** lm[a]), float(ss[b]), float(Lg[a, b])) for a, b in zip(*np.where(Lg < 0.01))]
    out = dict(R0=float(R0), target_rate_ratio=T_RATE, target_active=T_ACT, median=float(m), sigma=float(s), loss=float(best.fun),
               rate_ratio=float(q['R'] / R0), active=float(q['A']), PVP_rate=float(q['rP']), PVN_rate=float(q['rN']),
               PVP_active=float(q['aP']), PVN_active=float(q['aN']), n_grid_near=len(near),
               near_median_range=[min(x[0] for x in near), max(x[0] for x in near)] if near else None,
               near_sigma_range=[min(x[1] for x in near), max(x[1] for x in near)] if near else None)
    json.dump(out, open(os.path.join(HERE, 'fit.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
    for t, c in (('PVP', 'tab:orange'), ('PVN', 'tab:green')):
        ax[0].semilogx(G[1:], TAB[t][0][1:], '.-', color=c, label=f'{t} rate (Hz)')
    ax[0].axvline(m, color='k', ls='--')
    xs = np.logspace(-9, -2, 400)
    ax0b = ax[0].twinx()
    ax0b.semilogx(xs, norm.pdf(np.log(xs / m) / s), color='0.5', lw=1)
    ax[0].set_xlabel('K_ATP density (S/cm²)'); ax[0].legend(fontsize=8); ax[0].set_title('isolated-cell lookup; fitted lognormal (grey)')
    im = ax[1].pcolormesh(ss, lm, np.log10(Lg + 1e-6), shading='auto')
    ax[1].plot(s, np.log10(m), 'r*', ms=12); ax[1].set_xlabel('sigma'); ax[1].set_ylabel('log10 median'); fig.colorbar(im, ax=ax[1])
    ax[1].set_title('log10 loss')
    RR = np.array([[pop(10 ** a, b)['R'] / R0 for b in ss] for a in lm])
    AA = np.array([[pop(10 ** a, b)['A'] for b in ss] for a in lm])
    c1 = ax[2].contour(ss, lm, RR, levels=[T_RATE], colors='tab:blue')
    c2 = ax[2].contour(ss, lm, AA, levels=[T_ACT], colors='tab:red')
    ax[2].plot(s, np.log10(m), 'k*', ms=12)
    ax[2].set_title('blue: rate ×0.287; red: 55% active'); ax[2].set_xlabel('sigma')
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fit.png'), dpi=110)


if __name__ == '__main__':
    main()
