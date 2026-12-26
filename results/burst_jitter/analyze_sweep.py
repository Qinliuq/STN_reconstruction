"""Volley jitter sweep in the full PD state (sweeps/burst_jitter.py): readouts, pick rule, figure.

Readouts are those of results/pd_direction/analyze_direction.py, unchanged; healthy PPC is scored against the same seed's
c = 0.2, sigma_j = 0 PD phase (null reference). ctx_g_sd is the SD over time (0.5-3 s) of a cell's summed cortical
conductance (nS), mean over cells, logged by src/stn_inputs.py. PD/healthy = ratio of the seed means (as directions.csv there);
the seed range is given too.

PICK RULE (fixed before any sweep result): among packages with rate, burst rate, burst fraction, normalised beta and synchrony
up in 5/5 seeds and no PD cell below 1 Hz, take the smallest PD/healthy burst fraction with PD/healthy rate >= 1.4.
Tie = equal PD/healthy burst fraction at 2 decimals; then the smaller c. If none pass: report the closest and stop.

Usage: python results/burst_jitter/analyze_sweep.py
Outputs: per_seed.csv, sweep.csv, pick.json, fig_jitter.png
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'results', 'pd_direction'))
import analyze_direction as D  # noqa: E402

SEEDS, SIGMAS, CS = (1, 2, 3, 4, 5), (0, 2, 5, 10, 20), (0.2, 0.3)
FEATS = ['rate', 'burst_rate', 'burst_frac', 'intraburst_hz', 'cv', 'norm_beta', 'sync', 'ppc', 'ctx_g_sd']
RATE_MIN = 1.4


def one(a):
    lab, s = a
    d, m = D.load('burst_jitter', lab, s)
    ref = D.load('burst_jitter', 'c0.2_j0', s)[0] if lab == 'healthy' else None
    r = D.readouts(d, m, ref=ref)
    r['ctx_g_sd'], r['ctx_g_mean'] = float(np.mean(d['ctx_g_sd_cell'])), float(np.mean(d['ctx_g_mean_cell']))
    return dict(label=lab, seed=s, **r)


def main():
    labs = [('healthy', np.nan, np.nan)] + [(f'c{c:g}_j{j:g}', c, j) for c in CS for j in SIGMAS]
    with ProcessPoolExecutor(4) as ex:
        P = pd.DataFrame(list(ex.map(one, [(l[0], s) for l in labs for s in SEEDS])))
    P.to_csv(os.path.join(HERE, 'per_seed.csv'), index=False, float_format='%.6g')
    H = P[P.label == 'healthy'].set_index('seed')
    rows = []
    for lab, c, j in labs[1:]:
        q = P[P.label == lab].set_index('seed')
        r = dict(package=lab, c=c, jitter_ms=j, below1=int(q.below1.sum()), rate_min_cell=q.rate_min.min())
        for f in FEATS:
            x = q[f] / H[f]
            r.update({f'{f}_healthy': H[f].mean(), f'{f}_pd': q[f].mean(), f'{f}_up': int((q[f] > H[f]).sum()),
                      f'{f}_ratio': q[f].mean() / H[f].mean(), f'{f}_ratio_min': x.min(), f'{f}_ratio_max': x.max()})
        # healthy PPC is a null (~0, either sign), so a ratio is meaningless
        r.update(ppc_ratio=np.nan, ppc_ratio_min=np.nan, ppc_ratio_max=np.nan)
        r['directions_ok'] = all(r[f'{f}_up'] == len(SEEDS) for f in D.PASS_FEATS) and r['below1'] == 0
        r['eligible'] = r['directions_ok'] and r['rate_ratio'] >= RATE_MIN
        rows.append(r)
    K = pd.DataFrame(rows)
    E = K[K.eligible].assign(bf=lambda x: x.burst_frac_ratio.round(2)).sort_values(['bf', 'c'])
    K['picked'] = K.package == (E.package.iloc[0] if len(E) else None)
    K.to_csv(os.path.join(HERE, 'sweep.csv'), index=False, float_format='%.5g')
    json.dump({'picked': E.package.iloc[0] if len(E) else None}, open(os.path.join(HERE, 'pick.json'), 'w'))
    pd.set_option('display.width', 250, 'display.max_columns', 50)
    print(P[P.label == 'healthy'][FEATS].mean().round(4).to_dict())
    print(K[['package', 'below1', 'directions_ok', 'eligible', 'picked'] + [f'{f}_pd' for f in FEATS]].round(3).to_string())
    print(K[['package'] + [f'{f}_{x}' for f in FEATS for x in ('ratio', 'up')]].round(2).to_string())
    figure(K)


def figure(K):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 9.5, 'text.color': '#191919', 'axes.labelcolor': '#666666', 'xtick.color': '#666666',
                         'ytick.color': '#666666', 'axes.edgecolor': '#c8c8c8', 'axes.spines.top': False, 'axes.spines.right': False})
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.9))
    for ax, f, t in ((axs[0], 'burst_frac', 'Burst fraction'), (axs[1], 'rate', 'Firing rate')):
        for c, col, mk in ((0.2, '#257de0', 'o'), (0.3, '#f47230', 's')):
            q = K[K.c == c]
            ax.errorbar(q.jitter_ms, q[f'{f}_ratio'], yerr=[q[f'{f}_ratio'] - q[f'{f}_ratio_min'], q[f'{f}_ratio_max'] - q[f'{f}_ratio']],
                        color=col, marker=mk, ms=7, lw=2, elinewidth=1, label=f'c = {c:g}')
            p = q[q.picked]
            ax.plot(p.jitter_ms, p[f'{f}_ratio'], 'o', ms=15, mfc='none', mec='#191919', mew=1.4, label='picked' if len(p) else None)
        ax.set_title(t, loc='left', fontsize=11, weight='bold')
        ax.set_xlabel('volley jitter σ$_j$ (ms)')
        ax.set_xticks(SIGMAS)
        ax.set_ylim(0, None)
        ax.axhline(1, color='#c8c8c8', lw=1, zorder=0)
        ax.grid(axis='y', color='#efefef', lw=.8)
        ax.set_axisbelow(True)
    axs[1].axhline(RATE_MIN, color='#666666', lw=1, ls='--', zorder=0)
    axs[1].text(20, RATE_MIN - .03, 'pick rule: at least 1.4', ha='right', va='top', color='#666666', fontsize=8.5)
    axs[0].set_ylabel('PD / healthy')
    axs[0].legend(frameon=False, loc='lower left', bbox_to_anchor=(.03, .16))
    fig.text(.01, .01, '58 cells, 5 seeds: ratio of seed means, bars = seed range. Grey line: healthy.', color='#666666', fontsize=8.5)
    fig.tight_layout(rect=(0, .04, 1, 1))
    fig.savefig(os.path.join(HERE, 'fig_jitter.png'), dpi=180)


if __name__ == '__main__':
    main()
