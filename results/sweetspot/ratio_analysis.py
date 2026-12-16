"""Sweet-spot reanalysis (no new runs): seed-matched ratio of PD - healthy absolute-beta profiles to the uniform-PV+
control (S3), which divides out the geometric hump and isolates the PV+ composition effect.

  R_s(x) = Delta_A,s(x) / Delta_S3,s(x),   Delta = PD - healthy raw beta cross-power profile (Hz^2, kernel sigma 0.12)
  A = S2 (measured Pvalb) or S1 (skew-normal, 603 cells); seed s matched (same ctx_seed / gpe_seed; the networks
  differ only in which cells are PV+). Also the T3b / S2 ratio once T3b exists (cortical beta topography effect).
Reported: maximum of the seed-mean ratio (model axis and relative to A's PV+ density peak), per-seed maxima, ratio
range, and the same ratio for the PD firing rate (does the composition effect follow the rate gradient?).
Outputs: ratios.json, ratios.md, fig_ratio.png. Run after analyze_sweetspot.py (uses its per-run cache).
"""
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze_sweetspot as A  # noqa: E402

POS = np.asarray(A.POS)
PAIRS = [('N600_pvalb_T1', 'N600_uniform_T1', 'S2 / S3'), ('N600_skew_T1', 'N600_uniform_T1', 'S1 / S3'),
         ('N600_pvalb_T1_lfp', 'N600_uniform_T1', 'S2-LFP / S3'),
         # input topography at the physiological phase (main) and the 0 deg control
         ('N600_pvalb_T3b_p180_lfp', 'N600_pvalb_T1_lfp', 'T3b 180 / S2-LFP (Pvalb)'),
         ('N600_uniform_T3b_p180_lfp', 'N600_uniform_T1_lfp', 'T3b 180 / S3-LFP (uniform)'),
         ('N600_pvalb_T3b_lfp', 'N600_pvalb_T1_lfp', 'T3b 0 control / S2-LFP (Pvalb)'),
         # composition under T3b 180, and under T1 with the LFP reruns: the 2 x 2
         ('N600_pvalb_T3b_p180_lfp', 'N600_uniform_T3b_p180_lfp', 'Pvalb / uniform at T3b 180'),
         ('N600_pvalb_T1_lfp', 'N600_uniform_T1_lfp', 'Pvalb / uniform at T1 (LFP reruns)'),
         # composition at 1206 cells: the measured-Pvalb 0.5-0.6 hump with the 1206 geometry divided out
         ('N1200_pvalb_T1', 'N1200_uniform_T1', 'Pvalb / uniform at 1206 (S2 / S3)')]


def prof(profs, cond, state, seed, key):
    p = profs.get((cond, state, seed))
    return None if p is None else np.asarray(p[key], float)


def delta(profs, cond, seed, key):
    a, b = prof(profs, cond, 'PD', seed, key), prof(profs, cond, 'healthy', seed, key)
    if a is None:
        return None
    if b is None and 'T3b' in cond:  # healthy T3b == healthy T1 (same configuration by construction)
        b = prof(profs, re.sub(r'_T3b(_p\d+)?', '_T1', cond), 'healthy', seed, key)
    return None if b is None else a - b


def peak(R):
    m = np.nanmean(R, 0)
    i = int(np.nanargmax(m))
    return m, float(POS[i]), [float(POS[int(np.nanargmax(r))]) for r in R]


def main():
    _, profs = A.collect()
    out, curves = {}, {}
    for num, den, name in PAIRS:
        seeds = sorted({s for (c, st, s) in profs if c == num} & {s for (c, st, s) in profs if c == den})
        R, Rr, Rpd = [], [], []
        for s in seeds:
            dn, dd = delta(profs, num, s, 'raw_beta'), delta(profs, den, s, 'raw_beta')
            if dn is None or dd is None:
                continue
            R.append(dn / dd)
            Rr.append(prof(profs, num, 'PD', s, 'rate') / prof(profs, den, 'PD', s, 'rate'))
            Rpd.append(prof(profs, num, 'PD', s, 'raw_beta') / prof(profs, den, 'PD', s, 'raw_beta'))
        if not R:
            continue
        R, Rr, Rpd = map(np.asarray, (R, Rr, Rpd))
        pv = prof(profs, num, 'PD', seeds[0], 'pvp_density')
        x_pv = float(POS[int(np.argmax(pv))])
        x_pvf = float(POS[int(np.argmax(prof(profs, num, 'PD', seeds[0], 'pvp_frac')))])
        m, xm, per = peak(R)
        mr, xr, perr = peak(Rr)
        mp, xp, perp = peak(Rpd)
        edge = lambda x: x <= POS[0] + 1e-9 or x >= POS[-1] - 1e-9
        out[name] = dict(numerator=num, denominator=den, seeds=seeds, x_pv_density_peak=x_pv, x_pv_fraction_peak=x_pvf,
                         raw_beta_ratio=dict(x_max=xm, x_rel_pv=round(xm - x_pv, 3), seed_argmax=per,
                                             where='edge' if edge(xm) else 'interior',
                                             seeds_consistent=all(abs(x - xm) <= 0.10 + 1e-9 for x in per),
                                             ratio_at_ends=[float(m[0]), float(m[-1])], ratio_min=float(m.min()),
                                             ratio_max=float(m.max()), dorsal_over_ventral=float(m[-1] / m[0]),
                                             seed_sd_at_max=float(np.std(R[:, int(np.argmax(m))]))),
                         raw_beta_PD_ratio=dict(x_max=xp, seed_argmax=perp, dorsal_over_ventral=float(mp[-1] / mp[0])),
                         rate_PD_ratio=dict(x_max=xr, x_rel_pv=round(xr - x_pv, 3), seed_argmax=perr,
                                            dorsal_over_ventral=float(mr[-1] / mr[0]),
                                            corr_with_beta_ratio=float(np.corrcoef(m, mr)[0, 1])),
                         profile=dict(pos=POS.tolist(), raw_beta_ratio=m.tolist(), raw_beta_ratio_sd=R.std(0).tolist(),
                                      rate_ratio=mr.tolist(), pvp_density=pv.tolist()))
        curves[name] = (m, R.std(0), mr, pv, x_pv)
    json.dump(out, open(os.path.join(HERE, 'ratios.json'), 'w'), indent=1)
    lines = ['# Seed-matched ratios of PD - healthy raw beta profiles (results/sweetspot/ratio_analysis.py)', '',
             'Ratio > 1 where the numerator condition emits more beta-modulated output than the denominator. '
             'S3 = uniform PV+ (geometric control). Model axis x = 1 labelled dorsolateral (an assumption).', '',
             '| ratio | seeds | max (model x) | rel. PV+ density peak | seed maxima | ratio min-max | dorsal/ventral '
             '| rate ratio max position (PD) | rate ratio dorsal/ventral | corr(beta ratio, rate ratio) |',
             '|---|---|---|---|---|---|---|---|---|---|']
    for name, o in out.items():
        r, rr = o['raw_beta_ratio'], o['rate_PD_ratio']
        lines.append(f"| {name} | {len(o['seeds'])} | {r['x_max']:.2f} ({r['where']}) | {r['x_rel_pv']:+.2f} "
                     f"(PV+ density peak {o['x_pv_density_peak']:.2f}; PV+ fraction peak {o['x_pv_fraction_peak']:.2f}) | {', '.join(f'{x:.2f}' for x in r['seed_argmax'])} | "
                     f"{r['ratio_min']:.2f}-{r['ratio_max']:.2f} | {r['dorsal_over_ventral']:.2f} | {rr['x_max']:.2f} | "
                     f"{rr['dorsal_over_ventral']:.2f} | {rr['corr_with_beta_ratio']:.2f} |")
    open(os.path.join(HERE, 'ratios.md'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    make_fig(curves)


def make_fig(curves):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    pal = ['#257de0', '#f47230', '#00b894', '#8e44ad', '#c0392b', '#f2a600', '#6a4ce2', '#ee7fac', '#2c3e50', '#7f8c8d']
    fig, ax = plt.subplots(figsize=(7, 4.2))
    top = 0
    for k, (name, (m, sd, mr, pv, x_pv)) in enumerate(curves.items()):
        c = pal[k]
        ax.fill_between(POS, m - sd, m + sd, color=c, alpha=0.15, lw=0)
        ax.plot(POS, m, color=c, lw=2)
        ax.plot(POS, mr, color=c, lw=1, ls=':')
        ax.axvline(x_pv, color=c, lw=0.8, ls='--', alpha=0.6)
        ax.text(POS[-1] + 0.01, m[-1], f'{name} raw beta', color=c, fontsize=8, va='center')
        ax.text(POS[-1] + 0.01, mr[-1], f'{name} rate', color=c, fontsize=7, va='center', alpha=0.8)
        top = max(top, (m + sd).max())
    ax.axhline(1, color='#888', lw=0.8)
    ax.axvspan(*A.MATCH, color='#eee', zorder=0)
    ax.set_xlim(0, 1.18)
    ax.set_xlabel('model axis (x = 1 labelled dorsolateral: assumption)', fontsize=9)
    ax.set_ylabel('seed-matched ratio', fontsize=9)
    ax.set_title('PD - healthy raw beta, ratio to control (solid, +-1 sd over seeds); PD rate ratio (dotted);\n'
                 'dashed = PV+ density peak of the numerator; grey band = 0.55-0.85', fontsize=8.5, loc='left')
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig_ratio.png'), dpi=150)


if __name__ == '__main__':
    main()
