"""Composition in the full PD state: F-P / F-U with 6 seeds against a placement noise floor.

Runs: sweeps/sweetspot_fullPD_comp.py (LFP off throughout; full PD = G1+G2+G3+C2+C1, c = 0.2, T3b 180 deg, 603 cells).
  F-P   N600_pvalb_T3b_p180_full          (measured Pvalb, placement 1)
  F-U   N600_uniform_T3b_p180_full        (uniform PV+, placement 1)
  F-U2  N600_uniform_T3b_p180_full_loc2   (uniform PV+, placement 2: positions and STN-STN wiring re-drawn)
Healthy partner of each = the T1 healthy run of the same placement and input seed.

Ratio profile, seed matched, same definition as results/sweetspot/ratio_analysis.py:
  R_s(x) = Delta_num,s(x) / Delta_den,s(x),  Delta = PD - healthy raw beta cross-power profile (kernel sigma 0.12).
  composition C_s = F-P / F-U;  noise floor N_s = F-U2 / F-U.
Pvalb and uniform runs already differ in cell positions and wiring (PV+ placement draws the positions), so a
placement-seed change perturbs the same things minus the composition: a like-for-like floor.

Decision rule (fixed before the seed 4-6 runs were analysed); all on log R, at the 19 profile positions:
  1. Different from 1: pointwise 95% t-interval of the seed mean of log C_s; and one global test, the sign-flip
     permutation test (all 2^n sign patterns over seeds) of max_x |mean_s log C_s(x)| (controls for the 19 positions).
  2. Consistent shape across seeds: mean pairwise Pearson r of the seed profiles log C_s(x) (and leave-one-out r with
     the mean of the other seeds); the same for N_s as reference.
  3. Noise band: at each x, 0 +- 2 RMS_s log N_s(x) on log scale (the placement noise floor). Centred on 1 because
     the floor's sign is arbitrary (F-U/F-U2 is as valid as F-U2/F-U): the null log ratio between two equivalent
     networks is symmetric about 0, and its RMS holds both the fixed placement offset and the input-seed noise.
     Size per seed: RMS_x |log R_s(x)|; composition vs floor compared seed by seed (sign-flip test on the paired
     difference) and by the fraction of composition seed curves inside the band.
  Verdict:
     "no measurable composition effect"  : seed-mean C inside the band at every x AND global sign-flip p >= 0.05
                                           AND composition RMS not larger than floor RMS (paired p >= 0.05).
     "measurable composition effect"     : seed-mean C outside the band somewhere AND global p < 0.05.
     "inconclusive"                      : anything else (reported with the reason).
  4. Beta-rate correlation: corr_x(C_s(x), rate ratio_s(x)) per seed and for the seed mean - reported, not gated.
Cross-check: the same composition ratio from the LFP-recorded pairs (N600_*_T3b_p180_full_lfp, seeds 1-3) vs the
non-LFP pairs at the same seeds (recording the LFP perturbs the spike trains slightly; a numerical-noise floor).

Usage: python results/sweetspot_fullPD/composition/analyze_composition.py
Outputs (this folder): composition.md, profiles.csv, per_seed.csv, fig_composition.png
"""
import itertools
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import analyze_fullPD as F  # noqa: E402  (patches analyze_sweetspot.collect with the _full healthy aliasing)

RA, POS = F.RA, F.POS
P, U, U2 = 'N600_pvalb_T3b_p180_full', 'N600_uniform_T3b_p180_full', 'N600_uniform_T3b_p180_full_loc2'
P_L, U_L = 'N600_pvalb_T3b_p180_full_lfp', 'N600_uniform_T3b_p180_full_lfp'
OLD_P, OLD_U = 'N600_pvalb_T3b_p180_lfp', 'N600_uniform_T3b_p180_lfp'  # reduced state, faint reference


def ratio_set(profs, num, den):
    ss = sorted(set(F.seeds_of(profs, num)) & set(F.seeds_of(profs, den)))
    R = np.asarray([RA.delta(profs, num, s, 'raw_beta') / RA.delta(profs, den, s, 'raw_beta') for s in ss])
    Rr = np.asarray([RA.prof(profs, num, 'PD', s, 'rate') / RA.prof(profs, den, 'PD', s, 'rate') for s in ss])
    return ss, R, Rr


def signflip_max(L):
    """Sign-flip permutation p for max_x |mean_s L_s(x)| (L: seeds x positions, log ratios)."""
    n = len(L)
    obs = np.abs(L.mean(0)).max()
    null = [np.abs((np.asarray(sg)[:, None] * L).mean(0)).max() for sg in itertools.product((1, -1), repeat=n)]
    return float(obs), float(np.mean(np.asarray(null) >= obs - 1e-12))


def signflip_mean(d):
    """Two-sided sign-flip p for mean(d) != 0 (paired seed differences)."""
    d = np.asarray(d)
    obs = abs(d.mean())
    null = [abs((np.asarray(sg) * d).mean()) for sg in itertools.product((1, -1), repeat=len(d))]
    return float(np.mean(np.asarray(null) >= obs - 1e-12))


def shape(L):
    n = len(L)
    pair = [np.corrcoef(L[i], L[j])[0, 1] for i in range(n) for j in range(i + 1, n)]
    loo = [np.corrcoef(L[i], np.delete(L, i, 0).mean(0))[0, 1] for i in range(n)]
    return float(np.mean(pair)), float(np.min(pair)), float(np.max(pair)), [float(x) for x in loo]


def tint(L):
    from scipy import stats
    n = len(L)
    m, sd = L.mean(0), L.std(0, ddof=1)
    h = stats.t.ppf(0.975, n - 1) * sd / np.sqrt(n)
    return m, sd, m - h, m + h


def main():
    df, profs = F.collect()
    sc, C, Cr = ratio_set(profs, P, U)
    sn, N, Nr = ratio_set(profs, U2, U)
    ss = sorted(set(sc) & set(sn))
    if len(ss) < 2:
        print('not enough seeds yet:', sc, sn)
        return
    Ci, Ni = [sc.index(s) for s in ss], [sn.index(s) for s in ss]
    C, Cr, N, Nr = C[Ci], Cr[Ci], N[Ni], Nr[Ni]
    LC, LN = np.log(C), np.log(N)

    # 1. different from 1
    mC, sdC, loC, hiC = tint(LC)
    off = [float(x) for x, a, b in zip(POS, loC, hiC) if a > 0 or b < 0]
    gobs, gp = signflip_max(LC)
    gobsN, gpN = signflip_max(LN)
    # 2. shape
    shC, shN = shape(LC), shape(LN)
    # 3. noise band
    mN, sdN = LN.mean(0), LN.std(0, ddof=1)
    rN = np.sqrt((LN ** 2).mean(0))
    blo, bhi = -2 * rN, 2 * rN
    mean_in = (mC >= blo) & (mC <= bhi)
    out_x = [float(x) for x, ok in zip(POS, mean_in) if not ok]
    seed_in = [float(np.mean((l >= blo) & (l <= bhi))) for l in LC]
    rmsC = np.sqrt((LC ** 2).mean(1))
    rmsN = np.sqrt((LN ** 2).mean(1))
    p_rms = signflip_mean(rmsC - rmsN)
    # 4. beta-rate correlation (reported only)
    corr_seed = [float(np.corrcoef(c, r)[0, 1]) for c, r in zip(C, Cr)]
    corr_mean = float(np.corrcoef(np.exp(mC), Cr.mean(0))[0, 1])
    corrN_seed = [float(np.corrcoef(c, r)[0, 1]) for c, r in zip(N, Nr)]

    if mean_in.all() and gp >= 0.05 and not (rmsC.mean() > rmsN.mean() and p_rms < 0.05):
        verdict = 'no measurable composition effect'
        why = 'seed-mean F-P/F-U inside the placement noise band at every position, global test not significant'
    elif (~mean_in).any() and gp < 0.05:
        verdict = 'measurable composition effect'
        why = f'seed mean outside the noise band at x = {", ".join(f"{x:.2f}" for x in out_x)} and global p = {gp:.3f}'
    else:
        verdict = 'inconclusive'
        parts = []
        parts.append('seed mean inside band everywhere' if mean_in.all() else
                     f'seed mean outside band at x = {", ".join(f"{x:.2f}" for x in out_x)}')
        parts.append(f'global sign-flip p = {gp:.3f}')
        parts.append(f'RMS composition {rmsC.mean():.3f} vs floor {rmsN.mean():.3f} (paired p = {p_rms:.3f})')
        why = '; '.join(parts)

    # cross-check: LFP pairs vs non-LFP pairs, seeds 1-3
    xs = None
    sl, CL, _ = ratio_set(profs, P_L, U_L)
    common = [s for s in sl if s in ss]
    if common:
        a = np.log(CL[[sl.index(s) for s in common]])
        b = LC[[ss.index(s) for s in common]]
        xs = dict(seeds=common, rms_diff=float(np.sqrt(((a - b) ** 2).mean())),
                  rms_lfp=float(np.sqrt((a ** 2).mean())), rms_nolfp=float(np.sqrt((b ** 2).mean())),
                  r_by_seed=[float(np.corrcoef(p, q)[0, 1]) for p, q in zip(a, b)])
    old = None
    so, CO, _ = ratio_set(profs, OLD_P, OLD_U)
    if len(so):
        old = np.exp(np.log(CO).mean(0))

    # ---- outputs
    E = np.exp
    prof = pd.DataFrame({'x': POS, 'comp_mean': E(mC), 'comp_sd_log': sdC, 'comp_ci_lo': E(loC), 'comp_ci_hi': E(hiC),
                         'floor_mean': E(mN), 'floor_sd_log': sdN, 'band_lo': E(blo), 'band_hi': E(bhi),
                         'comp_rate_ratio': Cr.mean(0), 'floor_rate_ratio': Nr.mean(0),
                         'comp_inside_band': mean_in})
    prof.to_csv(os.path.join(HERE, 'profiles.csv'), index=False)
    per = pd.DataFrame({'seed': ss, 'comp_min': C.min(1), 'comp_max': C.max(1), 'comp_rms_log': rmsC,
                        'comp_frac_in_band': seed_in, 'comp_corr_beta_rate': corr_seed, 'comp_loo_r': shC[3],
                        'floor_min': N.min(1), 'floor_max': N.max(1), 'floor_rms_log': rmsN,
                        'floor_corr_beta_rate': corrN_seed, 'floor_loo_r': shN[3]})
    per.to_csv(os.path.join(HERE, 'per_seed.csv'), index=False)

    f = lambda v: ', '.join(f'{x:.2f}' for x in v)  # noqa: E731
    L = ['# Composition in the full PD state: F-P / F-U vs a placement noise floor', '',
         '(analyze_composition.py; runs sweeps/sweetspot_fullPD_comp.py, LFP off; decision rule in the script header, '
         'fixed before seeds 4-6 were analysed)', '',
         f'Seeds: {ss}. Ratio = seed-matched PD - healthy raw beta profile ratio. Composition C = F-P / F-U '
         '(placement 1); noise floor N = F-U2 / F-U (uniform PV+, placement 2 vs 1). x = 1 labelled dorsolateral.', '',
         f'## Verdict: **{verdict}**', '', why + '.', '',
         '## 1. Is F-P / F-U different from 1?', '',
         f'- Seed mean ranges {E(mC).min():.3f} - {E(mC).max():.3f}; per-position SD across seeds (log) '
         f'{sdC.min():.3f} - {sdC.max():.3f}.',
         f'- Pointwise 95% t-interval excludes 1 at: {", ".join(f"{x:.2f}" for x in off) if off else "no position"} '
         '(uncorrected, 19 correlated positions).',
         f'- Global sign-flip test, max_x |mean log C|: {E(gobs):.3f}x, p = {gp:.3f} '
         f'({2 ** len(ss)} sign patterns; smallest possible p {2 / 2 ** len(ss):.3f}). '
         f'Same test on the noise floor: {E(gobsN):.3f}x, p = {gpN:.3f}.', '',
         '## 2. Consistent shape across seeds?', '',
         f'- Composition: mean pairwise r of seed profiles {shC[0]:.2f} (range {shC[1]:.2f} to {shC[2]:.2f}); '
         f'leave-one-out r {f(shC[3])}.',
         f'- Noise floor: mean pairwise r {shN[0]:.2f} (range {shN[1]:.2f} to {shN[2]:.2f}); leave-one-out r {f(shN[3])}.',
         '- A fixed network difference (either the composition or the placement) is the same in every input seed, so '
         'either ratio can have a seed-consistent shape; what matters is whether the composition one exceeds the floor.', '',
         '## 3. Against the placement noise floor', '',
         f'- Seed-mean composition inside the floor band (1 x exp(+-2 RMS of log N over seeds)) at '
         f'{int(mean_in.sum())}/{len(POS)} positions' + (f'; outside at x = {", ".join(f"{x:.2f}" for x in out_x)}.'
                                                          if out_x else '.'),
         f'- Fraction of each composition seed curve inside the band: {f(seed_in)}.',
         f'- RMS_x |log R| per seed: composition {f(rmsC)} (mean {rmsC.mean():.3f}), floor {f(rmsN)} '
         f'(mean {rmsN.mean():.3f}); paired sign-flip p = {p_rms:.3f}.', '',
         '## 4. Beta-rate correlation (reported, not gated)', '',
         f'- Composition: r(C, rate ratio) seed mean profile {corr_mean:.2f}; by seed {f(corr_seed)}. '
         f'Rate ratio range {Cr.mean(0).min():.3f} - {Cr.mean(0).max():.3f}.',
         f'- Noise floor: by seed {f(corrN_seed)}; rate ratio range {Nr.mean(0).min():.3f} - {Nr.mean(0).max():.3f}.', '']
    if xs:
        L += ['## Cross-check: LFP-recorded pairs vs non-LFP pairs (same seeds)', '',
              f'- Seeds {xs["seeds"]}: RMS of the difference in log C {xs["rms_diff"]:.3f}; RMS |log C| with LFP '
              f'{xs["rms_lfp"]:.3f}, without {xs["rms_nolfp"]:.3f}; r by seed {f(xs["r_by_seed"])}.', '']
    L += ['## Profiles (seed mean)', '', '| x | ' + ' | '.join(f'{x:.2f}' for x in POS) + ' |',
          '|---|' + '---|' * len(POS)]
    for name, v in (('F-P/F-U mean', E(mC)), ('95% CI lo', E(loC)), ('95% CI hi', E(hiC)),
                    ('floor F-U2/F-U mean', E(mN)), ('band lo', E(blo)), ('band hi', E(bhi)),
                    ('rate ratio F-P/F-U', Cr.mean(0))) + ((('reduced state F-P/F-U', old),) if old is not None else ()):
        L.append(f'| {name} | ' + ' | '.join(f'{x:.3f}' for x in v) + ' |')
    open(os.path.join(HERE, 'composition.md'), 'w').write('\n'.join(L) + '\n')

    # ---- figure
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    a = ax[0]
    a.fill_between(POS, E(blo), E(bhi), color='0.85', label='noise band: 1 x exp(+-2 RMS log F-U2/F-U)')
    for c in C:
        a.plot(POS, c, color='#2a78d6', lw=0.8, alpha=0.45)
    a.plot(POS, E(mC), color='#2a78d6', lw=2.2, label=f'F-P/F-U, mean (n = {len(ss)})')
    a.fill_between(POS, E(loC), E(hiC), color='#2a78d6', alpha=0.18, label='95% CI of mean')
    if old is not None:
        a.plot(POS, old, color='#2a78d6', ls='--', lw=1, alpha=0.5, label='reduced state (3 seeds)')
    a.axhline(1, color='k', lw=0.6)
    a.set_title('composition F-P / F-U vs placement noise floor')
    a.legend(fontsize=7, frameon=False)
    a = ax[1]
    for nn in N:
        a.plot(POS, nn, color='0.45', lw=0.8, alpha=0.6)
    a.plot(POS, E(mN), color='0.2', lw=2, label='F-U2/F-U mean')
    a.axhline(1, color='k', lw=0.6)
    a.set_title('noise floor: uniform placement 2 / placement 1 (seeds)')
    a.legend(fontsize=7, frameon=False)
    a = ax[2]
    a.plot(POS, Cr.mean(0), color='#2a78d6', lw=2, label='rate ratio F-P/F-U')
    a.plot(POS, Nr.mean(0), color='0.3', lw=2, label='rate ratio F-U2/F-U')
    a.axhline(1, color='k', lw=0.6)
    a.set_title(f'rate ratios (beta-rate r = {corr_mean:.2f}, reported only)')
    a.legend(fontsize=7, frameon=False)
    for a in ax:
        a.set_xlabel('model axis (1 = dorsolateral, assumed)')
    ax[0].set_ylabel('ratio of PD - healthy raw beta')
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig_composition.png'), dpi=150)
    print('\n'.join(L[:40]))


if __name__ == '__main__':
    main()
