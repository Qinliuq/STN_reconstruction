"""Corrected coherence criterion (configuration F2c, decision 3) and the refitted PD depth.

Problem: with Mallet et al. 2008b's method as implemented in depth_calib.py (1 s Hanning segments, 100 s, 15-30 Hz,
>= 2 consecutive bins above the p = 0.05 limit), independent Poisson trains give 9.4 % "coherent" pairs, vs Mallet's
control 0.6 % (3/491). Hanning-windowed DFT bins one apart are strongly correlated, so two consecutive exceedances are
far more likely than 0.05^2 per bin pair.

Correction: keep Mallet's two-consecutive-bin rule and band and raise the per-bin threshold, i.e. lower the per-bin alpha
(limit 1 - alpha^(1/(L-1))) until the healthy false-positive rate is 0.6 %. alpha is fitted on independent Poisson trains
at the healthy rate (33.7 Hz). For reference, the false-positive rate at a Bonferroni alpha 0.05 / 16 (16 bins in
15-30 Hz) and with the rule "two significant bins at least 3 bins apart" (beyond the Hann window's correlation length)
at alpha 0.05 are also reported.
Then the PD depth is refitted at f = 0.82 under sustained beta to 44.2 % coherent pairs with the corrected criterion.
Output: coherence_criterion.json, coherence_criterion.png
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import depth_calib as D  # noqa: E402

TARGET_FP = 3 / 491
ALPHAS = np.geomspace(0.05, 1e-4, 60)


def coh(x):
    """Per-pair coherence in the 15-30 Hz bins (pairs x bins) and the number of segments."""
    n, nt = x.shape
    L = nt // D.NSEG
    seg = x[:, :L * D.NSEG].reshape(n, L, D.NSEG)
    seg = (seg - seg.mean(2, keepdims=True)) * D.WIN
    Fx = np.fft.rfft(seg, axis=2)[:, :, D.BAND]
    S = (np.abs(Fx) ** 2).mean(1)
    out = [np.abs((Fx[a][None] * np.conj(Fx[a + 1:])).mean(1)) ** 2 / (S[a][None] * S[a + 1:]) for a in range(n - 1)]
    return np.concatenate(out), L


def frac_consecutive(C, L, alpha):
    above = C > 1 - alpha ** (1 / (L - 1))
    return float((above[:, 1:] & above[:, :-1]).any(1).mean())


def frac_apart(C, L, alpha, gap=3):
    above = C > 1 - alpha ** (1 / (L - 1))
    ok = np.zeros(len(C), bool)
    nb = C.shape[1]
    for i in range(nb):
        for j in range(i + gap, nb):
            ok |= above[:, i] & above[:, j]
    return float(ok.mean())


def main():
    rng = np.random.default_rng(491)
    out = {}
    Cs = [coh(D.trains(D.H['rate_hz'], 0, 0, rng)) for _ in range(8)]  # 8 x 1770 independent pairs
    C = np.concatenate([c[0] for c in Cs]); L = Cs[0][1]
    fp = np.array([frac_consecutive(C, L, a) for a in ALPHAS])
    out['healthy_pairs'] = int(len(C))
    out['fp_mallet_alpha_0.05'] = frac_consecutive(C, L, 0.05)
    out['fp_bonferroni_0.05_over_16'] = frac_consecutive(C, L, 0.05 / 16)
    out['fp_two_bins_3_apart_alpha_0.05'] = frac_apart(C, L, 0.05)
    # fitted alpha: log-linear interpolation of fp(alpha) at 0.6 %
    k = int(np.flatnonzero((fp[:-1] >= TARGET_FP) & (fp[1:] <= TARGET_FP))[0])
    la = np.interp(TARGET_FP, [fp[k + 1], fp[k]], [np.log(ALPHAS[k + 1]), np.log(ALPHAS[k])])
    alpha = float(np.exp(la))
    out['alpha_fitted'] = alpha
    out['limit_fitted'] = 1 - alpha ** (1 / (L - 1))
    out['fp_at_fitted'] = frac_consecutive(C, L, alpha)
    print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in out.items()}, flush=True)
    # held-out check of the false-positive rate on fresh healthy trains
    C2 = np.concatenate([coh(D.trains(D.H['rate_hz'], 0, 0, rng))[0] for _ in range(4)])
    out['fp_heldout_at_fitted'] = frac_consecutive(C2, L, alpha)
    print('held-out healthy false positives', round(out['fp_heldout_at_fitted'], 4), flush=True)
    # refit depth (sustained, f = 0.82)
    depths = [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    res = []
    for d in depths:
        v = [frac_consecutive(*coh(D.trains(D.P['rate_hz'], D.F, d, rng)), alpha) for _ in range(D.N_REP)]
        res.append((float(np.mean(v)), float(np.std(v, ddof=1) / np.sqrt(D.N_REP))))
        print(f'depth {d}: {res[-1][0]:.3f} +- {res[-1][1]:.3f}', flush=True)
    out['sustained'] = dict(depth=depths, coherent=[r[0] for r in res], se=[r[1] for r in res])
    m = np.array([r[0] for r in res])
    T = D.TARGET
    if not (m.min() <= T <= m.max()):
        out['depth_refit'] = None
        print('TARGET NOT REACHED: max', m.max())
    else:
        k = int(np.flatnonzero((m[:-1] <= T) & (m[1:] >= T))[0])
        d_cal = depths[k] + (T - m[k]) * (depths[k + 1] - depths[k]) / (m[k + 1] - m[k])
        out['depth_refit'] = round(float(d_cal), 3)
        v = [frac_consecutive(*coh(D.trains(D.P['rate_hz'], D.F, d_cal, rng)), alpha) for _ in range(D.N_REP)]
        out['check_at_refit'] = dict(mean=float(np.mean(v)), se=float(np.std(v, ddof=1) / np.sqrt(D.N_REP)))
        v = [frac_consecutive(*coh(D.trains(D.P['rate_hz'], D.F, d_cal, rng, duty='episodes')), alpha) for _ in range(D.N_REP)]
        out['episodes_at_refit'] = dict(mean=float(np.mean(v)), se=float(np.std(v, ddof=1) / np.sqrt(D.N_REP)))
        print('refit depth', out['depth_refit'], 'check', out['check_at_refit'], 'episodes (info)', out['episodes_at_refit'])
    json.dump(out, open(os.path.join(HERE, 'coherence_criterion.json'), 'w'), indent=1)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(8, 3.2))
    ax[0].loglog(ALPHAS, fp, '.-'); ax[0].axhline(TARGET_FP, color='k', ls='--', lw=0.8); ax[0].axvline(alpha, color='gray', ls=':')
    ax[0].set_xlabel('per-bin alpha'); ax[0].set_ylabel('healthy false-positive pairs')
    ax[1].errorbar(depths, m, yerr=[r[1] for r in res], fmt='o-'); ax[1].axhline(T, color='k', ls='--', lw=0.8)
    ax[1].set_xlabel('depth (f = 0.82, sustained)'); ax[1].set_ylabel('coherent pairs')
    fig.tight_layout(); fig.savefig(os.path.join(HERE, 'coherence_criterion.png'), dpi=130)


if __name__ == '__main__':
    main()
