"""Locked fraction of GP-TI trains from the fraction of beta-coherent GP pairs (Mallet et al. 2008b).

Mallet 2008b (cortical activation, 100 s of data per neuron): 44.2 % of GP-GP pairs (897/2028) lesioned vs 0.6 % (3/491)
control were significantly coherent in 15-30 Hz; significance = coherence above the p = 0.05 confidence limit in at least
two consecutive frequency bins (Halliday et al. 1995).

Here: N trains from the gpe_openloop process (same rate, depth, phase spread, episodes as STATES['parkinsonian']), each
pair's coherence from 100 s with non-overlapping 1.024 s segments (1 ms bins; Mallet's segment length is not given in
the text read), 95 % limit 1 - 0.05^(1/(L-1)), the two-consecutive-bin rule in 15-30 Hz. A fraction f of trains is
locked; the fraction of significant pairs is scanned over f, for several depths (depth is not data-constrained).
Output: coherence_calib.json, coherence_calib.png.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import gpe_openloop  # noqa: E402

P = gpe_openloop.STATES['parkinsonian']
T_S, DT, NSEG = 100.0, 0.001, 1024
N = 60
FS = np.fft.rfftfreq(NSEG, DT)
BAND = (FS >= 15) & (FS <= 30)


def trains(rate, f, depth, rng, n=N):
    nt = int(T_S / DT)
    # episodes: as gpe_openloop (Poisson onsets outside episodes, min + exponential durations, new phase each)
    inb = np.zeros(nt, bool)
    phase = np.zeros(nt)
    hazard = 1 / (1 / P['episode_rate_hz'] - P['episode_mean_s'])
    i = 0
    while i < nt:
        i += int(rng.exponential(1 / hazard) / DT)
        L = int(round((P['episode_min_s'] + rng.exponential(P['episode_mean_s'] - P['episode_min_s'])) / DT))
        inb[i:i + L] = True
        phase[i:i + L] = rng.uniform(0, 2 * np.pi)
        i += L
    t = np.arange(nt) * DT
    locked = rng.random(n) < f
    psi = rng.normal(0, P['phase_sd_rad'], n)
    lam = np.full((n, nt), rate * DT)
    mod = 1 + depth * np.cos(2 * np.pi * P['beta_hz'] * t[None, :] + phase[None, :] + psi[:, None])
    lam = np.where(locked[:, None] & inb[None, :], lam * mod, lam)
    return rng.poisson(lam).astype(float), locked


def frac_coherent(x):
    n, nt = x.shape
    L = nt // NSEG
    seg = x[:, :L * NSEG].reshape(n, L, NSEG)
    seg = seg - seg.mean(2, keepdims=True)
    F = np.fft.rfft(seg, axis=2)[:, :, BAND]
    S = (np.abs(F) ** 2).mean(1)
    lim = 1 - 0.05 ** (1 / (L - 1))
    sig, tot = 0, 0
    for a in range(n):
        C = np.abs((F[a][None] * np.conj(F[a + 1:])).mean(1)) ** 2 / (S[a][None] * S[a + 1:])
        above = C > lim
        sig += int((above[:, 1:] & above[:, :-1]).any(1).sum())
        tot += n - a - 1
    return sig / tot


def main():
    rng = np.random.default_rng(2008)
    out = {'healthy_false_positive': frac_coherent(trains(gpe_openloop.STATES['healthy']['rate_hz'], 0, 0, rng)[0])}
    print('healthy (independent Poisson, 33.7 Hz): fraction of coherent pairs', round(out['healthy_false_positive'], 4), '(Mallet control 0.006)')
    fs = [0.3, 0.4, 0.5, 0.6, 0.65, 0.7, 0.8, 1.0]
    for depth in (1.0, 0.5, 0.3):
        res = []
        for f in fs:
            r = np.mean([frac_coherent(trains(P['rate_hz'], f, depth, rng)[0]) for _ in range(3)])
            res.append(r)
            print(f'depth {depth} f {f}: coherent pairs {r:.3f}')
        out[f'depth_{depth}'] = dict(f=fs, coherent=res)
        r = np.array(res)
        if r.min() <= 0.442 <= r.max():
            out[f'depth_{depth}']['f_at_0.442'] = float(np.interp(0.442, r, fs))
            print('  f giving 0.442:', round(out[f'depth_{depth}']['f_at_0.442'], 3))
    json.dump(out, open(os.path.join(HERE, 'coherence_calib.json'), 'w'), indent=1)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(4.5, 3.2))
    for depth in (1.0, 0.5, 0.3):
        ax.plot(fs, out[f'depth_{depth}']['coherent'], 'o-', label=f'depth {depth}')
    ax.axhline(0.442, color='k', ls='--', lw=0.8)
    ax.set_xlabel('locked fraction f')
    ax.set_ylabel('fraction of coherent pairs')
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'coherence_calib.png'), dpi=130)


if __name__ == '__main__':
    main()
