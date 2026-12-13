"""PD beta modulation depth at locked fraction f = 0.82 that reproduces Mallet et al. 2008b's 44.2 % beta-coherent GP
pairs (897/2028, lesioned, cortical activation), calibrated once under sustained beta (configuration F2 decision 2).

Mallet's method (J Neurosci 28:14245, Methods "Data analysis", read via PMC BioC full text): 100 s per state;
"Data were windowed with a Hanning filter"; 15-30 Hz; "The frequency resolutions for ... 15-30 Hz coherence spectra
were ... 1 Hz"; significant if "coherence in at least two consecutive frequency bins ... exceeded the significance level
of p = 0.05". The segment length is not stated: 1 Hz resolution implies 1 s segments (used here: 1000 x 1 ms bins,
disjoint, Hanning). Spike-train bin width not stated (1 ms used). 95 % limit for L disjoint segments: 1 - 0.05^(1/(L-1)).

Trains: gpe_openloop process, PD rate 14.1 Hz, phase SD 0.94 rad, f = 0.82, sustained beta = back-to-back phase segments
with the episode duration distribution (0.1 s + Exp, mean 0.406 s), a new common phase in each (src/gpe_openloop.py,
duty 'sustained'). 60 trains per sample (1770 pairs), N_REP samples per depth.
Also: healthy false-positive rate (independent Poisson at 33.7 Hz) and the patient-episode duty at the calibrated depth
(for information only; not recalibrated).
Output: depth_calib.json, depth_calib.png
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import gpe_openloop  # noqa: E402

P = gpe_openloop.STATES['parkinsonian']
H = gpe_openloop.STATES['healthy']
T_S, DT, NSEG, N, N_REP, F = 100.0, 0.001, 1000, 60, 4, 0.82
FS = np.fft.rfftfreq(NSEG, DT)
BAND = (FS >= 15) & (FS <= 30)
WIN = np.hanning(NSEG)
TARGET = 897 / 2028


def common_phase(nt, rng, duty):
    """Common phase and in-beta flag per 1 ms step."""
    ph, inb, i = np.zeros(nt), np.zeros(nt, bool), 0
    seg = lambda: int(round((P['episode_min_s'] + rng.exponential(P['episode_mean_s'] - P['episode_min_s'])) / DT))
    if duty == 'sustained':
        while i < nt:
            L = seg(); ph[i:i + L] = rng.uniform(0, 2 * np.pi); inb[i:i + L] = True; i += L
    else:
        hazard = 1 / (1 / P['episode_rate_hz'] - P['episode_mean_s'])
        while i < nt:
            i += int(rng.exponential(1 / hazard) / DT)
            L = seg(); ph[i:i + L] = rng.uniform(0, 2 * np.pi); inb[i:i + L] = True; i += L
    return ph, inb


def trains(rate, f, depth, rng, duty='sustained', n=N):
    nt = int(T_S / DT)
    t = np.arange(nt) * DT
    ph, inb = common_phase(nt, rng, duty)
    locked = rng.random(n) < f
    psi = rng.normal(0, P['phase_sd_rad'], n)
    lam = np.full((n, nt), rate * DT)
    mod = 1 + depth * np.cos(2 * np.pi * P['beta_hz'] * t[None, :] + ph[None, :] + psi[:, None])
    lam = np.where(locked[:, None] & inb[None, :], lam * mod, lam)
    return rng.poisson(lam).astype(float)


def frac_coherent(x):
    n, nt = x.shape
    L = nt // NSEG
    seg = x[:, :L * NSEG].reshape(n, L, NSEG)
    seg = (seg - seg.mean(2, keepdims=True)) * WIN
    Fx = np.fft.rfft(seg, axis=2)[:, :, BAND]
    S = (np.abs(Fx) ** 2).mean(1)
    lim = 1 - 0.05 ** (1 / (L - 1))
    sig = tot = 0
    for a in range(n - 1):
        C = np.abs((Fx[a][None] * np.conj(Fx[a + 1:])).mean(1)) ** 2 / (S[a][None] * S[a + 1:])
        above = C > lim
        sig += int((above[:, 1:] & above[:, :-1]).any(1).sum())
        tot += n - a - 1
    return sig / tot


def main():
    rng = np.random.default_rng(20081224)
    out = dict(method='1 s Hanning segments, 1 ms bins, 100 s, 15-30 Hz, >= 2 consecutive bins > 95 % limit', f=F, target=TARGET)
    out['healthy_false_positive'] = float(np.mean([frac_coherent(trains(H['rate_hz'], 0, 0, rng)) for _ in range(2)]))
    print('healthy false positives', round(out['healthy_false_positive'], 4), '(Mallet control 3/491 = 0.006)', flush=True)
    depths = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0]
    res = []
    for d in depths:
        v = [frac_coherent(trains(P['rate_hz'], F, d, rng)) for _ in range(N_REP)]
        res.append((float(np.mean(v)), float(np.std(v, ddof=1) / np.sqrt(N_REP))))
        print(f'sustained depth {d}: {res[-1][0]:.3f} +- {res[-1][1]:.3f}', flush=True)
    out['sustained'] = dict(depth=depths, coherent=[r[0] for r in res], se=[r[1] for r in res])
    m = np.array([r[0] for r in res])
    if not (m.min() <= TARGET <= m.max()):
        raise SystemExit('target outside the scanned range')
    # first crossing, linear interpolation
    k = int(np.flatnonzero((m[:-1] <= TARGET) & (m[1:] >= TARGET))[0])
    d_cal = depths[k] + (TARGET - m[k]) * (depths[k + 1] - depths[k]) / (m[k + 1] - m[k])
    out['depth_calibrated'] = round(float(d_cal), 3)
    print('calibrated depth', out['depth_calibrated'], flush=True)
    v = [frac_coherent(trains(P['rate_hz'], F, d_cal, rng)) for _ in range(N_REP)]
    out['check_at_calibrated'] = dict(mean=float(np.mean(v)), se=float(np.std(v, ddof=1) / np.sqrt(N_REP)))
    v = [frac_coherent(trains(P['rate_hz'], F, d_cal, rng, duty='episodes')) for _ in range(N_REP)]
    out['episodes_at_calibrated'] = dict(mean=float(np.mean(v)), se=float(np.std(v, ddof=1) / np.sqrt(N_REP)))
    v = [frac_coherent(trains(P['rate_hz'], F, 1.0, rng)) for _ in range(N_REP)]
    out['sustained_full_depth'] = dict(mean=float(np.mean(v)), se=float(np.std(v, ddof=1) / np.sqrt(N_REP)))
    print('check', out['check_at_calibrated'], 'episodes (info)', out['episodes_at_calibrated'], 'full depth', out['sustained_full_depth'])
    json.dump(out, open(os.path.join(HERE, 'depth_calib.json'), 'w'), indent=1)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(4.5, 3.2))
    ax.errorbar(depths, m, yerr=[r[1] for r in res], fmt='o-', label='sustained, f = 0.82')
    ax.axhline(TARGET, color='k', ls='--', lw=0.8, label='Mallet 44.2 %')
    ax.axvline(d_cal, color='gray', ls=':', lw=0.8)
    ax.set_xlabel('beta modulation depth')
    ax.set_ylabel('fraction of coherent GP pairs')
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'depth_calib.png'), dpi=130)


if __name__ == '__main__':
    main()
