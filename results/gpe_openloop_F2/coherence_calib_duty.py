"""Locked fraction f reproducing 44.2 % beta-coherent GP pairs (Mallet 2008b) when beta is sustained (duty ~100 %).

Same test as results/gpe_openloop/coherence_calib.py (100 s per pair, 1.024 s segments, 95 % limit, >= 2 consecutive
significant bins in 15-30 Hz), but the trains are modulated throughout.
Two phase models: 'fixed' = one common phase per 100 s trace (a pure sinusoid: its power falls in one 0.98 Hz bin, so the
two-consecutive-bin rule almost never fires; kept to show this), and 'segments' = back-to-back phase segments with F's
episode durations (0.1 s + Exp, mean 0.406 s) and a new common phase in each, i.e. F's phase dynamics at 100 % duty.
Scanned over f at depth 1.0 and 0.5, and over depth at f = 0.82 (configuration F's value).
Output: coherence_calib_duty.json
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'gpe_openloop'))
import coherence_calib as C  # noqa: E402

P = C.P


def common_phase(nt, rng, model):
    if model == 'fixed':
        return np.full(nt, rng.uniform(0, 2 * np.pi))
    ph, i = np.zeros(nt), 0
    while i < nt:
        L = int(round((P['episode_min_s'] + rng.exponential(P['episode_mean_s'] - P['episode_min_s'])) / C.DT))
        ph[i:i + L] = rng.uniform(0, 2 * np.pi)
        i += L
    return ph


def trains(rate, f, depth, rng, n=C.N, model='segments'):
    nt = int(C.T_S / C.DT)
    t = np.arange(nt) * C.DT
    locked = rng.random(n) < f
    psi = rng.normal(0, P['phase_sd_rad'], n)
    phi = common_phase(nt, rng, model)[None, :]
    lam = np.full((n, nt), rate * C.DT)
    mod = 1 + depth * np.cos(2 * np.pi * P['beta_hz'] * t[None, :] + phi + psi[:, None])
    lam = np.where(locked[:, None], lam * mod, lam)
    return rng.poisson(lam).astype(float)


def main():
    rng = np.random.default_rng(2012)
    out = {}
    out['fixed_depth_1.0_f_0.82'] = float(np.mean([C.frac_coherent(trains(P['rate_hz'], 0.82, 1.0, rng, model='fixed')) for _ in range(2)]))
    print('fixed phase, depth 1, f 0.82:', round(out['fixed_depth_1.0_f_0.82'], 3), flush=True)
    for depth, fs in ((1.0, [0.2, 0.3, 0.4, 0.5, 0.6, 0.82]), (0.5, [0.4, 0.5, 0.6, 0.7, 0.82, 1.0]), (0.3, [0.6, 0.82, 1.0])):
        r = [float(np.mean([C.frac_coherent(trains(P['rate_hz'], f, depth, rng)) for _ in range(2)])) for f in fs]
        k = f'segments_depth_{depth}'
        out[k] = dict(f=fs, coherent=r)
        print(k, list(zip(fs, np.round(r, 3))), flush=True)
        a = np.array(r)
        if a.min() <= 0.442 <= a.max():
            out[k]['f_at_0.442'] = float(np.interp(0.442, a, fs))
            print('  f at 0.442:', round(out[k]['f_at_0.442'], 3))
    json.dump(out, open(os.path.join(HERE, 'coherence_calib_duty.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
