"""Sweet spot and LFP in the FULL PD state, side by side with the reduced-state results (results/sweetspot).

Full PD = G1+G2+G3+C2+C1 at c = 0.2 (results/pd_direction), 603 cells, 3 s, seeds 1-3 (sweeps/sweetspot_fullPD.py).
Every number is computed with the existing analysis code (analyze_sweetspot, ratio_analysis, lfp_analysis,
lfp_placement) on the new runs AND on their reduced-state counterparts, so old and new line up row for row.
Healthy runs are the existing sweet-spot healthy runs (reused after the exact-reproduction check below).

  F-P    N600_pvalb_T3b_p180_full_lfp     <->  N600_pvalb_T3b_p180_lfp     (reduced)
  F-U    N600_uniform_T3b_p180_full_lfp   <->  N600_uniform_T3b_p180_lfp
  F-P0   N600_pvalb_T3b_full_lfp          <->  N600_pvalb_T3b_lfp
  F-PT1  N600_pvalb_T1_full_lfp           <->  N600_pvalb_T1_lfp
  placements 2 / 3 and the placement-2 shell: ..._full_loc{2,3}_lfpx(_shell) <-> ..._loc{2,3}_lfpx(_shell)

Status of each claim (old -> new):
  holds   = same direction in every new seed and maximum (or minimum, for the phase control) within 0.10 of the old
            position (same edge / interior class)
  weakens = same direction in the seed mean, but some seeds out, or the effect less than half the old size
            (on log scale for ratios)
  fails   = direction flips in the seed mean, or the position moves by more than 0.10

Usage: python results/sweetspot_fullPD/analyze_fullPD.py
Outputs (results/sweetspot_fullPD/): summary_tables.md (pasted into summary.md), peaks.csv, ratios.md, lfp.md,
directions.csv, fig_sweetspot.png, fig_ratio.png, fig_lfp.png; detail/ holds the unmodified lfp_analysis and
lfp_placement outputs for old + new conditions.
"""
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
SS = os.path.join(ROOT, 'results', 'sweetspot')
sys.path.insert(0, SS)
sys.path.insert(0, os.path.join(ROOT, 'results', 'pd_direction'))
import analyze_sweetspot as A  # noqa: E402
import lfp_analysis as LA  # noqa: E402
import lfp_placement as LP  # noqa: E402
import ratio_analysis as RA  # noqa: E402
import analyze_direction as D  # noqa: E402

POS = np.asarray(A.POS)
RUNS = A.RUNS
DETAIL = os.path.join(HERE, 'detail')
CACHE = os.path.join(HERE, 'per_run')
SEEDS = [1, 2, 3]

# name -> (new full-PD condition, old reduced-state condition)
MAIN = {'F-P (Pvalb, T3b 180)': ('N600_pvalb_T3b_p180_full_lfp', 'N600_pvalb_T3b_p180_lfp'),
        'F-U (uniform, T3b 180)': ('N600_uniform_T3b_p180_full_lfp', 'N600_uniform_T3b_p180_lfp'),
        'F-P0 (Pvalb, T3b 0)': ('N600_pvalb_T3b_full_lfp', 'N600_pvalb_T3b_lfp'),
        'F-PT1 (Pvalb, no ctx beta)': ('N600_pvalb_T1_full_lfp', 'N600_pvalb_T1_lfp')}
PLACE = {'F-P placement 2': ('N600_pvalb_T3b_p180_full_loc2_lfpx', 'N600_pvalb_T3b_p180_loc2_lfpx'),
         'F-P placement 3': ('N600_pvalb_T3b_p180_full_loc3_lfpx', 'N600_pvalb_T3b_p180_loc3_lfpx'),
         'F-P placement 2 + shell': ('N600_pvalb_T3b_p180_full_loc2_lfpx_shell', 'N600_pvalb_T3b_p180_loc2_lfpx_shell')}
ALL = {**MAIN, **PLACE}
SPIKE_MEAS = [('raw_beta', 'PD-healthy', 'raw beta, PD - healthy (Hz^2)'), ('raw_beta', 'PD', 'raw beta, PD (Hz^2)'),
              ('nu_m', 'PD', 'nu*m, PD (Hz)'), ('norm_beta', 'PD', 'normalised beta, PD'), ('ppc', 'PD', 'PPC, PD'),
              ('rate', 'PD', 'rate, PD (Hz)')]
DIR_FEATS = ['rate', 'burst_rate', 'burst_frac', 'norm_beta', 'sync', 'cv']


def healthy_of(c):
    """Healthy condition of a PD condition: the cortex change (T3b / full PD) is PD-only, so the healthy run is the
    T1 run of the same placement, contacts and seed."""
    return re.sub(r'_T3b(_p\d+)?', '_T1', c).replace('_full', '')


def run_dir(cond, state, s):
    n, rest = cond.split('_', 1)
    return f'{n}_{state}_{rest}_s{s}'


_COLLECT = A.collect


def collect():
    df, profs = _COLLECT()
    for (c, st, sd) in list(profs):
        h = healthy_of(c)
        if st == 'PD' and (c, 'healthy', sd) not in profs and (h, 'healthy', sd) in profs:
            profs[(c, 'healthy', sd)] = profs[(h, 'healthy', sd)]
    return df, profs


A.collect = collect  # lfp_analysis / lfp_placement / ratio_analysis call A.collect


def seeds_of(profs, cond):
    return sorted(s for (c, st, s) in profs if c == cond and st == 'PD' and (c, 'healthy', s) in profs)


def curve(profs, cond, meas, state):
    P = []
    for s in seeds_of(profs, cond):
        a = np.asarray(profs[(cond, 'PD', s)][meas], float)
        P.append(a - np.asarray(profs[(cond, 'healthy', s)][meas], float) if state == 'PD-healthy' else a)
    return np.asarray(P)


def status(dir_old, dirs_new, pos_old=None, pos_new=None, mag_old=None, mag_new=None, edge_old=None, edge_new=None):
    """dir_old: bool, old direction (mean). dirs_new: per-seed bools of the same test on the new runs, plus the mean
    as the last element. Positions in model x; magnitudes > 0 (compared as given)."""
    mean_new, per = dirs_new[-1], dirs_new[:-1]
    if mean_new != dir_old:
        return 'fails'
    if pos_old is not None and pos_new is not None and (abs(pos_new - pos_old) > 0.10 + 1e-9 or edge_old != edge_new):
        return 'fails'
    if any(p != dir_old for p in per):
        return 'weakens'
    if mag_old is not None and mag_new is not None and abs(mag_new) < 0.5 * abs(mag_old):
        return 'weakens'
    return 'holds'


def edge(x):
    return x <= POS[0] + 1e-9 or x >= POS[-1] - 1e-9


def dv(P):
    """dorsal/ventral (last/first position) of the seed mean and per seed."""
    m = np.nanmean(P, 0)
    return float(m[-1] / m[0]), [float(p[-1] / p[0]) for p in P]


# ---------------------------------------------------------------------------------------------------- healthy check
def healthy_check():
    a = os.path.join(RUNS, 'hcheck_N600_healthy_pvalb_T1_lfp_s1', 'model_output_spikes.npz')
    b = os.path.join(RUNS, 'N600_healthy_pvalb_T1_lfp_s1', 'model_output_spikes.npz')
    if not os.path.exists(a):
        return dict(status='not run yet')
    x, y = np.load(a), np.load(b)
    same = len(x['spkt']) == len(y['spkt']) and np.array_equal(x['spkid'], y['spkid']) and \
        np.allclose(x['spkt'], y['spkt'], atol=1e-9, rtol=0)
    out = dict(status='identical' if same else 'DIFFERENT', n_spikes=[int(len(x['spkt'])), int(len(y['spkt']))])
    if not same and len(x['spkt']) == len(y['spkt']):
        out['max_abs_dt_ms'] = float(np.abs(x['spkt'] - y['spkt']).max())
    la, lb = [os.path.join(os.path.dirname(p), 'model_output_lfp.npz') for p in (a, b)]
    if os.path.exists(la) and os.path.exists(lb):
        out['lfp_identical'] = bool(np.array_equal(np.load(la, allow_pickle=True)['lfp'], np.load(lb, allow_pickle=True)['lfp']))
    return out


# ----------------------------------------------------------------------------------------------------- directions
def directions():
    os.makedirs(CACHE, exist_ok=True)
    rows, out = [], []

    def get(cond, state, s, refrun=None):
        d = run_dir(cond, state, s)
        # healthy PPC is scored against the GPe phase of the matched PD run, so the cache key names that run
        f = os.path.join(CACHE, d + (f'__ref_{refrun}' if refrun else '') + '.json')
        m = os.path.join(RUNS, d, 'model_output_metrics.json')
        if not os.path.exists(m):
            return None
        if os.path.exists(f) and os.path.getmtime(f) > os.path.getmtime(m):
            return json.load(open(f))
        print('readouts', d, flush=True)
        x = D.load('sweetspot', d.rsplit('_s', 1)[0], s)
        ref = D.load('sweetspot', refrun.rsplit('_s', 1)[0], s)[0] if refrun else None
        r = D.readouts(*x, ref=ref)
        r = {k: (float(v) if isinstance(v, (np.floating, np.integer)) else v) for k, v in r.items()}
        json.dump(r, open(f, 'w'))
        return r

    for name, (new, old) in ALL.items():
        for era, c in (('full PD', new), ('reduced', old)):
            h = healthy_of(c)
            for s in SEEDS:
                p = get(c, 'PD', s)
                if p is None:
                    continue
                hh = get(h, 'healthy', s, refrun=run_dir(c, 'PD', s))
                if hh is None:
                    continue
                for role, r, lab in (('PD', p, c), ('healthy', hh, h)):
                    rows.append(dict(condition=name, era=era, role=role, run=lab, seed=s,
                                     **{k: v for k, v in r.items() if not k.startswith('_')}))
    P = pd.DataFrame(rows)
    for (name, era), g in P.groupby(['condition', 'era'], sort=False):
        pdr, hr = g[g.role == 'PD'].set_index('seed'), g[g.role == 'healthy'].set_index('seed')
        ss = sorted(set(pdr.index) & set(hr.index))
        o = dict(condition=name, era=era, seeds=len(ss))
        for f in DIR_FEATS + ['ppc', 'g_gpe', 'g_ctx', 'intraburst_hz', 'burst_len']:
            if f not in pdr:
                continue
            a, b = pdr.loc[ss, f].astype(float), hr.loc[ss, f].astype(float)
            o[f'{f}_healthy'], o[f'{f}_PD'] = float(b.mean()), float(a.mean())
            o[f'{f}_ratio_min'], o[f'{f}_ratio_max'] = float((a / b).min()), float((a / b).max())
            o[f'{f}_seeds_up'] = int((a > b).sum())
        o['silent_or_below1'] = '; '.join(f"{r.run}_s{sd}: {int(r.silent)} silent, {int(r.below1)} < 1 Hz"
                                          for sd, r in g.set_index('seed').iterrows() if r.silent or r.below1)
        out.append(o)
    O = pd.DataFrame(out)
    O.to_csv(os.path.join(HERE, 'directions.csv'), index=False)
    P.to_csv(os.path.join(HERE, 'per_seed.csv'), index=False)
    return O, P


# ------------------------------------------------------------------------------------------------- spike profiles
def spike_profiles(df, profs):
    rows, claims = [], []
    for name, (new, old) in ALL.items():
        for era, c in (('full PD', new), ('reduced', old)):
            ss = seeds_of(profs, c)
            if not ss:
                continue
            pv = float(POS[int(np.argmax(profs[(c, 'PD', ss[0])]['pvp_density']))])
            for meas, state, label in SPIKE_MEAS:
                if meas not in profs[(c, 'PD', ss[0])]:
                    continue
                P = curve(profs, c, meas, state)
                st = A.peak_stats(P, pv)
                d_mean, d_per = dv(P)
                neff = np.min([profs[(c, 'PD', s)]['n_eff'] for s in ss], 0)
                rows.append(dict(condition=name, era=era, cond=c, measure=label, seeds=len(ss),
                                 x_max=st['x_max'], where=st['where'], seed_argmax=st['seed_argmax'],
                                 dorsal_over_ventral=d_mean, dv_by_seed=[round(x, 3) for x in d_per],
                                 max_over_mean=st['max_over_mean'], x_pv_density_peak=pv,
                                 n_eff_below_8_at=POS[neff < A.FLAG].tolist()))
            g = df[(df.cond == c) & (df.state == 'PD') & df.seed.isin(ss)]
            for r in rows:
                if r['cond'] == c:
                    r['population_raw_beta_PD'] = float(g.raw_beta_all.mean())
    K = pd.DataFrame(rows)
    K.to_csv(os.path.join(HERE, 'peaks.csv'), index=False)
    # claims: F-P dorsal gradient per measure (per spike and absolute output)
    for meas, state, label in SPIKE_MEAS:
        o = K[(K.condition == 'F-P (Pvalb, T3b 180)') & (K.era == 'reduced') & (K.measure == label)]
        n = K[(K.condition == 'F-P (Pvalb, T3b 180)') & (K.era == 'full PD') & (K.measure == label)]
        if o.empty or n.empty:
            continue
        o, n = o.iloc[0], n.iloc[0]
        up = o.dorsal_over_ventral > 1
        s = status(up, [x > 1 for x in n.dv_by_seed] + [n.dorsal_over_ventral > 1], o.x_max, n.x_max,
                   np.log(o.dorsal_over_ventral), np.log(n.dorsal_over_ventral), edge(o.x_max), edge(n.x_max))
        claims.append(dict(claim=f'F-P spike profile: {label}', old=f"max {o.x_max:.2f} ({o['where']}), d/v {o.dorsal_over_ventral:.2f}",
                           new=f"max {n.x_max:.2f} ({n['where']}; seeds {', '.join(f'{x:.2f}' for x in n.seed_argmax)}), "
                               f"d/v {n.dorsal_over_ventral:.2f} ({', '.join(f'{x:.2f}' for x in n.dv_by_seed)})",
                           status=s))
    return K, claims


# --------------------------------------------------------------------------------------------------------- ratios
def ratio(profs, num, den):
    ss = sorted(set(seeds_of(profs, num)) & set(seeds_of(profs, den)))
    R, Rr = [], []
    for s in ss:
        R.append(RA.delta(profs, num, s, 'raw_beta') / RA.delta(profs, den, s, 'raw_beta'))
        Rr.append(RA.prof(profs, num, 'PD', s, 'rate') / RA.prof(profs, den, 'PD', s, 'rate'))
    if not R:
        return None
    R, Rr = np.asarray(R), np.asarray(Rr)
    m, xm, per = RA.peak(R)
    mr, xr, perr = RA.peak(Rr)
    return dict(seeds=ss, R=R, Rr=Rr, m=m, mr=mr, x_max=xm, seed_argmax=per, ends=(float(m[0]), float(m[-1])),
                ends_by_seed=[(float(r[0]), float(r[-1])) for r in R], lo=float(m.min()), hi=float(m.max()),
                dv=float(m[-1] / m[0]), dv_by_seed=[float(r[-1] / r[0]) for r in R],
                rate_x_max=xr, rate_dv=float(mr[-1] / mr[0]), corr=float(np.corrcoef(m, mr)[0, 1]),
                corr_by_seed=[float(np.corrcoef(r, q)[0, 1]) for r, q in zip(R, Rr)])


RATIOS = [('topography', 'F-P (Pvalb, T3b 180)', 'F-PT1 (Pvalb, no ctx beta)', 'topography F-P / F-PT1 (Pvalb)'),
          ('topography', 'F-U (uniform, T3b 180)', None, 'topography F-U / uniform T1 (old only)'),
          ('composition', 'F-P (Pvalb, T3b 180)', 'F-U (uniform, T3b 180)', 'composition F-P / F-U (T3b 180)')]


def ratios(profs):
    res, claims, L = {}, [], []
    for kind, a, b, label in RATIOS:
        if b is None:
            continue
        for era, k in (('reduced', 1), ('full PD', 0)):
            r = ratio(profs, MAIN[a][k], MAIN[b][k])
            if r is not None:
                res[(label, era)] = r
    L += ['# Seed-matched ratios of PD - healthy raw beta profiles, full PD vs reduced state',
          '(results/sweetspot_fullPD/analyze_fullPD.py; same definitions as results/sweetspot/ratio_analysis.py)', '',
          'R_s(x) = Delta_num,s(x) / Delta_den,s(x), Delta = PD - healthy raw beta cross-power profile (kernel sigma 0.12), '
          'seed matched. Rate ratio = PD rate profile ratio. x = 1 is labelled dorsolateral (an assumption).', '',
          '| ratio | state | seeds | max (x) | seed maxima | ventral end -> dorsal end (mean) | ends per seed | '
          'min-max | dorsal/ventral (seeds) | rate ratio d/v | corr(beta ratio, rate ratio) mean profile (seeds) |',
          '|---|---|---|---|---|---|---|---|---|---|---|']
    for (label, era), r in res.items():
        L.append(f"| {label} | {era} | {len(r['seeds'])} | {r['x_max']:.2f} | {', '.join(f'{x:.2f}' for x in r['seed_argmax'])} | "
                 f"{r['ends'][0]:.2f} -> {r['ends'][1]:.2f} | {'; '.join(f'{u:.2f}->{v:.2f}' for u, v in r['ends_by_seed'])} | "
                 f"{r['lo']:.2f}-{r['hi']:.2f} | {r['dv']:.2f} ({', '.join(f'{x:.2f}' for x in r['dv_by_seed'])}) | "
                 f"{r['rate_dv']:.2f} | {r['corr']:.2f} ({', '.join(f'{x:.2f}' for x in r['corr_by_seed'])}) |")
    L += ['', '## Profiles (seed mean)', '', '| ratio | state | ' + ' | '.join(f'{x:.2f}' for x in POS) + ' |',
          '|---|---|' + '---|' * len(POS)]
    for (label, era), r in res.items():
        L.append(f'| {label} | {era} | ' + ' | '.join(f'{x:.2f}' for x in r['m']) + ' |')
        L.append(f'| {label}, rate ratio | {era} | ' + ' | '.join(f'{x:.2f}' for x in r['mr']) + ' |')
    open(os.path.join(HERE, 'ratios.md'), 'w').write('\n'.join(L) + '\n')
    t = 'topography F-P / F-PT1 (Pvalb)'
    if (t, 'reduced') in res and (t, 'full PD') in res:
        o, n = res[(t, 'reduced')], res[(t, 'full PD')]
        claims.append(dict(claim='Topography ratio F-P / F-PT1 (cortical beta topography)',
                           old=f"{o['ends'][0]:.1f} -> {o['ends'][1]:.1f}, max {o['x_max']:.2f}",
                           new=f"{n['ends'][0]:.1f} -> {n['ends'][1]:.1f}, max {n['x_max']:.2f} (seeds "
                               f"{', '.join(f'{x:.2f}' for x in n['seed_argmax'])}); d/v by seed {', '.join(f'{x:.1f}' for x in n['dv_by_seed'])}",
                           status=status(o['dv'] > 1, [x > 1 for x in n['dv_by_seed']] + [n['dv'] > 1], o['x_max'], n['x_max'],
                                         np.log(o['dv']), np.log(n['dv']), edge(o['x_max']), edge(n['x_max']))))
    t = 'composition F-P / F-U (T3b 180)'
    if (t, 'reduced') in res and (t, 'full PD') in res:
        o, n = res[(t, 'reduced')], res[(t, 'full PD')]
        # the old claim: composition is a small (+-5%) effect that follows the rate ratio (r >= 0.97)
        follows = [c >= 0.9 for c in n['corr_by_seed']] + [n['corr'] >= 0.9]
        s1 = status(o['corr'] >= 0.9, follows)
        small_old, small_new = max(abs(o['lo'] - 1), abs(o['hi'] - 1)), max(abs(n['lo'] - 1), abs(n['hi'] - 1))
        claims.append(dict(claim='Composition F-P / F-U: small and follows the rate ratio',
                           old=f"range {o['lo']:.2f}-{o['hi']:.2f}, d/v {o['dv']:.2f}, r {o['corr']:.2f} "
                               f"({', '.join(f'{x:.2f}' for x in o['corr_by_seed'])})",
                           new=f"range {n['lo']:.2f}-{n['hi']:.2f}, d/v {n['dv']:.2f} (rate {n['rate_dv']:.2f}), r {n['corr']:.2f} "
                               f"({', '.join(f'{x:.2f}' for x in n['corr_by_seed'])}); largest deviation {100 * small_new:.0f}% vs {100 * small_old:.0f}%",
                           status=s1))
    return res, claims


# ------------------------------------------------------------------------------------------------------- phase
def phase(df, profs):
    o_c, n_c = MAIN['F-P0 (Pvalb, T3b 0)'][1], MAIN['F-P0 (Pvalb, T3b 0)'][0]
    ref_o, ref_n = MAIN['F-P (Pvalb, T3b 180)'][1], MAIN['F-P (Pvalb, T3b 180)'][0]
    out = {}
    for era, c, r in (('reduced', o_c, ref_o), ('full PD', n_c, ref_n)):
        P = curve(profs, c, 'raw_beta', 'PD-healthy')
        if not len(P):
            continue
        m = P.mean(0)
        i = int(np.argmin(m))
        per = [int(np.argmin(p)) for p in P]
        pop = df[(df.cond == c) & (df.state == 'PD')].set_index('seed').raw_beta_all
        popr = df[(df.cond == r) & (df.state == 'PD')].set_index('seed').raw_beta_all
        ss = sorted(set(pop.index) & set(popr.index))
        out[era] = dict(x_min=float(POS[i]), interior_min=0 < i < len(POS) - 1,
                        seed_x_min=[float(POS[k]) for k in per], seed_interior=[0 < k < len(POS) - 1 for k in per],
                        min_over_max=float(m.min() / m.max()), ends=(float(m[0] / m.max()), float(m[-1] / m.max())),
                        pop=float(pop.loc[ss].mean()), pop_ref=float(popr.loc[ss].mean()),
                        pop_ratio_by_seed=[float(pop[s] / popr[s]) for s in ss], m=m)
    claims = []
    if len(out) == 2:
        o, n = out['reduced'], out['full PD']
        s = status(o['interior_min'], n['seed_interior'] + [n['interior_min']], o['x_min'], n['x_min'],
                   edge_old=edge(o['x_min']), edge_new=edge(n['x_min']))
        # U shape also needs both ends high (>= 0.5 of max); an interior minimum with one low end is a J, not a U
        if s == 'holds' and min(o['ends']) >= 0.5 and min(n['ends']) < 0.5:
            s = 'weakens'
        claims.append(dict(claim='Phase control F-P0: U-shaped PD - healthy raw beta (interior minimum)',
                           old=f"min at {o['x_min']:.2f} ({o['min_over_max']:.2f} of max), ends (ventral / dorsal) {o['ends'][0]:.2f} / {o['ends'][1]:.2f} of max",
                           new=f"min at {n['x_min']:.2f} (seeds {', '.join(f'{x:.2f}' for x in n['seed_x_min'])}; "
                               f"{n['min_over_max']:.2f} of max), ends (ventral / dorsal) {n['ends'][0]:.2f} / {n['ends'][1]:.2f} of max",
                           status=s))
        lo, ln = np.log(o['pop'] / o['pop_ref']), np.log(n['pop'] / n['pop_ref'])
        claims.append(dict(claim='Phase control F-P0: population beta far below F-P (180 deg)',
                           old=f"{o['pop']:.0f} vs {o['pop_ref']:.0f} Hz^2 (x{o['pop'] / o['pop_ref']:.2f})",
                           new=f"{n['pop']:.0f} vs {n['pop_ref']:.0f} Hz^2 (x{n['pop'] / n['pop_ref']:.2f}; seeds "
                               f"{', '.join(f'{x:.2f}' for x in n['pop_ratio_by_seed'])})",
                           status=status(True, [x < 1 for x in n['pop_ratio_by_seed']] + [n['pop'] < n['pop_ref']],
                                         mag_old=lo, mag_new=ln)))
    return out, claims


# ----------------------------------------------------------------------------------------------------------- LFP
def lfp():
    os.makedirs(DETAIL, exist_ok=True)
    LA.HERE = DETAIL
    LA.healthy_of = healthy_of
    LA.CONDS = {f'{k} [{era}]': v[i] for k, v in MAIN.items() for i, era in ((1, 'reduced'), (0, 'full PD'))}
    LA.main()
    S = json.load(open(os.path.join(DETAIL, 'lfp.json')))
    LP.HERE = DETAIL
    LP.CONDS = {}
    for k, (new, old) in PLACE.items():
        for era, c in (('reduced', old), ('full PD', new)):
            LP.CONDS[f'{k} [{era}]'] = (run_dir(c, 'PD', 0)[:-3], run_dir(healthy_of(c), 'healthy', 0)[:-3],
                                       2 if 'loc2' in c else 3, True)
    # F-P at placement 1 (the main runs, no extended contacts) for the core-set comparison
    LP.main()
    PL = json.load(open(os.path.join(DETAIL, 'placement.json')))
    return S, PL


def lfp_claims(S, PL):
    C, rows = S['conditions'], []
    claims = []
    for k in MAIN:
        o, n = C.get(f'{k} [reduced]'), C.get(f'{k} [full PD]')
        if not o or not n:
            continue
        for row in ('mid', 'above'):
            mo, mn = o[row]['monopolar_PD_minus_healthy'], n[row]['monopolar_PD_minus_healthy']
            bo, bn = o[row]['bipolar_detail_mean'], n[row]['bipolar_detail_mean']
            rows.append(dict(condition=k, row=row,
                             mono_old=f"{mo['x_max']:.2f}", mono_new=f"{mn['x_max']:.2f} ({', '.join(f'{x:.2f}' for x in mn['seed_argmax'])})",
                             bip_old=f"{o[row]['bipolar_PD_minus_healthy']['x_max']:.2f}",
                             bip_new=f"{n[row]['bipolar_PD_minus_healthy']['x_max']:.2f} ({', '.join(f'{x:.2f}' for x in n[row]['bipolar_PD_minus_healthy']['seed_argmax'])})",
                             where_old=f"{bo['where']} ({', '.join(o[row]['bipolar_where_by_seed'])})",
                             where_new=f"{bn['where']} ({', '.join(n[row]['bipolar_where_by_seed'])})",
                             dorsal_end_over_interior_old=bo['end_over_interior_max'].get('dorsal', np.nan),
                             dorsal_end_over_interior_new=bn['end_over_interior_max'].get('dorsal', np.nan),
                             interior_max_old=bo['x_max_interior'], interior_max_new=bn['x_max_interior'],
                             cancel_old=o[row]['cancellation_PD_interior_mean'], cancel_new=n[row]['cancellation_PD_interior_mean'],
                             mono_x_old=mo['x_max'], mono_x_new=mn['x_max'], mono_seeds_new=mn['seed_argmax']))
    R = pd.DataFrame(rows, columns=['condition', 'row', 'mono_old', 'mono_new', 'bip_old', 'bip_new', 'where_old', 'where_new',
                                    'dorsal_end_over_interior_old', 'dorsal_end_over_interior_new', 'interior_max_old',
                                    'interior_max_new', 'cancel_old', 'cancel_new', 'mono_x_old', 'mono_x_new', 'mono_seeds_new'])
    # monopolar maximum position (F-P)
    for k in ('F-P (Pvalb, T3b 180)',):
        for row in ('mid', 'above'):
            r = R[(R.condition == k) & (R.row == row)]
            if r.empty:
                continue
            r = r.iloc[0]
            ok = [abs(x - r.mono_x_old) <= 0.1 + 1e-9 for x in r.mono_seeds_new]
            st = 'fails' if abs(r.mono_x_new - r.mono_x_old) > 0.1 + 1e-9 else ('holds' if all(ok) else 'weakens')
            claims.append(dict(claim=f'LFP monopolar max, F-P, {row} row', old=r.mono_old, new=r.mono_new, status=st))
    # bipolar dorsal end: all T3b seed x row cases
    T3 = [k for k in MAIN if 'T3b' in k]
    cases_o = [w for k in T3 if f'{k} [reduced]' in C for row in ('mid', 'above') for w in C[f'{k} [reduced]'][row]['bipolar_where_by_seed']]
    cases_n = [w for k in T3 if f'{k} [full PD]' in C for row in ('mid', 'above') for w in C[f'{k} [full PD]'][row]['bipolar_where_by_seed']]
    if cases_n:
        no, nn = sum(w == 'dorsal end' for w in cases_o), sum(w == 'dorsal end' for w in cases_n)
        r = R[(R.condition == 'F-P (Pvalb, T3b 180)') & (R.row == 'mid')]
        mo_, mn_ = (float(r.iloc[0].dorsal_end_over_interior_old), float(r.iloc[0].dorsal_end_over_interior_new)) if len(r) else (np.nan, np.nan)
        st = 'holds' if nn == len(cases_n) else ('weakens' if nn > len(cases_n) / 2 else 'fails')
        if st == 'holds' and mn_ < 1 + 0.5 * (mo_ - 1):
            st = 'weakens'
        claims.append(dict(claim='LFP bipolar max at the dorsal end pair (T3b conditions, seed x row cases)',
                           old=f'{no}/{len(cases_o)} cases; F-P mid dorsal end / interior max {mo_:.2f}',
                           new=f'{nn}/{len(cases_n)} cases; F-P mid dorsal end / interior max {mn_:.2f}', status=st))
    # cancellation (F-P interior pairs)
    r = R[(R.condition == 'F-P (Pvalb, T3b 180)')]
    if len(r):
        claims.append(dict(claim='LFP bipolar cancellation, F-P interior pairs (mid; above)',
                           old='; '.join(f'{x:.2f}' for x in r.cancel_old), new='; '.join(f'{x:.2f}' for x in r.cancel_new),
                           status='holds' if all(abs(a - b) < 0.1 for a, b in zip(r.cancel_old, r.cancel_new)) else 'weakens'))
    # placements and shell: bipolar dorsal end (core) and extended pair 0.95 / interior
    for k in PLACE:
        o, n = PL.get(f'{k} [reduced]'), PL.get(f'{k} [full PD]')
        if not o or not n:
            continue
        for row in ('mid', 'above'):
            co, cn = o[row]['core'], n[row]['core']
            eo, en = o[row].get('extended', {}), n[row].get('extended', {})
            wn = cn['bipolar_where_by_seed']
            st = 'holds' if all(w == co['bipolar_where_mean'] for w in wn) and cn['bipolar_where_mean'] == co['bipolar_where_mean'] \
                else ('weakens' if cn['bipolar_where_mean'] == co['bipolar_where_mean'] else 'fails')
            claims.append(dict(claim=f'LFP {k}, {row} row: bipolar max (core contacts), extended pair 0.95 / interior max',
                               old=f"{co['bipolar_where_mean']} ({', '.join(co['bipolar_where_by_seed'])}); "
                                   f"0.95/inner {eo.get('pair_0.95_over_inner_max', np.nan):.2f}; seeds {len(o['seeds'])}",
                               new=f"{cn['bipolar_where_mean']} ({', '.join(wn)}); 0.95/inner {en.get('pair_0.95_over_inner_max', np.nan):.2f}; "
                                   f"extended max by seed {', '.join(f'{x:.2f}' for x in en.get('bipolar_max_by_seed', []))}; seeds {len(n['seeds'])}",
                               status=st))
    return R, claims


def write_lfp_md(S, PL, R):
    L = ['# LFP proxy in the full PD state vs the reduced state (results/sweetspot_fullPD/analyze_fullPD.py)', '',
         'Same analysis as results/sweetspot/lfp_analysis.py and lfp_placement.py (their unmodified outputs for both '
         'states are in detail/). LFP PROXY: NetPyNE line-source LFP of a 2-D model; beta 15-30 Hz; contacts at 0.1; '
         'bipolar = adjacent difference at the midpoint; PD - healthy uses the healthy T1 run of the same placement, '
         'contacts and seed. Edge pairs = 0.05 and 0.95.', '',
         '## Main conditions (placement 1, core contacts)', '',
         '| condition | row | monopolar max: reduced | full PD (seeds) | bipolar max: reduced | full PD (seeds) | '
         'bipolar max where: reduced (seeds) | full PD (seeds) | dorsal end / interior max: reduced | full PD | '
         'interior max: reduced | full PD | cancellation (interior): reduced | full PD |',
         '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    for _, r in R.iterrows():
        L.append(f'| {r.condition} | {r.row} | {r.mono_old} | {r.mono_new} | {r.bip_old} | {r.bip_new} | {r.where_old} | '
                 f'{r.where_new} | {r.dorsal_end_over_interior_old:.2f} | {r.dorsal_end_over_interior_new:.2f} | '
                 f'{r.interior_max_old:.2f} | {r.interior_max_new:.2f} | {r.cancel_old:.2f} | {r.cancel_new:.2f} |')
    C = S['conditions']
    L += ['', '## Absolute size (PD - healthy, seed mean, uV^2): maximum of each profile', '',
          '| condition | row | monopolar: reduced | full PD | bipolar: reduced | full PD |', '|---|---|---|---|---|---|']
    for k in MAIN:
        o, n = C.get(f'{k} [reduced]'), C.get(f'{k} [full PD]')
        if not o or not n:
            continue
        for row in ('mid', 'above'):
            f = lambda c, key: max(c[row]['profiles'][key])
            L.append(f"| {k} | {row} | {f(o, 'mono_diff'):.3g} | {f(n, 'mono_diff'):.3g} | {f(o, 'bip_diff'):.3g} | {f(n, 'bip_diff'):.3g} |")
    L += ['', '## Placements and the shell (placement 2, extended contacts -0.2 ... 1.2)', '',
          '| condition | state | seeds | row | spike PD - healthy max | monopolar max (core) | bipolar where (core; seeds) | '
          'dorsal end / interior (core) | extended: bipolar max by seed | pair 0.95 / inner max | pair 0.05 / inner max |',
          '|---|---|---|---|---|---|---|---|---|---|---|']
    for k in PLACE:
        for era in ('reduced', 'full PD'):
            x = PL.get(f'{k} [{era}]')
            if not x:
                continue
            for row in ('mid', 'above'):
                c, e = x[row]['core'], x[row].get('extended', {})
                L.append(f"| {k} | {era} | {len(x['seeds'])} | {row} | {x['spike']['x_max']:.2f} | {c['monopolar']['x_max']:.2f} | "
                         f"{c['bipolar_where_mean']} ({', '.join(c['bipolar_where_by_seed'])}) | "
                         f"{c['bipolar_end_over_interior'].get('dorsal', np.nan):.2f} | "
                         f"{', '.join(f'{v:.2f}' for v in e.get('bipolar_max_by_seed', []))} | "
                         f"{e.get('pair_0.95_over_inner_max', np.nan):.2f} | {e.get('pair_0.05_over_inner_max', np.nan):.2f} |")
            if 'shell_rates' in x:
                sr = x['shell_rates']
                L.append(f"|  | {era} shell cells | | | PD {np.mean([q['mean'] for q in sr['PD']]):.1f} Hz, healthy "
                         f"{np.mean([q['mean'] for q in sr['healthy']]):.1f} Hz | | | | | | |")
    open(os.path.join(HERE, 'lfp.md'), 'w').write('\n'.join(L) + '\n')


# ------------------------------------------------------------------------------------------------------- figures
PAL = {'F-P (Pvalb, T3b 180)': '#257de0', 'F-U (uniform, T3b 180)': '#f47230', 'F-P0 (Pvalb, T3b 0)': '#00b894',
       'F-PT1 (Pvalb, no ctx beta)': '#6a4ce2', 'F-P placement 2': '#c0392b', 'F-P placement 3': '#8e6c3a',
       'F-P placement 2 + shell': '#2c3e50'}


def figures(profs, RR, S, PL):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    # sweet spot: spike profiles, full PD solid, reduced faint dashed
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.2), sharex=True)
    for ax, (meas, state, label) in zip(axs.flat, SPIKE_MEAS):
        for k, (new, old) in MAIN.items():
            for c, kw in ((old, dict(alpha=0.35, lw=1.2, ls='--')), (new, dict(lw=2))):
                P = curve(profs, c, meas, state) if seeds_of(profs, c) and meas in profs[(c, 'PD', seeds_of(profs, c)[0])] else []
                if len(P):
                    ax.plot(POS, np.nanmean(P, 0), color=PAL[k], label=k if c == new else None, **kw)
                    if c == new:
                        ax.fill_between(POS, *(np.nanmean(P, 0) + np.array([-1, 1])[:, None] * np.nanstd(P, 0)), color=PAL[k], alpha=0.12, lw=0)
        ax.set_title(label, fontsize=10)
        ax.set_xlabel('model axis (1 = dorsolateral, assumed)')
    axs[0, 0].legend(fontsize=8, frameon=False)
    fig.suptitle('Spike profiles, full PD (solid, +-SD over 3 seeds) vs reduced PD state (faint dashed), 603 cells', fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig_sweetspot.png'), dpi=150)
    plt.close(fig)
    # ratios
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    for ax, label in zip(axs, ['topography F-P / F-PT1 (Pvalb)', 'composition F-P / F-U (T3b 180)']):
        for era, kw in (('reduced', dict(alpha=0.35, lw=1.2, ls='--')), ('full PD', dict(lw=2))):
            r = RR.get((label, era))
            if r is None:
                continue
            ax.plot(POS, r['m'], color='#257de0', label=f'raw beta ratio, {era}', **kw)
            ax.plot(POS, r['mr'], color='#f47230', label=f'PD rate ratio, {era}', **kw)
            if era == 'full PD':
                ax.fill_between(POS, r['m'] - r['R'].std(0), r['m'] + r['R'].std(0), color='#257de0', alpha=0.12, lw=0)
        ax.axhline(1, color='k', lw=0.6)
        ax.set_title(label, fontsize=10)
        ax.set_xlabel('model axis (1 = dorsolateral, assumed)')
        ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig_ratio.png'), dpi=150)
    plt.close(fig)
    # LFP: PD - healthy, each curve / its own max (shape), mono and bipolar, mid and above; plus placement-2 extended
    C = S['conditions']
    fig, axs = plt.subplots(2, 3, figsize=(14, 7.2))
    for i, row in enumerate(('mid', 'above')):
        for j, (key, xk) in enumerate((('mono_diff', 'axis'), ('bip_diff', 'mid'))):
            ax = axs[i, j]
            for k in MAIN:
                for era, kw in (('reduced', dict(alpha=0.35, lw=1.2, ls='--')), ('full PD', dict(lw=2, marker='o', ms=3))):
                    c = C.get(f'{k} [{era}]')
                    if c:
                        y = np.asarray(c[row]['profiles'][key])
                        ax.plot(c[row]['profiles'][xk], y / y.max(), color=PAL[k], label=k if era == 'full PD' else None, **kw)
            ax.set_title(f"{'monopolar' if j == 0 else 'bipolar'} LFP beta, {row} row (PD - healthy / own max)", fontsize=9)
        ax = axs[i, 2]
        for k in PLACE:
            for era, kw in (('reduced', dict(alpha=0.35, lw=1.2, ls='--')), ('full PD', dict(lw=2, marker='o', ms=3))):
                x = PL.get(f'{k} [{era}]')
                if x and 'extended' in x[row]:
                    y = np.asarray(x[row]['extended']['profiles']['bip'])
                    ax.plot(x[row]['extended']['profiles']['mid'], y / y.max(), color=PAL[k], label=k if era == 'full PD' else None, **kw)
        ax.axvspan(0, 1, color='0.9', zorder=-1)
        ax.set_title(f'bipolar, extended contacts, {row} row (/ own max)', fontsize=9)
    for ax in axs.flat:
        ax.set_xlabel('model axis (1 = dorsolateral, assumed)', fontsize=8)
    axs[0, 0].legend(fontsize=7, frameon=False)
    axs[0, 2].legend(fontsize=7, frameon=False)
    fig.suptitle('LFP beta proxy, full PD (solid) vs reduced PD state (faint dashed), seed means', fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig_lfp.png'), dpi=150)
    plt.close(fig)


def main():
    os.makedirs(HERE, exist_ok=True)
    hc = healthy_check()
    print('healthy reproduction check:', hc)
    df, profs = collect()
    O, P = directions()
    K, c_spk = spike_profiles(df, profs)
    RR, c_rat = ratios(profs)
    PH, c_ph = phase(df, profs)
    S, PL = lfp()
    R, c_lfp = lfp_claims(S, PL)
    write_lfp_md(S, PL, R)
    figures(profs, RR, S, PL)
    claims = c_spk + c_rat + c_ph + c_lfp
    L = ['## Healthy reproduction check', '', f'```\n{json.dumps(hc)}\n```', '',
         '## Holds / weakens / fails', '', '| claim | reduced PD state (old) | full PD (new) | status |', '|---|---|---|---|']
    L += [f"| {c['claim']} | {c['old']} | {c['new']} | **{c['status']}** |" for c in claims]
    L += ['', '## Direction check at 603 cells (PD vs matched healthy, per seed)', '',
          '| condition | state | seeds | ' + ' | '.join(f'{f} H -> PD (ratio range; seeds up)' for f in DIR_FEATS) + ' | g GPe H -> PD (nS) | g ctx H -> PD (nS) | silent / < 1 Hz |',
          '|---|---|---|' + '---|' * (len(DIR_FEATS) + 3)]
    for _, o in O.iterrows():
        cells = []
        for f in DIR_FEATS:
            cells.append(f"{o[f + '_healthy']:.3g} -> {o[f + '_PD']:.3g} (x{o[f + '_ratio_min']:.2f}-{o[f + '_ratio_max']:.2f}; {int(o[f + '_seeds_up'])}/{int(o.seeds)})")
        g = lambda f: f"{o.get(f + '_healthy', np.nan):.2f} -> {o.get(f + '_PD', np.nan):.2f}"
        L.append(f"| {o.condition} | {o.era} | {int(o.seeds)} | " + ' | '.join(cells) + f" | {g('g_gpe')} | {g('g_ctx')} | {o.silent_or_below1 or 'none'} |")
    L += ['', '## Population numbers (PD, seed mean)', '', '| condition | state | rate (Hz) | raw beta (Hz^2) | normalised beta |', '|---|---|---|---|---|']
    for k, (new, old) in ALL.items():
        for era, c in (('reduced', old), ('full PD', new)):
            g = df[(df.cond == c) & (df.state == 'PD')]
            if len(g):
                L.append(f'| {k} | {era} | {g.rate.mean():.2f} | {g.raw_beta_all.mean():.1f} | {g.norm_beta_all.mean():.4f} |')
    open(os.path.join(HERE, 'summary_tables.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
