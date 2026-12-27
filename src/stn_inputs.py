"""
Connect the STN input models to the NetPyNE network:

- cortical_arrivals.py (open loop): arrival events for every STN cell are generated
  before the simulation; each STN cell gets one VecStim with its own event times,
  connected 1:1 to a 'glut' synapse on the soma. Optionally (cfg.ctx_topography) the
  arrival rate is scaled per cell by its position along the STN axis. Called from netParams.py.
- gpe_feedback.py (closed loop): GPeInputGenerator is stepped during the simulation
  (every cfg.gpe_dt) with the STN spikes of the previous step; its inhibitory arrivals
  are delivered to 'GABA' synapses on the STN cells. Called from init.py.

cfg.input_version selects the input models: 1 = cortical_arrivals.py + gpe_feedback.py (cortical beta),
2 = cortical_arrivals_v2.py + gpe_feedback_v2.py (GPe is the primary beta source, cortical beta a
supplement), 3 = cortical_arrivals_v2.py + gpe_feedback_v3.py (as 2, with topographic GPe-STN connections
and parkinsonian beta graded along the STN axis), 4 = cortical_arrivals_v2.py + gpe_openloop.py (open-loop GPe, configuration F). cfg.ctx_state / cfg.gpe_state choose each model's 'healthy' or 'parkinsonian' state
(gpe_state applies to v2 only).

Both generators index STN cells 0..nSTN-1 in gid order: PV+ cells first, then PV-.
Conductances (nS per arrival) are used as NetCon weights in uS.
Runs in one process, or over MPI for configuration F3b (src/parallel.py; the closed-loop GPe reads local spikes only).
"""
import math
import time
import dataclasses

import numpy as np
from neuron import h

import cortical_arrivals
import cortical_arrivals_v2
import gpe_feedback
import gpe_feedback_v2
import gpe_feedback_v3
import gpe_openloop
import input_modulation
import parallel

STN_POPS = ['PVP_pop', 'PVN_pop']
# signals of the cortical input saved with the spikes (network_metrics.spike_data): the population arrival rate
# (1 ms bins) and, with cfg.ctx_rate_mod, the rate envelope and slow-oscillation phase
CTX_SIGNALS = {}


def input_models(cfg):
    if cfg.input_version == 1:
        return cortical_arrivals, gpe_feedback
    if cfg.input_version == 2:
        return cortical_arrivals_v2, gpe_feedback_v2
    if cfg.input_version == 3:
        return cortical_arrivals_v2, gpe_feedback_v3
    if cfg.input_version == 4:  # open-loop GPe (configuration F): hard-coded GP-TI trains, no STN->GPe feedback
        return cortical_arrivals_v2, gpe_openloop
    raise ValueError(f'unknown cfg.input_version {cfg.input_version}')


def stn_table(sim):
    """All STN cells (over every rank) in STN index order (PV+ then PV-, by gid): gids, cellType, axis, gidsByPop."""
    tab = getattr(sim.net, '_stnTable', None)
    if tab is None:
        own = [(STN_POPS.index(c.tags['pop']), int(c.gid), c.tags['cellType'], axis_position(c.tags))
               for c in sim.net.cells if c.tags.get('pop') in STN_POPS]
        rows = sorted(r for part in parallel.allgather(own) for r in part)
        tab = dict(gids=[r[1] for r in rows], cellType=[r[2] for r in rows], axis=[r[3] for r in rows],
                   gidsByPop={p: [r[1] for r in rows if r[0] == k] for k, p in enumerate(STN_POPS)})
        sim.net._stnTable = tab
    return tab


# ------------------------------------------------ CORTEX ------------------------------------------------
DIRECT_CTX = []  # MPI runs: (STN index, section, arrival times ms, weight uS) of this rank's cells (create_direct_cortex)


def create_direct_cortex(sim, cfg, synMech):
    """MPI runs (src/parallel.py): the cortical VecStims of this rank's cells, one per (cell, site section), connected to a
    'glut' synapse at the section midpoint: the synapses, weights, delays and event times of the NetPyNE populations
    used in serial runs, but local objects without gids."""
    gids = stn_table(sim)['gids']
    cells = {c.gid: c for c in sim.net.cells}
    keep = []
    for i, sec, tt, w in DIRECT_CTX:
        syn = h.Exp2Syn(cells[gids[i]].secs[sec]['hObj'](0.5))
        syn.e, syn.tau1, syn.tau2 = synMech['e'], synMech['tau1'], synMech['tau2']
        vec = h.Vector(tt[tt <= cfg.duration])
        vs = h.VecStim()
        vs.play(vec)
        nc = h.NetCon(vs, syn)
        nc.weight[0], nc.delay = w, cfg.ctx_delay
        keep.append((syn, vec, vs, nc))
    DIRECT_CTX.clear()
    sim._directCtx = keep


def section_info(secs):
    """[(name, midpoint path distance from the soma centre in um, length um)] for a netpyne cell's secs dict, or for the
    hoc SThcell template (secs=None; names converted to netpyne's 'dend0_12' form)."""
    if secs is None:
        h.load_file('cells/SThprotocell.hoc')
        proto = h.SThproto()
        c = h.SThcell(0, proto)
        items = [('soma', c.soma)] + [(s.name().split('.')[-1].replace('[', '_').replace(']', ''), s) for s in c.dend0] + \
                [(s.name().split('.')[-1].replace('[', '_').replace(']', ''), s) for s in c.dend1]
    else:
        items = [(n, s['hObj']) for n, s in secs.items()]
    soma = dict(items)['soma']
    return [(n, 0.0 if n == 'soma' else h.distance(soma(0.5), s(0.5)), s.L) for n, s in items]


def synapse_sites(cell_or_info, placement, n, rng, kind='gpe', cell_type=None):
    """Draw n synapse sites (section names, synapse at the section midpoint).

    placement None: the default layout. GPe: PV+ uniformly over the dendritic sections, PV- on the soma; cortex: soma.
    placement dict (F3, anatomical): {'classes': {name: [d_min, d_max]}, 'weights': {name or 'soma': fraction}}; a
    class holds the dendritic sections whose midpoint path distance from the soma lies in [d_min, d_max) um; a site is
    drawn by class weight, then a section within the class with probability proportional to its length."""
    if isinstance(cell_or_info, list):
        info = cell_or_info
    else:
        info = section_info(cell_or_info.secs)
        cell_type = cell_or_info.tags['cellType']
    dend = [x for x in info if x[0] != 'soma']
    if not placement:
        if kind == 'gpe' and cell_type == 'PVP_cell':
            return [dend[i][0] for i in rng.integers(len(dend), size=n)]
        return ['soma'] * n
    names = list(placement['weights'])
    p = np.array([placement['weights'][k] for k in names], dtype=float)
    p = p / p.sum()
    pools = {}
    for k in names:
        if k == 'soma':
            pools[k] = [('soma', 1.0)]
        else:
            lo, hi = placement['classes'][k]
            pools[k] = [(nm, L) for nm, d, L in dend if lo <= d < hi]
            if not pools[k]:
                raise ValueError(f'synapse placement class {k!r} [{lo}, {hi}) um holds no sections')
    # vectorised rng.choice(p=...): one uniform per draw through the cumulative weights, so the random stream and the sites
    # are those of one rng.choice call per site (needed at 5400 cells: 10^6 draws)
    def cdf(q):
        c = (q / q.sum()).cumsum()
        return c / c[-1]
    cls = cdf(p).searchsorted(rng.random(n), side='right')
    u = rng.random(n)
    out = np.empty(n, dtype=object)
    for ci in np.unique(cls):
        pool = pools[names[ci]]
        k = cls == ci
        out[k] = np.array([x[0] for x in pool], dtype=object)[
            cdf(np.array([x[1] for x in pool], dtype=float)).searchsorted(u[k], side='right')]
    return out.tolist()


def axis_position(loc):
    # position along the STN axis (the 45-deg diagonal), 0..1, from normalized cell coordinates
    return float(np.clip((loc['xnorm'] + loc['ynorm']) / 2, 0, 1))

def topography_scale(cellLocs, cfg):
    # per-cell cortical rate scale from the position along the STN axis: scale = intercept + slope * axis,
    # normalized to mean 1
    axis = np.array([axis_position(loc) for loc in cellLocs])
    variant = getattr(cfg, 'ctx_topo_variant', None)
    if variant is not None: # results/ctx_topography; replaces cfg.ctx_topography
        import ctx_topography
        return axis, ctx_topography.rate_scale(axis, variant)
    if cfg.ctx_topography is None:
        return axis, np.ones(len(axis))
    intercept, slope = cfg.ctx_topography
    scale = intercept + slope * axis
    if np.any(scale <= 0):
        raise ValueError(f'cfg.ctx_topography {cfg.ctx_topography} gives a non-positive rate scale along the STN axis')
    return axis, scale / scale.mean()

def separate_coincident(times_ms, step=1e-6):
    # VecStim replays coincident events back to back; with float rounding the 2nd can fall a hair before t and
    # NEURON aborts (net_send td-t < 0). Spread coincident events by `step` ms (1 ns) so times strictly increase.
    t = np.asarray(times_ms, dtype=float)
    if len(t) < 2:
        return t
    runId = np.cumsum(np.r_[True, np.diff(t) > step / 2])
    rank = np.arange(len(t)) - np.searchsorted(runId, runId)
    return t + rank * step

def profile_scale(axis, profile):
    # per-cell factor from a tabulated profile {'x': [...], 'y': [...]} (linear interpolation, constant beyond the ends),
    # normalized to mean 1 over the given cells so the mean drive is unchanged
    v = np.interp(axis, profile['x'], profile['y'])
    if np.any(v <= 0):
        raise ValueError('profile gives a non-positive scale')
    return v / v.mean()


def local_fraction(axis, isA, sigma):
    # Gaussian-kernel local fraction of cells with isA at each cell's axis position
    w = np.exp(-(axis[:, None] - axis[None, :]) ** 2 / (2 * sigma ** 2))
    return (w @ isA.astype(float)) / w.sum(1)


def gpe_cell_scale(axis, isPVP, spec):
    # cfg.gpe_gscale: per-cell GPe->STN conductance factor g_i = P(a_i) * r_t / rbar(a_i) (normalized to mean 1),
    # rbar(a) = f(a) r_PV+ + (1 - f(a)) r_PV-, f = local PV+ fraction of the model cells (kernel spec['pv_frac_sigma']);
    # without 'type_ratio' g_i = P(a_i). P from spec['profile'] (flat if None).
    P = np.interp(axis, spec['profile']['x'], spec['profile']['y']) if spec.get('profile') else np.ones(len(axis))
    r = spec.get('type_ratio')
    if r:
        f = local_fraction(axis, isPVP, spec.get('pv_frac_sigma', 0.1))
        rt = np.where(isPVP, r['PVP'], r['PVN'])
        P = P * rt / (f * r['PVP'] + (1 - f) * r['PVN'])
    return P / P.mean()


CELL_SCALES = {} # per-cell scales of the optional receptor profiles, saved with the spikes (network_metrics.spike_data)


MOTOR_BETA_SCHEDULE = {}  # T3b: predicted GPe episodes, checked against the live generator in GPeFeedback.save


def motor_beta_setup(cfg, axis, nSTN):
    """T3b (cfg.ctx_motor_beta, off by default; set in PD conditions only, results/sweetspot): beta modulation of the
    motor-territory component of the cortical input. The mean arrival rate is unchanged (cos has mean 0); the rate of
    cell i is multiplied by 1 + d_i cos(2 pi f t + phi_ep(t)) during GPe beta episodes, with d_i = D T_motor(x_i)
    (Plantinga 2018 intervals, stn_drive_topography.territories) and D such that the population mean of d_i is
    spec['depth_mean']. f and phi_ep(t) are the open-loop GPe's beta frequency and common episode phase (same draws,
    gpe_openloop.common_phase_schedule; checked against the live generator in GPeFeedback.save). Applied by exact
    thinning: arrivals are generated at (1 + max d) x the rate, then cell i keeps an arrival with prob mod_i(t)/(1+max d).
    Returns (d per cell, modulation function (cell ids, times ms) -> factor, 1 + max d)."""
    import gpe_openloop
    import stn_drive_topography as D
    spec = cfg.ctx_motor_beta
    if cfg.input_version != 4:
        raise ValueError('cfg.ctx_motor_beta needs the open-loop GPe (cfg.input_version 4)')
    if abs(cfg.ctx_dt - cfg.gpe_dt) > 1e-12:
        raise ValueError('cfg.ctx_motor_beta needs cfg.ctx_dt == cfg.gpe_dt')
    tm = D.territories(np.asarray(axis, float))['motor']
    d = spec['depth_mean'] * tm / tm.mean()
    if d.max() > 1:
        raise ValueError(f'T3b depth exceeds 1 (max {d.max():.2f})')
    sp = {**gpe_openloop.STATES[cfg.gpe_state], **cfg.gpe_params}
    duty = getattr(cfg, 'gpe_duty', 'episodes')
    # spec['clock'] (results/pd_direction leave-one-out; off by default): take the beta phase schedule from another GPe
    # state, e.g. {'gpe_state': 'parkinsonian', 'gpe_duty': 'sustained', 'gpe_params': {...}}, when the simulated GPe has
    # none (healthy GPe). The schedule then cannot be checked against the live generator.
    clock = spec.get('clock')
    if clock:
        sp = {**gpe_openloop.STATES[clock['gpe_state']], **clock.get('gpe_params', {})}
        duty = clock.get('gpe_duty', 'episodes')
    nSteps = int(np.ceil(cfg.duration / 1000 / cfg.gpe_dt)) + 2
    inB, phi, episodes, fb = gpe_openloop.common_phase_schedule(
        nSTN, nSteps, cfg.gpe_dt, cfg.gpe_seed, getattr(cfg, 'gpe_n_trains', None), duty=duty, **sp)
    MOTOR_BETA_SCHEDULE.clear()
    MOTOR_BETA_SCHEDULE['episodes'] = episodes
    MOTOR_BETA_SCHEDULE['own_clock'] = bool(clock)
    # bin k of the arrival generator (left edge k * ctx_dt) uses the GPe's phase at step k (time k * gpe_dt)
    # spec['phase_deg'] (default 0): cortical phase relative to the GPe rate oscillation. At 0 the cortical excitation
    # peaks when the GPe inhibition peaks (the literal 'same common phase'); 180 puts it at the GPe trough.
    theta = 2 * np.pi * fb * np.arange(nSteps) * cfg.gpe_dt + phi + np.deg2rad(spec.get('phase_deg', 0.0))
    osc = (inB * np.cos(theta)).astype(np.float64)

    def mod(ids, t_ms):
        k = np.minimum(np.floor(t_ms / (cfg.gpe_dt * 1000) + 1e-9).astype(int), nSteps - 1)
        return 1.0 + d[ids] * osc[k]
    CTX_SIGNALS['ctx_motor_beta_depth'] = d.astype(np.float32)
    CTX_SIGNALS['ctx_motor_beta_osc'] = osc.astype(np.float32)
    print(f"  T3b motor cortical beta: D = {spec['depth_mean'] / tm.mean():.3f} x T_motor (cell mean {d.mean():.3f}, "
          f"range {d.min():.3f}-{d.max():.3f}), f = {fb} Hz on the GPe common phase + {spec.get('phase_deg', 0.0):g} deg, {len(episodes)} phase segments "
          f"(in beta {inB.mean() * 100:.0f}% of the time)")
    return d, mod, 1.0 + d.max()


def ctx_corr_c(cfg, nTrains):
    """C1 (results/pd_direction; cfg.ctx_corr, default None = off): pairwise correlation c of the cortical trains one
    STN cell receives, e.g. {'c': 0.2}. Needs cfg.ctx_n_trains with c * n_trains >= 1."""
    spec = getattr(cfg, 'ctx_corr', None)
    if not spec:
        return None
    c = float(spec['c'])
    if not nTrains:
        raise ValueError('cfg.ctx_corr needs cfg.ctx_n_trains')
    if not 0 < c <= 1 or c * nTrains < 1:
        raise ValueError(f'cfg.ctx_corr c = {c} needs 0 < c <= 1 and c x n_trains >= 1')
    return c


def ctx_corr_jitter(cfg):
    """Volley jitter (results/burst_jitter; cfg.ctx_corr['jitter_ms'], default 0 = off): SD (ms) of the independent
    Gaussian time shift given to each copied spike of a mother event."""
    s = float((getattr(cfg, 'ctx_corr', None) or {}).get('jitter_ms', 0.0))
    if not 0 <= s < np.inf:
        raise ValueError(f"cfg.ctx_corr jitter_ms = {s} must be >= 0")
    return s


def jitter_trains(times, trains, sd, duration, rng):
    """Shift every spike by N(0, sd) ms, wrapped into [0, duration): no spike is lost or added, so every train keeps its
    spike count and mean rate. Returns (times, train index), sorted by time."""
    t = np.mod(times + rng.normal(0.0, sd, len(times)), duration)
    t[t >= duration] = 0.0  # np.mod can round a tiny negative value up to duration
    order = np.argsort(t, kind='stable')
    return t[order], trains[order]


def conductance_stats(tt, duration, t0, peak_nS, tau1=1.0, tau2=5.0, dt=0.1):
    """Mean and SD over t0..duration (ms) of one cell's summed cortical conductance (nS): arrivals through the 'glut'
    Exp2Syn kernel (netParams: 1 / 5 ms, peak-normalised). Log only; not used by the simulation."""
    from scipy.signal import lfilter
    n = int(round(duration / dt))
    x = np.bincount(np.clip((np.asarray(tt) / dt).astype(int), 0, n - 1), minlength=n).astype(float)
    a1, a2 = np.exp(-dt / tau1), np.exp(-dt / tau2)
    tp = tau1 * tau2 / (tau2 - tau1) * np.log(tau2 / tau1)
    g = lfilter([1.0], [1.0, -a2], x) - lfilter([1.0], [1.0, -a1], x)
    g = g[int(round(t0 / dt)):] * peak_nS / (np.exp(-tp / tau2) - np.exp(-tp / tau1))
    return g.mean(), g.std()


def mip_trains(tt, nT, c, rng):
    """Multiple-interaction process (Kuhn et al. 2003) built from a cell's arrival stream tt (ms, sorted): each arrival
    becomes a mother event with probability 1/(nT c) (thinning keeps the stream's time course: beta modulation, shared
    assembly events), and each mother event is copied, at the same time, to Binomial(nT, c) distinct trains. Every train
    keeps its mean rate (the cell's total in expectation) and any two trains have zero-lag count correlation c.
    Returns (times, train index), sorted by time."""
    mothers = tt[rng.random(len(tt)) < 1.0 / (nT * c)]
    k = rng.binomial(nT, c, size=len(mothers))
    times = np.repeat(mothers, k)
    trains = np.concatenate([rng.choice(nT, kk, replace=False) for kk in k]) if len(k) else np.empty(0, int)
    order = np.argsort(times, kind='stable')
    return times[order], trains[order].astype(int)


def add_cortical_input(netParams, cfg, cellLocsPerPop):
    # cellLocsPerPop: {pop: cellsList with 'xnorm'/'ynorm'}, in STN index order (PVP_pop, PVN_pop)
    ctxModel, _ = input_models(cfg)
    params = dataclasses.replace(ctxModel.STATES[cfg.ctx_state], **cfg.ctx_overrides)
    # state-independent scalar on the cortical conductance per arrival (configuration F2c healthy recalibration; 1.0 = off)
    ctxScale = getattr(cfg, 'ctx_drive_scale', 1.0)
    if ctxScale != 1.0:
        params = dataclasses.replace(params, conductance_nS=params.conductance_nS * ctxScale)
    # PD-only cortico-STN conductance factor (results/pd_state_E, Chu et al. 2017: x0.34; default 1.0 = unchanged)
    # F3b (cfg.ctx_n_trains, off by default): many cortical trains per cell at a near-quantal unitary conductance
    # (cfg.ctx_unitary_nS replaces the per-arrival conductance and ctx_drive_scale) and a total arrival-rate factor
    # (cfg.ctx_rate_scale on the generator rate); each arrival is assigned to one of the cell's trains at random (exact
    # split of the Poisson stream into independent trains), each train sits at one fixed site (cfg.ctx_placement)
    nCtxTrains = getattr(cfg, 'ctx_n_trains', None)
    if nCtxTrains:
        if not getattr(cfg, 'ctx_placement', None):
            raise ValueError('cfg.ctx_n_trains needs cfg.ctx_placement')
        if ctxScale != 1.0:
            raise ValueError('cfg.ctx_n_trains sets the unitary conductance (cfg.ctx_unitary_nS); leave ctx_drive_scale at 1')
        params = dataclasses.replace(params, conductance_nS=float(cfg.ctx_unitary_nS),
                                     rate_hz=params.rate_hz * float(getattr(cfg, 'ctx_rate_scale', 1.0)))
    # C2 (results/pd_direction; cfg.ctx_syn_scale, default 1.0 = off): cortico-STN synapse loss as a factor on the
    # conductance per arrival, applied in whatever state it is set (set in PD conditions only; Chu et al. 2017)
    synS = float(getattr(cfg, 'ctx_syn_scale', 1.0))
    if synS != 1.0:
        params = dataclasses.replace(params, conductance_nS=params.conductance_nS * synS)
    pdG = getattr(cfg, 'ctx_pd_gscale', 1.0)
    if cfg.ctx_state == 'parkinsonian' and pdG != 1.0:
        params = dataclasses.replace(params, conductance_nS=params.conductance_nS * pdG)
    cellLocs = [loc for locs in cellLocsPerPop.values() for loc in locs]
    nSTN = len(cellLocs)
    nAssemblies = max(1, math.ceil(nSTN / cfg.ctx_cells_per_assembly))
    axis, scale = topography_scale(cellLocs, cfg)

    # optional time-varying rate envelope (held-out validation hook, off by default: cfg.ctx_rate_mod = None)
    rateMod = getattr(cfg, 'ctx_rate_mod', None)
    extra = {}
    CTX_SIGNALS.clear()
    if rateMod is not None:
        nSteps = int(np.ceil(cfg.duration / 1000 / cfg.ctx_dt))
        spec = {'seed': cfg.ctx_seed, **rateMod} if rateMod['type'] == 'slow_osc' else rateMod # slow-wave timing differs per seed
        envelope, signals = input_modulation.ctx_envelope(spec, nSteps, cfg.ctx_dt)
        extra['rate_envelope'] = envelope
        CTX_SIGNALS.update(signals)

    # generate at the highest per-cell rate, then thin each cell's events to its own rate
    # (thinning keeps the arrivals Poisson and keeps the shared fraction of each cell's input)
    # T3b (cfg.ctx_motor_beta, off by default): per-cell motor-cortex beta on the GPe common phase, by the same thinning
    boost, pKeepMB = 1.0, (lambda ids, t: 1.0)
    if getattr(cfg, 'ctx_motor_beta', None):
        _, _mod, boost = motor_beta_setup(cfg, axis, nSTN)
        pKeepMB = lambda ids, t: _mod(ids, t) / boost
    par = parallel.active()  # MPI: arrivals are generated on rank 0 and each rank gets its own cells' arrivals
    if par and not (nCtxTrains and getattr(cfg, 'ctx_placement', None)):
        raise NotImplementedError('MPI runs need cfg.ctx_n_trains and cfg.ctx_placement (configuration F3b)')
    if parallel.rank() == 0:
        time_s, neuron_id, _ = ctxModel.generate_arrivals(n_neurons=nSTN, duration_s=cfg.duration / 1000, dt_s=cfg.ctx_dt,
                                                 params=dataclasses.replace(params, rate_hz=params.rate_hz * scale.max() * boost),
                                                 n_assemblies=nAssemblies, seed=cfg.ctx_seed, **extra)
        keep = np.random.default_rng([cfg.ctx_seed, 1]).random(len(time_s)) < (scale / scale.max())[neuron_id] * pKeepMB(neuron_id, time_s * 1000)
        time_ms, neuron_id = time_s[keep] * 1000, neuron_id[keep]
        del time_s, keep
    else:
        time_ms, neuron_id = np.empty(0), np.empty(0, dtype=np.int32)
    nArrivals = len(time_ms)
    ctxRate = (np.histogram(time_ms, bins=np.arange(0, cfg.duration + 1, 1.0))[0] / nSTN * 1000).astype(np.float32)
    rates = np.bincount(neuron_id, minlength=nSTN) / (cfg.duration / 1000)
    if par:
        time_ms, neuron_id = parallel.scatter_arrivals(time_ms, neuron_id, nSTN)

    # optional per-cell cortical conductance profile (cfg.ctx_gscale, off by default): weight x profile(axis), mean 1
    gScale = profile_scale(axis, cfg.ctx_gscale) if getattr(cfg, 'ctx_gscale', None) else None
    variant = getattr(cfg, 'ctx_topo_variant', None)
    if variant is not None:
        import ctx_topography
        if gScale is not None:
            raise ValueError('cfg.ctx_topo_variant cannot be combined with cfg.ctx_gscale')
        gScale = ctx_topography.g_scale(axis, variant)
    CELL_SCALES.clear()
    if gScale is not None:
        CELL_SCALES['ctx_gscale'] = gScale.astype(np.float32)
    # F3 (cfg.ctx_placement, off by default = one somatic synapse): each cortical arrival goes to a site drawn from the
    # anatomical placement spec (synapse_sites), one VecStim population per site section
    ctxPlace = getattr(cfg, 'ctx_placement', None)
    corrC, jitterMs = ctx_corr_c(cfg, nCtxTrains), ctx_corr_jitter(cfg)
    gStats = np.full((nSTN, 2), np.nan)  # per cell: mean, SD of the summed cortical conductance (log; F3b trains only)
    delivered = np.bincount(neuron_id, minlength=nSTN).astype(float)  # arrivals per cell actually delivered (log)
    if ctxPlace:
        info = section_info(None)
        placeRng = np.random.default_rng([cfg.ctx_seed, 2])
    first = 0
    for pop, locs in cellLocsPerPop.items():
        n = len(locs)
        weight = params.conductance_nS * 1e-3 if gScale is None else (params.conductance_nS * 1e-3 * gScale[first:first + n]).tolist()
        if ctxPlace:
            bySite = {}
            for i in range(n):
                if par and not parallel.is_local(first + i):
                    synapse_sites(info, ctxPlace, int(nCtxTrains), placeRng, kind='ctx')  # keep the shared stream in step
                    continue
                tt = time_ms[neuron_id == first + i]
                if nCtxTrains:
                    trainSites = np.array(synapse_sites(info, ctxPlace, int(nCtxTrains), placeRng, kind='ctx'))
                    trainIdx = np.random.default_rng([cfg.ctx_seed, 3, first + i]).integers(int(nCtxTrains), size=len(tt))
                    if corrC:  # C1: correlated trains within the cell (MIP), same mean rate per train
                        tt, trainIdx = mip_trains(tt, int(nCtxTrains), corrC, np.random.default_rng([cfg.ctx_seed, 5, first + i]))
                        if jitterMs:  # own random stream, so jitter 0 leaves every existing draw unchanged
                            tt, trainIdx = jitter_trains(tt, trainIdx, jitterMs, cfg.duration,
                                                         np.random.default_rng([cfg.ctx_seed, 6, first + i]))
                    sites = trainSites[trainIdx]
                    delivered[first + i] = len(tt)
                    gStats[first + i] = conductance_stats(tt, cfg.duration, cfg.metrics_t0,
                                                          params.conductance_nS * (1.0 if gScale is None else gScale[first + i]))
                else:
                    sites = np.array(synapse_sites(info, ctxPlace, len(tt), placeRng, kind='ctx'))
                for s in np.unique(sites):
                    if par:
                        DIRECT_CTX.append((first + i, str(s), separate_coincident(tt[sites == s]),
                                           weight[i] if isinstance(weight, list) else weight))
                    else:
                        bySite.setdefault(s, [[] for _ in range(n)])[i] = separate_coincident(tt[sites == s]).tolist()
            for s, spk in sorted(bySite.items()):
                netParams.popParams[f'Ctx_{pop}_{s}'] = {'cellModel': 'VecStim', 'numCells': n, 'spkTimes': spk}
                netParams.connParams[f'Ctx->{pop}_{s}'] = {'preConds': {'pop': f'Ctx_{pop}_{s}'}, 'postConds': {'pop': pop},
                                                         'connList': [[i, i] for i in range(n)], 'synMech': 'glut',
                                                         'weight': weight, 'delay': cfg.ctx_delay, 'sec': s, 'loc': 0.5}
            first += n
            continue
        spkTimes = [separate_coincident(time_ms[neuron_id == first + i]).tolist() for i in range(n)] # sorted by generate_arrivals
        netParams.popParams[f'Ctx_{pop}'] = {'cellModel': 'VecStim', 'numCells': n, 'spkTimes': spkTimes}
        netParams.connParams[f'Ctx->{pop}'] = {'preConds': {'pop': f'Ctx_{pop}'}, 'postConds': {'pop': pop},
                                               'connList': [[i, i] for i in range(n)], 'synMech': 'glut',
                                               'weight': weight, 'delay': cfg.ctx_delay,
                                               'sec': 'soma', 'loc': 0.5}
        first += n
    if par:
        own = np.arange(parallel.rank(), nSTN, parallel.nhost())
        delivered, gStats = parallel.gather_cells(own, delivered[own]), parallel.gather_cells(own, gStats[own])
        if parallel.rank() != 0:  # the log below is written by rank 0 only
            CTX_SIGNALS.clear()
            return
    CTX_SIGNALS['ctx_unitary_nS'] = np.array([params.conductance_nS], dtype=np.float64)  # per arrival, after C2 (log)
    CTX_SIGNALS['ctx_delivered_hz_cell'] = (delivered / (cfg.duration / 1000)).astype(np.float32)
    if nCtxTrains:
        CTX_SIGNALS['ctx_g_mean_cell'], CTX_SIGNALS['ctx_g_sd_cell'] = gStats.T.astype(np.float32)
    CTX_SIGNALS['ctx_rate'] = ctxRate
    print(f"Cortical input (v{cfg.input_version}, {cfg.ctx_state}): {nArrivals} arrivals to {nSTN} STN cells "
          f"({rates.mean():.1f} /s per cell, {nAssemblies} assemblies)")
    if nCtxTrains:
        print(f"  {nCtxTrains} trains per cell at {params.conductance_nS} nS: {rates.mean() / nCtxTrains:.1f} Hz per train")
    if getattr(cfg, 'ctx_topo_variant', None) is not None:
        print(f"  topography variant {cfg.ctx_topo_variant}: rate scale {scale.min():.2f}-{scale.max():.2f}, conductance scale "
              f"{'uniform' if gScale is None else f'{gScale.min():.2f}-{gScale.max():.2f}'} (arrivals {rates.min():.0f}-{rates.max():.0f} /s)")
    elif cfg.ctx_topography is not None:
        print(f"  topography {cfg.ctx_topography}: rate scale {scale.min():.2f}-{scale.max():.2f} along the STN axis "
              f"(arrivals {rates.min():.0f}-{rates.max():.0f} /s; corr(axis, arrivals) = {np.corrcoef(axis, rates)[0, 1]:.2f})")



def shell_locs(cfg, nMain):
    """LFP soft-boundary shell (results/sweetspot; cfg.lfp_shell, off by default): cells continuing the STN cell band
    beyond both ends of the axis, axis -w..0 and 1..1+w (w = cfg.lfp_shell['width'], default 0.2), at the density of
    the end bins (0.3 x num/10 cells per 1/12 of axis, as generate_locs), x and y = centre + N(0, 0.05) without
    reflection, z uniform. Own RNG ([seeds['loc'], 77]), so the STN cells' positions are unchanged."""
    spec = cfg.lfp_shell
    w = float(spec.get('width', 0.2))
    perBin = 0.3 * nMain / 10
    nSide = int(round(perBin * w * 12))
    rng = np.random.default_rng([cfg.seeds['loc'], 77])
    locs = []
    for lo in (-w, 1.0):
        c = rng.uniform(lo, lo + w, nSide)
        x, y, z = c + rng.normal(0, 0.05, nSide), c + rng.normal(0, 0.05, nSide), rng.uniform(0, 1, nSide)
        locs += [{'xnorm': float(a), 'ynorm': float(b), 'znorm': float(d)} for a, b, d in zip(x, y, z)]
    return locs


def add_lfp_shell(netParams, cfg, nMain):
    """Adds the shell population 'SHELL_pop' (PV- STN cells; shell_locs) with its own cortical input: the same
    cortical model and state as the STN cells (F3b trains, unitary conductance, rate x ctx_rate_scale, sites per
    cfg.ctx_placement), uniform rate, no T3b motor beta, seed ctx_seed + 1000, so the STN cells' arrivals are
    unchanged. GPeFeedback uses STN_POPS only; the shell's tonic, beta-free GPe input is add_shell_gpe (init.py). STN -> shell excitation by the STN-STN distance rule
    if cfg.lfp_shell['stn_input'] (default True); no shell -> STN connection, so the STN network's activity is
    unchanged. Call after add_cortical_input and the STN-STN rules (shell gids come after every STN and Ctx gid)."""
    locs = shell_locs(cfg, nMain)
    n = len(locs)
    netParams.popParams['SHELL_pop'] = {'cellType': 'PVN_cell', 'cellsList': locs}
    ctxModel, _ = input_models(cfg)
    params = dataclasses.replace(ctxModel.STATES[cfg.ctx_state], **cfg.ctx_overrides)
    nCtxTrains = getattr(cfg, 'ctx_n_trains', None)
    if nCtxTrains:
        params = dataclasses.replace(params, conductance_nS=float(cfg.ctx_unitary_nS),
                                     rate_hz=params.rate_hz * float(getattr(cfg, 'ctx_rate_scale', 1.0)))
    seed = cfg.ctx_seed + 1000
    nAssemblies = max(1, math.ceil(n / cfg.ctx_cells_per_assembly))
    time_s, neuron_id, _ = ctxModel.generate_arrivals(n_neurons=n, duration_s=cfg.duration / 1000, dt_s=cfg.ctx_dt,
                                                      params=params, n_assemblies=nAssemblies, seed=seed)
    time_ms = time_s * 1000
    weight = params.conductance_nS * 1e-3
    ctxPlace = getattr(cfg, 'ctx_placement', None)
    if ctxPlace:
        info = section_info(None)
        placeRng = np.random.default_rng([seed, 2])
        bySite = {}
        for i in range(n):
            tt = time_ms[neuron_id == i]
            if nCtxTrains:
                trainSites = np.array(synapse_sites(info, ctxPlace, int(nCtxTrains), placeRng, kind='ctx'))
                sites = trainSites[np.random.default_rng([seed, 3, i]).integers(int(nCtxTrains), size=len(tt))]
            else:
                sites = np.array(synapse_sites(info, ctxPlace, len(tt), placeRng, kind='ctx'))
            for st in np.unique(sites):
                bySite.setdefault(st, [[] for _ in range(n)])[i] = separate_coincident(tt[sites == st]).tolist()
        for st, spk in sorted(bySite.items()):
            netParams.popParams[f'CtxShell_{st}'] = {'cellModel': 'VecStim', 'numCells': n, 'spkTimes': spk}
            netParams.connParams[f'CtxShell->SHELL_{st}'] = {'preConds': {'pop': f'CtxShell_{st}'}, 'postConds': {'pop': 'SHELL_pop'},
                                                            'connList': [[i, i] for i in range(n)], 'synMech': 'glut',
                                                            'weight': weight, 'delay': cfg.ctx_delay, 'sec': st, 'loc': 0.5}
    else:
        spk = [separate_coincident(time_ms[neuron_id == i]).tolist() for i in range(n)]
        netParams.popParams['CtxShell'] = {'cellModel': 'VecStim', 'numCells': n, 'spkTimes': spk}
        netParams.connParams['CtxShell->SHELL'] = {'preConds': {'pop': 'CtxShell'}, 'postConds': {'pop': 'SHELL_pop'},
                                                  'connList': [[i, i] for i in range(n)], 'synMech': 'glut',
                                                  'weight': weight, 'delay': cfg.ctx_delay, 'sec': 'soma', 'loc': 0.5}
    ax = np.array([(l['xnorm'] + l['ynorm']) / 2 for l in locs])
    print(f"LFP shell: {n} PV- cells at axis {ax.min():.2f}..{ax[ax < 0.5].max():.2f} and {ax[ax > 0.5].min():.2f}.."
          f"{ax.max():.2f}; cortical input {len(time_ms) / n / (cfg.duration / 1000):.0f} /s per cell (seed {seed}), "
          f"tonic healthy GPe (add_shell_gpe), STN -> shell input {'on' if cfg.lfp_shell.get('stn_input', True) else 'off'}")
    return n


def add_shell_gpe(sim, cfg, synMech):
    """Tonic, beta-free GPe input to the LFP shell (cfg.lfp_shell): each shell cell gets cfg.gpe_n_trains independent
    Poisson trains at the HEALTHY open-loop GPe rate (gpe_openloop.STATES['healthy'], 33.7 Hz) onto Exp2SynD synapses
    with the STN cells' unitary conductance (cfg.gpe_unitary_nS x healthy synapse_scale), depression (cfg.gpe_std,
    R0 = Poisson steady state) and sites (cfg.gpe_placement); the same in PD and healthy runs (the shell stays healthy
    tissue). NetStims seeded per (cell, train) with Random123 (gpe_seed + 5000). Called in init.py after sim.create."""
    if 'SHELL_pop' not in sim.net.pops:
        return
    st = gpe_openloop.STATES['healthy']
    rate, nT = float(st['rate_hz']), int(cfg.gpe_n_trains)
    std = getattr(cfg, 'gpe_std', None) or {}
    U, tauRec = float(std.get('U', 0.0)), float(std.get('tau_rec_ms', 1e9))
    R0 = 1.0 / (1.0 + U * rate * tauRec / 1000.0) if U > 0 else 1.0
    kin = {'e': synMech['e'], 'tau1': synMech['tau1'], 'tau2': synMech['tau2'], **(getattr(cfg, 'gpe_kinetics', None) or {})}
    w = float(cfg.gpe_unitary_nS) * float(st.get('synapse_scale', 1.0)) * 1e-3
    placeRng = np.random.default_rng(cfg.gpe_seed + 5000)
    cells = {c.gid: c for c in sim.net.cells}
    keep = []
    for gid in sim.net.pops['SHELL_pop'].cellGids:
        cell = cells[gid]
        synBySec = {}
        for k, sec in enumerate(synapse_sites(cell, cfg.gpe_placement, nT, placeRng, kind='gpe')):
            if sec not in synBySec:
                syn = h.Exp2SynD(cell.secs[sec]['hObj'](0.5))
                syn.e, syn.tau1, syn.tau2 = kin['e'], kin['tau1'], kin['tau2']
                syn.U, syn.tau_rec, syn.R0 = U, tauRec, R0
                synBySec[sec] = syn
                keep.append(syn)
            ns = h.NetStim()
            ns.interval, ns.number, ns.start, ns.noise = 1000.0 / rate, 1e9, 0.0, 1.0
            ns.noiseFromRandom123(gid, k, cfg.gpe_seed + 5000)
            nc = h.NetCon(ns, synBySec[sec])
            nc.weight[0], nc.delay = w, 1.0
            keep += [ns, nc]
    sim._shellGpe = keep
    print(f"LFP shell GPe: {len(sim.net.pops['SHELL_pop'].cellGids)} cells x {nT} healthy Poisson trains at {rate} Hz, "
          f"{w * 1e3:.2f} nS, R0 {R0:.4f} (no beta)")

# ------------------------------------------------ GPe ------------------------------------------------
def gabaScale0(cfg, cellType):
    # per-type GPe->STN factor used for the coverage normalization's population mean (cfg.gpe_gaba_scale)
    return cfg.gpe_gaba_scale.get('PVP' if cellType == 'PVP_cell' else 'PVN', 1.0)


class GPeFeedback:
    def __init__(self, sim, cfg, synMech):
        self.sim = sim
        self.dt = cfg.gpe_dt * 1000 # ms
        tab = stn_table(sim)
        gids = tab['gids']
        self.local = slice(None)  # this rank's cells (columns of the generator's trains x cells arrays); serial: all
        self.stepSeconds = 0.0
        self.stnIndex = {gid: i for i, gid in enumerate(gids)}
        # arrivals for a step are computed from the previous step's spikes, which adds one step to the feedback delay
        _, gpeModel = input_models(cfg)
        stateParams = {**(gpeModel.STATES[cfg.gpe_state] if hasattr(gpeModel, 'STATES') else {}), **cfg.gpe_params}
        if cfg.input_version == 4:  # configuration F2 switches (defaults = configuration F)
            stateParams.setdefault('n_trains', getattr(cfg, 'gpe_n_trains', None))
            stateParams.setdefault('duty', getattr(cfg, 'gpe_duty', 'episodes'))
        elif getattr(cfg, 'gpe_n_trains', None) is not None or getattr(cfg, 'gpe_duty', 'episodes') != 'episodes':
            raise ValueError('cfg.gpe_n_trains / cfg.gpe_duty need the open-loop GPe (cfg.input_version 4)')
        synapseScale = stateParams.get('synapse_scale', 1.0) # GPe->STN conductance multiplier of the state (v3)
        cellsByGid = {cell.gid: cell for cell in sim.net.cells}
        if cfg.input_version >= 3:
            stateParams['stn_axis'] = list(tab['axis'])
        # data-derived PD drive topography (cfg.pd_drive, off by default; results/drive_topography): the PD CHANGE of
        # the GPe->STN synapse scale and/or of the pallidal beta depth is distributed along the axis by s(x)
        driveS = None
        drv = getattr(cfg, 'pd_drive', None)
        if drv and cfg.gpe_state == 'parkinsonian':
            from stn_drive_topography import drive_scaling
            hooks = drv['hooks']
            if hooks not in ('both', 'gpe', 'beta'):
                raise ValueError(f"cfg.pd_drive['hooks'] must be 'both', 'gpe' or 'beta', not {hooks!r}")
            axisAll = np.array(stateParams['stn_axis'])
            s = drive_scaling(axisAll, **drv['drive'])
            s = s / s.mean()  # renormalize over the realised cell positions
            if abs(s.mean() - 1) >= 1e-6:
                raise RuntimeError(f'pd_drive: mean s over cells = {s.mean()}, not 1')
            if hooks in ('both', 'gpe'):
                driveS = s
            shaped = hooks in ('both', 'beta')
            stateParams['beta_depth_shape'] = (lambda c: drive_scaling(np.asarray(c), **drv['drive'])) if shaped else \
                (lambda c: np.ones(len(c)))
            stateParams['beta_depth_mean'] = drv['depth_mean']
            stateParams['beta_depth_base'] = drv.get('depth_base', 0.1)
            CELL_SCALES['pd_drive_s'] = s.astype(np.float32)
        self.generator = gpeModel.GPeInputGenerator(n_stn=len(gids), dt_s=cfg.gpe_dt,
                                                    feedback_delay_s=max(0.0, cfg.gpe_feedback_delay - cfg.gpe_dt),
                                                    seed=cfg.gpe_seed, **stateParams)
        if 'pd_drive_s' in CELL_SCALES and getattr(cfg, 'pd_drive', None) and cfg.gpe_state == 'parkinsonian':
            CELL_SCALES['gpe_beta_depth'] = np.asarray(self.generator.beta_depth, dtype=np.float32)
            CELL_SCALES['gpe_synapse_scale'] = (np.full(len(gids), synapseScale) if driveS is None
                                                else 1.0 + (synapseScale - 1.0) * driveS).astype(np.float32)
        self.rng = np.random.default_rng(cfg.gpe_seed)
        if hasattr(self.generator, 'locked'):  # open-loop GPe (input_version 4): locked GP-TI trains per STN cell (log)
            lk = np.zeros(len(gids))
            for tg, lm in zip(self.generator.targets_by_gpe_group, self.generator.locked):
                np.add.at(lk, tg[lm], 1)
            CELL_SCALES['gpe_locked_trains_cell'] = lk.astype(np.float32)

        # GPe->STN coverage / resolution fixes (results/edge_artefacts; off by default). Per-arrival weight factor f_i:
        #  cfg.gpe_coverage_norm (F2): f_i proportional to 1 / (number of GPe groups cell i receives), so every cell gets
        #    the same total GPe weight up to its type factor; the population-mean total weight is kept;
        #  cfg.gpe_drive_ref (F3, e.g. {'n_groups': 12}): the population-mean total weight is set to that of the reference
        #    group layout ((g + 0.5)/n_ref, same sigma) in expectation at the realised positions: x E_ref / E_actual,
        #    E = mean over cells of the sum over groups of the Gaussian affinity (the expected number of groups per cell).
        nGroups = np.asarray(self.generator.inputs_per_stn, dtype=float)
        axisAll = np.asarray(stateParams['stn_axis'], dtype=float) if 'stn_axis' in stateParams else None
        baseW = np.array([gabaScale0(cfg, t) for t in tab['cellType']])  # type factor (for the mean)
        # F2 (gpe_openloop n_trains): the population-mean total weight is that of the reference (configuration F) layout,
        # so with the coverage normalisation each cell's total GPe weight is unchanged and the unitary weight x n_F / n
        nRefTrains = np.asarray(getattr(self.generator, 'reference_inputs_per_stn', nGroups), dtype=float)
        targetTotal = (nRefTrains * baseW).mean()
        ref = getattr(cfg, 'gpe_drive_ref', None)
        if (ref or getattr(cfg, 'gpe_coverage_norm', False)) and getattr(cfg, 'gpe_gscale', None):
            raise ValueError('cfg.gpe_coverage_norm / gpe_drive_ref are defined with cfg.gpe_gaba_scale, not cfg.gpe_gscale')
        if ref:
            sig = stateParams.get('topo_sigma', 0.10)
            aff = lambda homes: np.exp(-(axisAll[None, :] - np.asarray(homes)[:, None]) ** 2 / (2 * sig ** 2)).sum(0).mean()
            nRef = ref['n_groups']
            targetTotal *= aff((np.arange(nRef) + 0.5) / nRef) / aff(self.generator.group_center)
        if getattr(cfg, 'gpe_coverage_norm', False):
            covF = targetTotal / (nGroups * baseW.mean())
        else:
            covF = np.full(len(gids), targetTotal / (nGroups * baseW).mean())
        if not ref and not getattr(cfg, 'gpe_coverage_norm', False):
            covF = None  # configuration D: weights untouched (bit-identical)
        else:
            got = (nGroups * baseW * covF).mean()
            if abs(got / targetTotal - 1) > 1e-9:
                raise RuntimeError(f'GPe coverage factor: population-mean total weight {got} != {targetTotal}')
            CELL_SCALES['gpe_coverage_factor'] = covF.astype(np.float32)
        CELL_SCALES['gpe_groups_cell'] = nGroups.astype(np.float32)

        # GABA synapses: on all dendritic sections for PV+ cells, on the soma for PV- cells (as in the previous GPe->STN rules);
        # each arrival goes to one randomly chosen synapse of the target cell
        synMech = {**synMech, **cfg.gpe_syn} # cfg.gpe_syn overrides the GABA synapse ('e', 'tau1', 'tau2')
        # per-type GPe->STN conductance factor (GABA:glutamate balance per cell type), cfg.gpe_gaba_scale
        gabaScale = {'PVP_cell': cfg.gpe_gaba_scale.get('PVP', 1.0), 'PVN_cell': cfg.gpe_gaba_scale.get('PVN', 1.0)}
        # optional per-cell GPe->STN conductance profile (cfg.gpe_gscale, off by default); replaces gpe_gaba_scale
        cellScale = None
        if getattr(cfg, 'gpe_gscale', None):
            axisAll = np.array([axis_position(cellsByGid[gid].tags) for gid in gids])
            isPVP = np.array([cellsByGid[gid].tags['cellType'] == 'PVP_cell' for gid in gids])
            cellScale = gpe_cell_scale(axisAll, isPVP, cfg.gpe_gscale)
            CELL_SCALES['gpe_gscale'] = cellScale.astype(np.float32)
        self.syns, self.netcons = [], []
        wCell = []
        # F3 (cfg.gpe_per_train, off by default): one NetCon per (GP train, STN cell) connection onto an Exp2SynD synapse
        # (mod/Exp2SynD.mod), so each connection can depress on its own (cfg.gpe_std) and sit at its own site
        # (cfg.gpe_placement). Strength: cfg.gpe_unitary_nS (data unitary peak conductance x the state's synapse scale;
        # no per-type factor) or, if None, the per-arrival weight of the default path below (current totals).
        self.perTrain = bool(getattr(cfg, 'gpe_per_train', False))
        if self.perTrain:
            if getattr(self.generator, 'n_trains_per_cell', None) is None:
                raise ValueError('cfg.gpe_per_train needs the open-loop GPe with cfg.gpe_n_trains')
            if driveS is not None or cellScale is not None:
                raise ValueError('cfg.gpe_per_train is not defined with cfg.pd_drive or cfg.gpe_gscale')
            nT = int(self.generator.n_trains_per_cell)
            std = getattr(cfg, 'gpe_std', None) or {}
            U, tauRec = float(std.get('U', 0.0)), float(std.get('tau_rec_ms', 1e9))
            # G3 (results/pd_direction; cfg.gpe_release_scale, default 1.0 = off): release probability x f (loss of
            # presynaptic D2 inhibition, Baufreton & Bevan 2008). The rested event amplitude is proportional to release
            # probability, so the unitary (rested) conductance is scaled by f too; set in PD conditions only
            relS = float(getattr(cfg, 'gpe_release_scale', 1.0))
            if relS != 1.0:
                if U <= 0 or U * relS > 1:
                    raise ValueError(f'cfg.gpe_release_scale {relS} needs depression with U x scale <= 1 (U = {U})')
                U = U * relS
            rate = float(self.generator.open_rate_hz)
            R0 = 1.0 / (1.0 + U * rate * tauRec / 1000.0) if U > 0 else 1.0  # Poisson steady state at the train rate
            kin = {'e': synMech['e'], 'tau1': synMech['tau1'], 'tau2': synMech['tau2'], **(getattr(cfg, 'gpe_kinetics', None) or {})}
            unitary = getattr(cfg, 'gpe_unitary_nS', None)
            placement = getattr(cfg, 'gpe_placement', None)
            placeRng = np.random.default_rng(cfg.gpe_seed + 7919)
            CELL_SCALES['gpe_std_R0'] = np.full(len(gids), R0, dtype=np.float32)
            self.tcNetcons, siteLog = [], []
            owned = [k for k, gid in enumerate(gids) if gid in cellsByGid]
            if parallel.active():
                self.local = np.array(owned)
                siteInfo = section_info(cellsByGid[gids[owned[0]]].secs)  # same morphology in every cell
            for k, gid in enumerate(gids):
                cell = cellsByGid.get(gid)
                if unitary is None:
                    w = cfg.gpe_conductance_nS * synapseScale * gabaScale[tab['cellType'][k]] * 1e-3 * (1.0 if covF is None else covF[k])
                else:
                    w = float(unitary) * synapseScale * relS * 1e-3
                if parallel.active():  # sites are drawn for all cells (one shared stream); synapses only for own cells
                    sites = synapse_sites(siteInfo, placement, nT, placeRng, kind='gpe', cell_type=tab['cellType'][k])
                    if cell is None:
                        wCell.append(w * 1e3)
                        siteLog.append(np.mean([s == 'soma' for s in sites]))
                        continue
                else:
                    sites = synapse_sites(cell, placement, nT, placeRng, kind='gpe')
                synBySec, ncs = {}, []
                for sec in sites:
                    if sec not in synBySec:
                        syn = h.Exp2SynD(cell.secs[sec]['hObj'](0.5))
                        syn.e, syn.tau1, syn.tau2 = kin['e'], kin['tau1'], kin['tau2']
                        syn.U, syn.tau_rec, syn.R0 = U, tauRec, R0
                        synBySec[sec] = syn
                        self.syns.append(syn)
                    nc = h.NetCon(None, synBySec[sec])
                    nc.weight[0] = w
                    ncs.append(nc)
                self.tcNetcons.append(ncs)
                self.netcons.append(ncs)
                wCell.append(w * 1e3)
                siteLog.append(np.mean([s == 'soma' for s in sites]))
            CELL_SCALES['gpe_frac_somatic_trains'] = np.array(siteLog, dtype=np.float32)
            # shadow of the Exp2SynD depression state (same update as the mod file), to log the delivered peak
            # conductance per cell and step (sum of weight x R over the step's events, nS); read-out only
            self.stdU, self.stdTau = U, tauRec
            self.stdR = np.full((nT, len(owned)), R0)
            self.stdTlast = np.zeros((nT, len(owned)))
            self.cellW_nS = np.array(wCell, dtype=float)[self.local]
            self.deliveredW = []
        for k, gid in enumerate([] if self.perTrain else gids):
            cell = cellsByGid[gid]
            secNames = [s for s in cell.secs if s != 'soma'] if cell.tags['cellType'] == 'PVP_cell' else ['soma']
            ncs = []
            for secName in secNames:
                syn = h.Exp2Syn(cell.secs[secName]['hObj'](0.5))
                syn.e, syn.tau1, syn.tau2 = synMech['e'], synMech['tau1'], synMech['tau2']
                nc = h.NetCon(None, syn)
                g = gabaScale[cell.tags['cellType']] if cellScale is None else cellScale[k]
                sc = synapseScale if driveS is None else 1.0 + (synapseScale - 1.0) * driveS[k]  # change scaled, not total
                nc.weight[0] = cfg.gpe_conductance_nS * sc * g * 1e-3 * (1.0 if covF is None else covF[k])
                self.syns.append(syn)
                ncs.append(nc)
            self.netcons.append(ncs)
            wCell.append(ncs[0].weight[0] * 1e3)
        CELL_SCALES['gpe_weight_cell_nS'] = np.array(wCell, dtype=np.float32)  # per-arrival weight of each cell (log)

        # optional time-varying factor on the GPe baseline (target) rate per group (held-out validation hook,
        # off by default: cfg.gpe_rate_mod = None); the STN->GPe feedback stays in the loop
        self.rateMod = getattr(cfg, 'gpe_rate_mod', None)
        self.baseline = np.array(self.generator.gpe_baseline_hz, dtype=float)
        self.betaPhase, self.inBurst = [], []

        self.nSpikesRead = 0
        self.rates, self.arrivalSteps = [], []  # arrivalSteps: (t ms, STN index of each arrival); rank 0 only with MPI

    @property
    def arrivalTimes(self):  # ms, one per arrival
        return np.repeat([t for t, _ in self.arrivalSteps], [len(a) for _, a in self.arrivalSteps])

    @property
    def arrivalCells(self):  # STN index, one per arrival
        return np.concatenate([a for _, a in self.arrivalSteps])

    def arrivals_per_cell(self, t0):
        n = np.zeros(len(self.stnIndex), dtype=int)
        for t, a in self.arrivalSteps:
            if t >= t0:
                n += np.bincount(a, minlength=len(n))
        return n

    def step(self, t):
        start = time.perf_counter()
        self._step(t)
        self.stepSeconds += time.perf_counter() - start

    def _step(self, t):
        # STN spikes recorded since the last call (spike vectors are filled during the run)
        spkid = self.sim.simData['spkid']
        n = int(spkid.size())
        newGids = spkid.c(self.nSpikesRead, n - 1).to_python() if n > self.nSpikesRead else []
        newIds = [self.stnIndex[int(g)] for g in newGids if int(g) in self.stnIndex]
        if parallel.active():
            newIds = []  # open-loop GPe: the generator does not use them (checked in parallel.check_supported)
        self.nSpikesRead = n

        if self.rateMod is not None:
            self.generator.gpe_baseline_hz = self.baseline * input_modulation.gpe_factor(self.rateMod, t / 1000, self.generator.n_groups)
        arrivals = self.generator.step(newIds)
        if hasattr(self.generator, 'beta_hz') and hasattr(self.generator, 'beta_phase'):
            # phase of the pallidal beta drive (common oscillator, before the per-group jitter) and burst flag
            tb = (self.generator.step_index - 1) * self.generator.dt_s
            self.betaPhase.append(float(np.mod(2 * np.pi * self.generator.beta_hz * tb + np.angle(np.exp(1j * self.generator.beta_phase).mean()), 2 * np.pi)))
            self.inBurst.append(bool(self.generator.in_burst))
        if self.perTrain:
            C = self.generator.last_counts_tc[:, self.local]
            dw = np.zeros(C.shape[1])
            for tr, c in zip(*np.nonzero(C)):
                nc = self.tcNetcons[c][tr]
                R = 1.0 - (1.0 - self.stdR[tr, c]) * np.exp(-(t - self.stdTlast[tr, c]) / self.stdTau)
                for _ in range(int(C[tr, c])):
                    nc.event(t)
                    dw[c] += self.cellW_nS[c] * R
                    R *= (1.0 - self.stdU)
                self.stdR[tr, c], self.stdTlast[tr, c] = R, t
            self.deliveredW.append(dw.astype(np.float32))
        else:
            for i in arrivals:
                ncs = self.netcons[i]
                ncs[self.rng.integers(len(ncs))].event(t)
        # emitted rate (includes the v2 beta modulation; equals rate_hz in v1)
        self.rates.append(getattr(self.generator, 'emitted_rate_hz', self.generator.rate_hz).tolist())
        if parallel.rank() == 0:
            self.arrivalSteps.append((t, np.asarray(arrivals, dtype=np.int32)))

    def run(self):
        # like sim.runSimWithIntervalFunc, but also steps the GPe model at t = 0
        from netpyne.sim.run import prepareSimWithIntervalFunc, runForInterval, postRun
        stopTime, _ = prepareSimWithIntervalFunc()
        self.step(h.t)
        while round(h.t) < stopTime:
            runForInterval(self.dt, self.step)
        postRun(stopTime)

    def gather(self):
        # MPI runs: delivered conductance of every rank's cells to rank 0, as (steps, all cells)
        W = parallel.gather_cells(self.local, np.array(self.deliveredW).T)
        self.deliveredW = None if W is None else np.ascontiguousarray(W.T)  # memory layout as in serial runs (same sums)

    def save(self):
        # call after sim.gatherData(); stored in the saved simulation data
        if MOTOR_BETA_SCHEDULE and MOTOR_BETA_SCHEDULE.get('own_clock'):
            print('T3b phase check: skipped (cortical beta on its own clock, cfg.ctx_motor_beta clock)')
        elif MOTOR_BETA_SCHEDULE:  # T3b: the cortical motor beta must have used the live GPe episodes and phases
            live = [tuple(e) for e in self.generator.episodes]
            pred = [tuple(e) for e in MOTOR_BETA_SCHEDULE['episodes']][:len(live)]
            ok = live == pred
            CTX_SIGNALS['ctx_motor_beta_phase_check'] = np.array([1 if ok else 0])
            print(f"T3b phase check: {'OK' if ok else 'MISMATCH'} ({len(live)} GPe episodes)")
        self.sim.allSimData['GPe_rate_hz'] = self.rates # one row (GPe groups) per step of cfg.gpe_dt, from t = 0
        if self.sim.cfg.savePickle or self.sim.cfg.saveJson:  # only ever read from the saved simulation data
            self.sim.allSimData['GPe_arrival_t'] = self.arrivalTimes.tolist() # ms
            self.sim.allSimData['GPe_arrival_stn'] = self.arrivalCells.tolist() # STN index (PV+ first, then PV-)
        if getattr(self, 'perTrain', False):
            # F3: delivered GPe peak conductance per step and cell after depression (nS; rows = steps from t = 0)
            W = np.array(self.deliveredW)
            self.sim.allSimData['GPe_delivered_w_mean_nS_per_step'] = W.mean(axis=0).tolist()
            self.sim.allSimData['GPe_delivered_w_total_nS'] = W.sum(axis=1).tolist()

    def plot(self, fileName):
        import matplotlib.pyplot as plt
        rates = np.array(self.rates)
        t = np.arange(len(rates)) * self.dt
        fig, ax = plt.subplots(figsize=(8, 3))
        ax.plot(t, rates, lw=0.8)
        ax.set_xlabel('Time (ms)')
        ax.set_ylabel('GPe group rate (Hz)')
        ax.set_title(f'GPe groups ({rates.shape[1]}), {sum(len(a) for _, a in self.arrivalSteps)} arrivals to STN', fontsize=9)
        fig.tight_layout()
        fig.savefig(fileName, dpi=110)
        plt.close(fig)
