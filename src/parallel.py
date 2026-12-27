"""MPI runs of the network (off by default; results/scaleup_5400).

    mpiexec -n 32 python src/init.py -mpi simConfig=<cfg_run.py> netParams=src/netParams.py

Rule: the network and every random number are functions of the seeds and of the cell index (gid) only, never of the rank.
  STN cells       gid order PV+ then PV-, round robin over ranks (NetPyNE): cell i lives on rank i % nhost.
  STN-STN wiring  NetPyNE's own Random123 stream (seeded by the pre / post gid lists and seeds['conn']), read row by row
                  with numpy. NetPyNE itself builds two Python dicts of all N^2 pairs on EVERY rank (several GB each at
                  5400 cells). The drawn connections are the same.
  cortex          arrivals are generated once, on rank 0, and each rank receives its own cells' arrivals; the VecStims are
                  made next to their target cell without a gid (stn_inputs.create_direct_cortex), so the ~1600 arrivals/s
                  per cell are neither sent between ranks nor recorded.
  GPe             the open-loop generator is run with the same seed for all cells on every rank; each rank delivers only
                  its own cells' events.
Supported: input_version 4 (open-loop GPe, no feedback) with cfg.gpe_per_train and cfg.ctx_n_trains (configuration F3b).
Anything else raises (check_supported) rather than running a different model.
"""
import json
import math
import resource
import sys
import time

import numpy as np

REQUESTED = '-mpi' in sys.argv
_T0 = time.time()
TIMES = {}
SOLVER = {}  # this rank's solver / spike-exchange wait time (s)
_PC = None


def init():
    """Start MPI if '-mpi' is on the command line. Call before NEURON is used. An exception on any rank aborts the job
    (otherwise the other ranks would wait forever and use up the wall time)."""
    if not REQUESTED:
        return
    from mpi4py import MPI
    from neuron import h
    h.nrnmpi_init()
    if int(h.ParallelContext().nhost()) != MPI.COMM_WORLD.Get_size():
        raise RuntimeError('NEURON did not join the MPI job (nhost != MPI size)')
    hook = sys.excepthook

    def abort(*exc):
        hook(*exc)
        sys.stderr.flush()
        MPI.COMM_WORLD.Abort(1)
    sys.excepthook = abort
    if rank() != 0:
        sys.stdout = open('/dev/null', 'w')


def _pc():
    global _PC
    if _PC is None:
        from neuron import h
        _PC = h.ParallelContext()
    return _PC


def active():
    """True in an MPI run, with any number of ranks (so -n 1 tests the same code path)."""
    return REQUESTED


def rank():
    return int(_pc().id()) if REQUESTED else 0


def nhost():
    return int(_pc().nhost()) if REQUESTED else 1


def gather(obj):
    """List of every rank's obj on rank 0, None elsewhere."""
    return _pc().py_gather(obj, 0) if nhost() > 1 else [obj]


def allgather(obj):
    return _pc().py_allgather(obj) if nhost() > 1 else [obj]


def is_local(i):
    return i % nhost() == rank()


def gather_cells(local, values):
    """Per-cell values (first axis = local cells, in the order of the index array `local`) -> full array on rank 0."""
    parts = gather((np.asarray(local), np.asarray(values)))
    if parts is None:
        return None
    out = np.empty((sum(len(ix) for ix, _ in parts),) + parts[0][1].shape[1:], dtype=parts[0][1].dtype)
    for ix, v in parts:
        out[ix] = v
    return out


def scatter_arrivals(times, ids, n):
    """Rank 0's arrivals (times, cell index) -> each rank's own cells' arrivals, order kept (point to point, no pickling
    of the whole set)."""
    if nhost() == 1:
        return times, ids
    from mpi4py import MPI
    comm = MPI.COMM_WORLD
    if rank() == 0:
        owner = ids % nhost()
        for r in range(1, nhost()):
            sel = owner == r
            comm.send(int(sel.sum()), dest=r, tag=1)
            comm.Send(times[sel].astype(np.float64), dest=r, tag=2)
            comm.Send(ids[sel].astype(np.int32), dest=r, tag=3)
        sel = owner == 0
        return times[sel], ids[sel]
    k = comm.recv(source=0, tag=1)
    t, i = np.empty(k, np.float64), np.empty(k, np.int32)
    comm.Recv(t, source=0, tag=2)
    comm.Recv(i, source=0, tag=3)
    return t, i


def check_supported(cfg):
    if not active():
        return
    bad = []
    if cfg.input_version != 4:
        bad.append('input_version != 4')
    if not getattr(cfg, 'gpe_per_train', False):
        bad.append('gpe_per_train off')
    if not getattr(cfg, 'ctx_n_trains', None):
        bad.append('ctx_n_trains unset')
    if (getattr(cfg, 'gpe_params', None) or {}).get('fb_gain') or getattr(cfg, 'gpe_rate_mod', None):
        bad.append('STN -> GPe feedback or gpe_rate_mod')
    if getattr(cfg, 'lfp_shell', None):
        bad.append('lfp_shell')
    if getattr(cfg, 'katp_dist', None):
        bad.append('katp_dist')
    if cfg.savePickle or cfg.analysis:
        bad.append('savePickle / NetPyNE analysis plots')
    if bad:
        raise NotImplementedError('not supported with -mpi: ' + ', '.join(bad))
    cfg.recordTraces, cfg.recordStim, cfg.recordCells = {}, False, []  # single-cell traces are not saved by sweep runs


# ------------------------------------------------ STN-STN wiring ------------------------------------------------
def install_wiring():
    """Replace NetPyNE's probabilistic rule by a vectorised version drawing the same connections (see the header)."""
    from netpyne import sim
    from netpyne.network.network import Network
    strToFunc = Network._connStrToFunc

    def _connStrToFunc(self, pre, post, connParam):
        p = connParam.get('probability')
        if isinstance(p, str):  # evaluated in probConn below, not for all pairs here
            del connParam['probability']
        strToFunc(self, pre, post, connParam)
        if isinstance(p, str):
            connParam['probability'] = p

    def probConn(self, pre, post, connParam):
        expr = connParam['probability']
        env = {'probLengthConst': self.params.probLengthConst}
        code = compile(expr, 'probability', 'eval') if isinstance(expr, str) else None
        if code is not None and not set(code.co_names) <= {'exp', 'dist_3D', 'probLengthConst'}:
            raise NotImplementedError(f'probability rule {expr!r} with -mpi')
        preG, postG = sorted(pre), sorted(post)
        self.rand.Random123(sim.hashList(preG), sim.hashList(postG), sim.cfg.seeds['conn'])  # as generateRandsPrePost
        self.rand.uniform(0, 1)
        row = sim.h.Vector(len(postG))
        loc = np.array([k for k, g in enumerate(postG) if g in self.gid2lid], dtype=int)
        xyz = lambda tags, gids: np.array([[tags[g][c] for c in 'xyz'] for g in gids], dtype=float).reshape(-1, 3)
        P, Q = xyz(pre, preG), xyz(post, [postG[k] for k in loc])
        hits = []
        for i, g in enumerate(preG):
            row.setrand(self.rand)  # the stream is read in full on every rank
            r = row.as_numpy()[loc]
            if code is None:
                p = np.full(len(loc), float(expr))
            else:
                D = np.sqrt((P[i, 0] - Q[:, 0]) ** 2 + (P[i, 1] - Q[:, 1]) ** 2 + (P[i, 2] - Q[:, 2]) ** 2)
                p = eval(code, {'exp': np.exp, 'dist_3D': D, **env})
                for k in np.flatnonzero(np.abs(p - r) < 1e-12):  # rounding of the vector exp cannot decide a connection
                    p[k] = eval(code, {'exp': math.exp, 'dist_3D': float(D[k]), **env})
            hits += [(int(loc[k]), i) for k in np.flatnonzero(p >= r)]
        for k, i in sorted(hits):  # by postsynaptic, then presynaptic cell, as NetPyNE in a serial run
            self._addCellConn(connParam, preG[i], postG[k], pre)

    Network._connStrToFunc = _connStrToFunc
    Network.probConn = probConn


# ------------------------------------------------ results ------------------------------------------------
def gather_data(sim):
    """Spikes and LFP to rank 0 (sim.allSimData), instead of sim.gatherData, which also gathers every cell object."""
    parts = gather((np.array(sim.simData['spkt']), np.array(sim.simData['spkid'])))
    lfp = gather(np.asarray(sim.simData['LFP'])) if getattr(sim.cfg, 'recordLFP', None) else None
    sim.allSimData = {}
    if rank() == 0:
        t, g = (np.concatenate([p[k] for p in parts]) for k in (0, 1))
        o = np.lexsort((g, t))
        sim.allSimData.update(spkt=t[o], spkid=g[o])
        if lfp is not None:
            sim.allSimData['LFP'] = np.sum(lfp, axis=0)


def mark(name):
    """Wall time (s since start) at which a phase ended."""
    TIMES[name] = time.time() - _T0


def read_solver_times(pc):
    """Call right after the run: NEURON resets these counters whenever a ParallelContext is created."""
    SOLVER.update(step_s=pc.step_time(), wait_s=pc.wait_time())


def save_timing(cfg, extra=None):
    """<filename>_timing.json: phase end times (rank 0), memory and solver / wait time over ranks."""
    own = dict(maxrss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, **SOLVER, **(extra or {}))
    every = gather(own)
    if every is None:
        return
    prev, phases = 0.0, {}
    for k, v in TIMES.items():
        phases[k], prev = v - prev, v
    out = dict(nhost=nhost(), duration_ms=cfg.duration, pop_order=cfg.pop_order, phases_s=phases, total_s=prev,
               wall_per_sim_s=phases.get('run', float('nan')) / (cfg.duration / 1000),
               ranks={k: dict(min=float(np.min(v)), mean=float(np.mean(v)), max=float(np.max(v)))
                      for k in own for v in [[r[k] for r in every]]})
    with open(f'{cfg.filename}_timing.json', 'w') as fh:
        json.dump(out, fh, indent=1)
    print('Timing:', json.dumps(out))
