import sys

try:
    import parallel
except ImportError:
    import src.parallel as parallel
parallel.init()  # MPI if '-mpi' is on the command line (src/parallel.py); otherwise nothing
from netpyne import sim

# TODO: can't avoid this hack?
isBatchRun = sys.argv[0][-5:] == 'nrniv'

if not isBatchRun:
    from tools import set_conductances, set_ion_styles, apply_CSF_Beurrier, apply_CSF_Bevan # for regular run
    from stn_inputs import GPeFeedback
    from network_metrics import save_metrics
else:
    from src.tools import set_conductances, set_ion_styles, apply_CSF_Beurrier, apply_CSF_Bevan # for batch run
    from src.stn_inputs import GPeFeedback
    from src.network_metrics import save_metrics

cfg, netParams = sim.readCmdLineArgs(simConfigDefault='src/cfg.py', netParamsDefault='src/netParams.py')

try:
    from configs import check as check_config
except ImportError:
    from src.configs import check as check_config
check_config(cfg)  # cfg must match its named configuration (src/configs.py)
if getattr(cfg, 'recordLFP', None):  # NetPyNE 1.1.1 LFP under NEURON 9 (src/lfp_compat.py)
    try:
        import lfp_compat
    except ImportError:
        import src.lfp_compat as lfp_compat
    lfp_compat.install()

if parallel.active():
    parallel.check_supported(cfg)
    parallel.install_wiring()
parallel.mark('params_and_cortex')

sim.create(netParams, cfg)
parallel.mark('create_and_connect')

for cell in sim.net.cells:
    if cell.tags.get('cellType') in ['PVP_cell', 'PVN_cell']:
        set_conductances(cell, cfg)
# per-cell K_ATP densities (cfg.katp_dist, off by default; results/pd_state_E)
try:
    from tools import katp_cell_densities, katp_state_factor
    import stn_inputs as _si
except ImportError:
    from src.tools import katp_cell_densities, katp_state_factor
    import src.stn_inputs as _si
if getattr(cfg, 'katp_dist', None) and katp_state_factor(cfg) > 0:
    import numpy as _np
    _logged = []
    for _pop, _typ in (('PVP_pop', 'PVP'), ('PVN_pop', 'PVN')):
        _gids = list(sim.net.pops[_pop].cellGids)
        _g = katp_cell_densities(cfg, _typ, len(_gids))
        _cells = {c.gid: c for c in sim.net.cells}
        for _gid, _gb in zip(_gids, _g):
            for _sec in _cells[_gid].secs.values():
                for _seg in _sec['hObj']:
                    _seg.gbar_katp_stn = float(_gb)
        _logged.append(_g)
    _si.CELL_SCALES['katp_gbar_cell'] = _np.concatenate(_logged).astype(_np.float64)
# STN-STN in-degree per cell (logged for the scale-up, cfg.stn_stn_ref_cells)
import numpy as _np2
_stnGids = set(_si.stn_table(sim)['gids'])  # not the LFP shell (cfg.lfp_shell)
_own = sorted((c for c in sim.net.cells if c.gid in _stnGids), key=lambda c: c.gid)
_inDeg = _np2.array([sum(1 for cn in c.conns if cn.get('preGid') in _stnGids) for c in _own], dtype=_np2.float32)
if parallel.active():
    _inDeg = _np2.concatenate([v for v in parallel.allgather(_inDeg)])[_np2.argsort(_np2.concatenate(parallel.allgather([c.gid for c in _own])))]
_si.CELL_SCALES['stn_in_degree'] = _inDeg
print(f'STN cells: {len(_inDeg)}; STN-STN in-degree mean {_inDeg.mean():.2f} (sd {_inDeg.std():.2f})')
set_ion_styles()
if getattr(cfg, 'lfp_shell', None):  # LFP soft-boundary shell: tonic healthy GPe input (stn_inputs.add_shell_gpe)
    _si.add_shell_gpe(sim, cfg, netParams.synMechParams['GABA'])

# apply_CSF_Beurrier()
apply_CSF_Bevan()

# GPe input: closed loop with the STN spikes, so the simulation is run in steps of cfg.gpe_dt (replaces sim.simulate())
if parallel.active():
    _si.create_direct_cortex(sim, cfg, netParams.synMechParams['glut'])
gpe = GPeFeedback(sim, cfg, netParams.synMechParams['GABA'])
parallel.mark('inputs')
gpe.run()
parallel.mark('run')
parallel.read_solver_times(sim.pc)
if not parallel.active():
    sim.gatherData()
    gpe.save()
    save_metrics(sim, cfg, gpe)
    gpe.plot(f'{sim.cfg.filename}_GPe_rates.png')
    sim.analyze()
else:
    parallel.gather_data(sim)
    gpe.gather()
    if parallel.rank() == 0:
        gpe.save()
        # with cfg.metrics_in_run = False only spikes and LFP are written here; the metrics are then computed on one core
        # (python src/network_metrics.py <run dir>) instead of with every rank waiting
        save_metrics(sim, cfg, gpe)
    parallel.mark('gather_and_save')
    parallel.save_timing(cfg, {'gpe_step_s': gpe.stepSeconds})
    sim.pc.barrier()

