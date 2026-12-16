from netpyne import sim
import sys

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

sim.create(netParams, cfg)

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
_stnGids = {c.gid for c in sim.net.cells if c.tags.get('pop') in ('PVP_pop', 'PVN_pop')}  # not the LFP shell (cfg.lfp_shell)
_inDeg = _np2.array([sum(1 for cn in c.conns if cn.get('preGid') in _stnGids) for c in sim.net.cells if c.gid in _stnGids], dtype=_np2.float32)
_si.CELL_SCALES['stn_in_degree'] = _inDeg
print(f'STN cells: {len(_inDeg)}; STN-STN in-degree mean {_inDeg.mean():.2f} (sd {_inDeg.std():.2f})')
set_ion_styles()
if getattr(cfg, 'lfp_shell', None):  # LFP soft-boundary shell: tonic healthy GPe input (stn_inputs.add_shell_gpe)
    _si.add_shell_gpe(sim, cfg, netParams.synMechParams['GABA'])

# apply_CSF_Beurrier()
apply_CSF_Bevan()

# GPe input: closed loop with the STN spikes, so the simulation is run in steps of cfg.gpe_dt (replaces sim.simulate())
gpe = GPeFeedback(sim, cfg, netParams.synMechParams['GABA'])
gpe.run()
sim.gatherData()
gpe.save()
save_metrics(sim, cfg, gpe)
gpe.plot(f'{sim.cfg.filename}_GPe_rates.png')
sim.analyze()

