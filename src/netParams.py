from netpyne import specs
import numpy as np
from scipy.stats import skewnorm

from __main__ import cfg

netParams = specs.NetParams()
netParams.sizeX = cfg.sizeX
netParams.sizeY = cfg.sizeY
netParams.sizeZ = cfg.sizeZ
# ------------------------------------------------ CELL TYPES ------------------------------------------------
from neuron import h
resultCode = h.load_file('cells/SThprotocell.hoc')
if resultCode:
    protoCell = h.SThproto()
else:
    raise RuntimeError("Couldn't load prototype STN cell from `cells/STHprotocell.hoc")

pvp = netParams.importCellParams(label='PVP_cell', fileName='cells/SThprotocell.hoc', cellName='SThcell', cellArgs=[0, protoCell]) # 0 in cellArgs is just placeholder
pvn = netParams.importCellParams(label='PVN_cell', fileName='cells/SThprotocell.hoc', cellName='SThcell', cellArgs=[0, protoCell])
# so far they are identical. Difference in some param values will be introduced after network is created in init.py

pvp.secs.soma['threshold'] = -30
pvn.secs.soma['threshold'] = -30
from tools import add_katp, katp_density
from tools import katp_state_factor
if getattr(cfg, 'katp_dist', None):  # per-cell lognormal densities, set in init.py (results/pd_state_E); replaces katp_gbar
    if katp_state_factor(cfg) > 0:
        add_katp(pvp, 0.0, cfg.katp_pdscale, cfg.katp_kca, force=True)
        add_katp(pvn, 0.0, cfg.katp_pdscale, cfg.katp_kca, force=True)
else:
    add_katp(pvp, katp_density(cfg, 'PVP'), cfg.katp_pdscale, cfg.katp_kca)
    add_katp(pvn, katp_density(cfg, 'PVN'), cfg.katp_pdscale, cfg.katp_kca)


# ------------------------------------------------ NETWORK & POPULATIONS ------------------------------------------------
popOrder = cfg.pop_order # (was 30) we can start with lower value for speed, and then increase gradually
PVPproportion = 0.2 # the percentage of PVP neurons; 1-popScale is the percetage of PVN neurons; cholinergic interneurons neglected for now

import parallel
from tools import generate_locs
pvpLocs, pvnLocs = generate_locs(popOrder, PVPproportion, seed=cfg.seeds['loc'], pvp_placement=cfg.pvp_placement,
                                 pvp_profile=getattr(cfg, 'pvp_profile', None), grid=getattr(cfg, 'loc_grid', 'original'),
                                 bin_weights=getattr(cfg, 'cell_density', None), plot=parallel.rank() == 0)

# STN pops
netParams.popParams['PVP_pop'] = {'cellType': 'PVP_cell', 'cellsList': pvpLocs}
netParams.popParams['PVN_pop'] = {'cellType': 'PVN_cell', 'cellsList': pvnLocs}

# External inputs
# Cortex: arrival events from src/cortical_arrivals.py (settings: cfg.ctx_*), one VecStim per STN cell, connected 1:1
# GPe: closed-loop model from src/gpe_feedback.py (settings: cfg.gpe_*), driven during the simulation from init.py
from stn_inputs import add_cortical_input
add_cortical_input(netParams, cfg, {'PVP_pop': pvpLocs, 'PVN_pop': pvnLocs})

# ------------------------------------------------ SYNAPTIC MECHS ------------------------------------------------
netParams.synMechParams['glut'] = {'mod': 'Exp2Syn', 'e': 0, 'tau1': 1.0, 'tau2': 5.0}
netParams.synMechParams['GABA'] = {'mod': 'Exp2Syn', 'e': -85, 'tau1': 2, 'tau2': 15.0}


# ------------------------------------------------ CONNECTIONS ------------------------------------------------
# Cortex->STN connections are added by add_cortical_input() above; GPe->STN synapses are created in init.py.
# Cortical topography (cfg.ctx_topography) scales each STN cell's cortical arrival rate by its position along the STN axis.

# # STN->STN - free parameter
netParams.probLengthConst = 300
# scale-up (cfg.stn_stn_ref_cells, off by default): the axis geometry is fixed, so a larger N packs cells denser and the
# distance rule would raise the STN-STN in-degree in proportion to N; the probability is multiplied by ref/N to keep the
# in-degree of the reference size (58 cells)
_nSTN = len(pvpLocs) + len(pvnLocs)
_refN = getattr(cfg, 'stn_stn_ref_cells', None)
stnStnP = 0.25 * (float(_refN) / _nSTN if _refN else 1.0)

netParams.connParams['PVP->all'] = {'synMech': 'glut', 'preConds': {'pop': 'PVP_pop'}, 'postConds': {'pop': ['PVP_pop', 'PVN_pop']}, 'probability': f'exp(-dist_3D/probLengthConst) * {stnStnP!r}', 'weight': cfg.stn_stn_weight, 'delay': 0.5} # 'connList': [[0,1], [0,2]]

netParams.connParams['PVN->all'] = {'synMech': 'glut', 'preConds': {'pop': 'PVN_pop'}, 'postConds': {'pop': ['PVP_pop', 'PVN_pop']}, 'probability': f'exp(-dist_3D/probLengthConst) * {stnStnP!r}', 'weight': cfg.stn_stn_weight, 'delay': 0.5} # exp(-dist_3D/probLengthConst) * 0.25'

# LFP soft-boundary shell (cfg.lfp_shell, off by default; results/sweetspot): PV- cells beyond both axis ends with their
# own (beta-free) cortical input, tonic healthy GPe input (init.py, stn_inputs.add_shell_gpe), receive-only STN -> shell
# excitation by the STN-STN rule (stn_inputs.add_lfp_shell); no shell -> STN connection
if getattr(cfg, 'lfp_shell', None):
    from stn_inputs import add_lfp_shell
    add_lfp_shell(netParams, cfg, _nSTN)
    if cfg.lfp_shell.get('stn_input', True):
        for _pre in ('PVP', 'PVN'):
            netParams.connParams[f'{_pre}->shell'] = {'synMech': 'glut', 'preConds': {'pop': f'{_pre}_pop'}, 'postConds': {'pop': 'SHELL_pop'},
                                                      'probability': f'exp(-dist_3D/probLengthConst) * {stnStnP!r}',
                                                      'weight': cfg.stn_stn_weight, 'delay': 0.5}

# ------------------------------------------------ CONNECTIONS ------------------------------------------------
# to be defined..

# ------------------------------------------------ STIMULATION ------------------------------------------------

#cfg.IClamp_amp = -0.16
#netParams.stimSourceParams['clamp'] = {'type': 'IClamp', 'del': 0, 'dur': 40000, 'amp': cfg.IClamp_amp}
#netParams.stimTargetParams['clamp->all'] = {'source': 'clamp', 'conds': {'cellType': 'PVP_cell'}, 'sec': 'soma', 'loc': 0.5}