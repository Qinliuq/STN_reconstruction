"""Resting (input) conductance of isolated PV+ and PV- cells (same setup as src/single_cell.py, F2c channel settings,
K_ATP off), the denominator of the conductance-state readout.

Each cell is held subthreshold by a constant somatic current (spontaneous firing stopped), allowed to settle for 3 s,
and the somatic input impedance at 0 Hz is computed with NEURON's Impedance class (extended = 1: active channels
linearised about the held state). G_in = 1 / R_in. Holding currents are scanned so that the settled potential spans
about -75 to -62 mV; a cell that fires during the last second is reported as not subthreshold.

    python results/gpe_openloop_F3/resting_conductance.py
"""
import sys
sys.path.insert(0, 'src')
from netpyne import specs, sim
from neuron import h
import numpy as np
from cfg import cfg as netCfg
from tools import set_conductances, set_ion_styles, apply_CSF_Bevan

HOLD = [-0.02, -0.04, -0.06, -0.08, -0.10, -0.15]
cfg = specs.SimConfig()
cfg.hParams['celsius'] = netCfg.hParams['celsius']
cfg.hParams['v_init'] = netCfg.hParams['v_init']
cfg.duration, cfg.dt = 3000, netCfg.dt
cfg.recordCells = ['all']
cfg.recordTraces = {'V': {'sec': 'soma', 'loc': 0.5, 'var': 'v'}}
cfg.recordStep = 1.0
netParams = specs.NetParams()
h.load_file('cells/SThprotocell.hoc')
proto = h.SThproto()
for ct in ('PVP_cell', 'PVN_cell'):
    cp = netParams.importCellParams(label=ct, fileName='cells/SThprotocell.hoc', cellName='SThcell', cellArgs=[0, proto])
    cp.secs.soma['threshold'] = -30
    pop = f'{ct[:3]}_pop'
    netParams.popParams[pop] = {'cellType': ct, 'numCells': len(HOLD)}
    for i, a in enumerate(HOLD):
        lab = f'{pop}_{i}'
        netParams.stimSourceParams[lab] = {'type': 'IClamp', 'del': 0, 'dur': 1e9, 'amp': a}
        netParams.stimTargetParams[lab] = {'source': lab, 'conds': {'pop': pop, 'cellList': [i]}, 'sec': 'soma', 'loc': 0.5}
sim.create(netParams, cfg)
for cell in sim.net.cells:
    set_conductances(cell, netCfg)
set_ion_styles()
apply_CSF_Bevan()
sim.simulate()
spk = {}
for g, t in zip(sim.allSimData['spkid'], sim.allSimData['spkt']):
    spk.setdefault(int(g), []).append(t)
imp = h.Impedance()
rows = []
for pop in ('PVP_pop', 'PVN_pop'):
    for i, a in enumerate(HOLD):
        gid = sim.net.pops[pop].cellGids[i]
        cell = sim.net.cells[gid]
        soma = cell.secs['soma']['hObj']
        imp.loc(0.5, sec=soma)
        imp.compute(0, 1)
        R = imp.input(0.5, sec=soma)  # MOhm
        late = [t for t in spk.get(gid, []) if t > 2000]
        v = float(np.asarray(sim.allSimData['V'][f'cell_{gid}'])[-1])
        rows.append(dict(type=pop[:3], hold_nA=a, v_mV=round(v, 2), fires_last_s=len(late), R_in_MOhm=round(R, 1), G_in_nS=round(1e3 / R, 2)))
import pandas as pd
df = pd.DataFrame(rows)
print(df.to_string(index=False))
df.to_csv('results/gpe_openloop_F3/resting_conductance.csv', index=False)
