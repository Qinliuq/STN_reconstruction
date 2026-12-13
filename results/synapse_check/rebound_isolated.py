"""Rebound threshold of isolated PV+ and PV- cells (no synaptic input; same setup as src/single_cell.py).

From spontaneous firing, a hyperpolarising somatic current step (amplitude x duration) starts at 1000 ms. Per cell:
somatic Vm trough during the step, T-type availability s (CaT 's', de-inactivated fraction) at the trough and at release,
and the spikes after release. Rebound burst = >= 3 spikes within 30 ms of release (as in analyze_F2.py; the network
definition adds first ISI < half the cell's median ISI, which is checked here against the cell's own spontaneous ISI).

    python results/synapse_check/rebound_isolated.py
"""
import sys, json
sys.path.insert(0, 'src')
from netpyne import specs, sim
from neuron import h
import numpy as np
from cfg import cfg as netCfg
from tools import set_conductances, set_ion_styles, apply_CSF_Bevan

ONSET, POST = 1000.0, 400.0
AMPS = [-0.02, -0.04, -0.06, -0.08, -0.10, -0.15, -0.20, -0.25, -0.35, -0.50]
DURS = [25.0, 50.0, 100.0, 300.0]
duration = ONSET + max(DURS) + POST

cfg = specs.SimConfig()
cfg.hParams['celsius'] = netCfg.hParams['celsius']
cfg.hParams['v_init'] = netCfg.hParams['v_init']
cfg.duration, cfg.dt = duration, netCfg.dt
cfg.recordCells = ['all']
cfg.recordTraces = {'V': {'sec': 'soma', 'loc': 0.5, 'var': 'v'}, 's': {'sec': 'soma', 'loc': 0.5, 'mech': 'CaT', 'var': 's'}}
cfg.recordStep = 0.1

netParams = specs.NetParams()
h.load_file('cells/SThprotocell.hoc')
proto = h.SThproto()
conds = [(a, d) for d in DURS for a in AMPS] + [(0.0, 0.0)]
for ct in ('PVP_cell', 'PVN_cell'):
    cp = netParams.importCellParams(label=ct, fileName='cells/SThprotocell.hoc', cellName='SThcell', cellArgs=[0, proto])
    cp.secs.soma['threshold'] = -30
    pop = f'{ct[:3]}_pop'
    netParams.popParams[pop] = {'cellType': ct, 'numCells': len(conds)}
    for i, (a, d) in enumerate(conds):
        if a == 0:
            continue
        lab = f'{pop}_{i}'
        netParams.stimSourceParams[lab] = {'type': 'IClamp', 'del': ONSET, 'dur': d, 'amp': a}
        netParams.stimTargetParams[lab] = {'source': lab, 'conds': {'pop': pop, 'cellList': [i]}, 'sec': 'soma', 'loc': 0.5}

sim.create(netParams, cfg)
for cell in sim.net.cells:
    set_conductances(cell, netCfg)
set_ion_styles()
apply_CSF_Bevan()
sim.simulate()

sd = sim.allSimData
t = np.asarray(sd['t'])
spk = {}
for g, tt in zip(sd['spkid'], sd['spkt']):
    spk.setdefault(int(g), []).append(tt)
rows = []
for pop in ('PVP_pop', 'PVN_pop'):
    for i, (a, d) in enumerate(conds):
        gid = sim.net.pops[pop].cellGids[i]
        V, s = np.asarray(sd['V'][f'cell_{gid}']), np.asarray(sd['s'][f'cell_{gid}'])
        sp = np.array(sorted(spk.get(gid, [])))
        base = sp[(sp >= 500) & (sp < ONSET)]
        med = float(np.median(np.diff(base))) if len(base) > 2 else np.nan
        if a == 0:
            rows.append(dict(type=pop[:3], amp_nA=0.0, dur_ms=0.0, rate_spont_hz=len(base) / 0.5, median_isi_ms=med,
                             v_min_spont=float(V[(t >= 500) & (t < ONSET)].min()), s_spont_mean=float(s[(t >= 500) & (t < ONSET)].mean())))
            continue
        rel = ONSET + d
        w = (t >= ONSET) & (t < rel)
        k = np.argmin(np.where(w, V, np.inf))
        post = sp[(sp >= rel) & (sp < rel + 30)]
        after = sp[sp >= rel]
        isi1 = float(after[1] - after[0]) if len(after) > 1 else np.nan
        rows.append(dict(type=pop[:3], amp_nA=a, dur_ms=d, v_trough=float(V[k]), s_at_trough=float(s[k]),
                         s_at_release=float(s[np.searchsorted(t, rel) - 1]), s_max_after=float(s[(t >= rel) & (t < rel + 50)].max()),
                         spikes_in_step=int(((sp >= ONSET) & (sp < rel)).sum()), spikes_30ms=int(len(post)),
                         first_isi_ms=isi1, median_isi_spont_ms=med,
                         rebound_burst=bool(len(post) >= 3 and isi1 < 0.5 * med),
                         first_spike_latency_ms=float(after[0] - rel) if len(after) else np.nan))
import pandas as pd
df = pd.DataFrame(rows)
pd.set_option('display.width', 220)
print(df.round(3).to_string(index=False))
df.to_csv('results/synapse_check/rebound_isolated.csv', index=False, float_format='%.4g')
