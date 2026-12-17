"""Recording-only rerun of one existing sweep run (no model change).

Runs src/init.py unchanged with the run's own cfg_run.py, adding only recording settings: somatic Vm and the T-type
Ca channel availability (CaT state s, the de-inactivated fraction) at the soma of every cell, and the same at the
midpoint of one distal dendritic section, every 0.5 ms. Writes traces.npz in --out; the run's spikes are written there
too so they can be compared with the original run (recording must not change dynamics).

    python results/synapse_check/record_run.py sweeps/out/gpe_F2c/F2c_PD_sustained_s1 results/synapse_check/run_PD_s1
"""
import os, sys, runpy
import numpy as np

src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
cfgPath = os.path.join(out, 'cfg_run.py')
lines = open(os.path.join(src, 'cfg_run.py')).read().splitlines()
lines = [l for l in lines if not l.startswith('cfg.filename')]
lines += [f"cfg.filename = {os.path.join(out, 'model_output')!r}",
          "cfg.recordCells = ['all']",
          "cfg.recordStep = 0.5",
          "cfg.recordTraces = {'V_soma': {'sec': 'soma', 'loc': 0.5, 'var': 'v'},"
          " 's_CaT_soma': {'sec': 'soma', 'loc': 0.5, 'mech': 'CaT', 'var': 's'},"
          " 'V_dend_distal': {'sec': 'dend0_12', 'loc': 0.5, 'var': 'v'}}"]
open(cfgPath, 'w').write('\n'.join(lines) + '\n')

sys.argv = ['src/init.py', f'simConfig={cfgPath}', 'netParams=src/netParams.py']
sys.path.insert(0, 'src')
runpy.run_path('src/init.py', run_name='__main__')
from netpyne import sim

sd = sim.allSimData
gids = sorted(sd['V_soma'].keys(), key=lambda k: int(k.split('_')[1]))
arr = lambda name: np.array([np.asarray(sd[name][g]) for g in gids], dtype=np.float32)
np.savez_compressed(os.path.join(out, 'traces.npz'), gids=np.array([int(g.split('_')[1]) for g in gids]),
                    V_soma=arr('V_soma'), s_CaT_soma=arr('s_CaT_soma'), V_dend_distal=arr('V_dend_distal'),
                    dt_ms=0.5, t=np.asarray(sd['t'], dtype=np.float32))
print('saved traces', os.path.join(out, 'traces.npz'))
