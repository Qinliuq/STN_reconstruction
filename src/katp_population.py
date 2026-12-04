"""Autonomous firing of populations of isolated PV+ / PV- cells, each with its own K_ATP density (no synaptic input,
no injected current). Same cell setup as single_cell.py / init.py (set_conductances, ion styles, Bevan aCSF).

Two uses (results/pd_state_E/katp_lognormal):
  lookup table: one cell per density on a grid, per type
      python src/katp_population.py --grid 0 1e-8 1e-3 70 --out lookup.npz
  population draw: n cells per type with densities from a lognormal (median, sigma), stratified quantiles
      python src/katp_population.py --lognormal 3e-6 1.5 --n 100 --out draw.npz
Rates and ISI CV over [transient, duration] ms. K_ATP k_Ca from --kca (mM; default 0.02 = 20 uM), pdscale 1.
"""
import argparse

import numpy as np
from netpyne import sim, specs
from neuron import h
from scipy.stats import norm

from cfg import cfg as netCfg
from tools import add_katp, apply_CSF_Bevan, set_conductances, set_ion_styles


def lognormal_quantiles(median, sigma, n):
    """Stratified draw: the n quantiles (i + 0.5)/n of a lognormal with this median and log-sd (deterministic)."""
    return median * np.exp(sigma * norm.ppf((np.arange(n) + 0.5) / n))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--grid', nargs=4, type=float, metavar=('ZERO', 'GMIN', 'GMAX', 'N'),
                    help='density grid: include 0 if ZERO != 0, then N log-spaced values GMIN..GMAX (S/cm2)')
    ap.add_argument('--lognormal', nargs=2, type=float, metavar=('MEDIAN', 'SIGMA'))
    ap.add_argument('--n', type=int, default=100, help='cells per type for --lognormal')
    ap.add_argument('--types', nargs='+', default=['PVP', 'PVN'])
    ap.add_argument('--kca', type=float, default=0.02)
    ap.add_argument('--duration', type=float, default=6000)
    ap.add_argument('--transient', type=float, default=2000)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    if a.grid:
        g = np.logspace(np.log10(a.grid[1]), np.log10(a.grid[2]), int(a.grid[3]))
        dens = np.concatenate([[0.0], g]) if a.grid[0] else g
    else:
        dens = lognormal_quantiles(a.lognormal[0], a.lognormal[1], a.n)

    cfg = specs.SimConfig()
    cfg.hParams['celsius'] = netCfg.hParams['celsius']
    cfg.hParams['v_init'] = netCfg.hParams['v_init']
    cfg.duration, cfg.dt = a.duration, netCfg.dt
    cfg.recordTraces = {}
    cfg.recordStep = 1.0
    netParams = specs.NetParams()
    h.load_file('cells/SThprotocell.hoc')
    proto = h.SThproto()
    for t in a.types:
        cp = netParams.importCellParams(label=f'{t}_cell', fileName='cells/SThprotocell.hoc', cellName='SThcell', cellArgs=[0, proto])
        cp.secs.soma['threshold'] = -30
        add_katp(cp, 0.0, 1.0, a.kca, force=True)
        netParams.popParams[f'{t}_iso'] = {'cellType': f'{t}_cell', 'numCells': len(dens)}
    sim.create(netParams, cfg)
    gbar = {}
    for t in a.types:
        for i, gid in enumerate(sim.net.pops[f'{t}_iso'].cellGids):
            gbar[gid] = dens[i]
    for cell in sim.net.cells:
        set_conductances(cell, netCfg)
        for sec in cell.secs.values():
            for seg in sec['hObj']:
                seg.gbar_katp_stn = gbar[cell.gid]
    set_ion_styles()
    apply_CSF_Bevan()
    sim.simulate()
    spk, spkt = np.array(sim.allSimData['spkid']), np.array(sim.allSimData['spkt'])
    out = {'density': dens, 'types': np.array(a.types), 'duration': a.duration, 'transient': a.transient, 'kca': a.kca}
    T = (a.duration - a.transient) / 1000
    for t in a.types:
        rate, cv, nsp = [], [], []
        for gid in sim.net.pops[f'{t}_iso'].cellGids:
            s = np.sort(spkt[(spk == gid) & (spkt >= a.transient)])
            rate.append(len(s) / T)
            nsp.append(len(s))
            cv.append(np.std(np.diff(s)) / np.mean(np.diff(s)) if len(s) >= 3 else np.nan)
        out[f'rate_{t}'], out[f'cv_{t}'], out[f'nspk_{t}'] = np.array(rate), np.array(cv), np.array(nsp)
    np.savez(a.out, **out)
    for t in a.types:
        r = out[f'rate_{t}']
        print(f'{t}: active (>= 2 spikes) {np.mean(out[f"nspk_{t}"] >= 2):.2f}, mean rate {r.mean():.2f} Hz, '
              f'median CV (active) {np.nanmedian(out[f"cv_{t}"]):.2f}')
    print(f'saved {a.out}')


if __name__ == '__main__':
    main()
