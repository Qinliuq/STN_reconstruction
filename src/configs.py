"""Named model configurations (cfg overrides on top of src/cfg.py).

  D  the src/cfg.py defaults (original position grid, no GPe coverage normalisation, cortical rate topography
     0.65 - 0.5x). Kept unchanged so every earlier configuration-D result stays reproducible.
  E  D + F1 (cfg.loc_grid 'centred': positions drawn around (i + 0.5)/12, reflected at the axis ends instead of
     clipped) + F2 (cfg.gpe_coverage_norm: per-cell GPe->STN weight normalised so that every cell's total equals the
     population mean) + T1 (cfg.ctx_topo_variant 'T1': uniform cortical arrival rate). Every other parameter as in D,
     not recalibrated (T1 moved mean rates by at most 8.4%, results/ctx_topography).
  F  E with the open-loop GPe (cfg.input_version 4, src/gpe_openloop.py): hard-coded GP-TI trains, healthy =
     independent Poisson, PD = lower rate + beta-locked fraction in episodes; no STN->GPe feedback; cortex in the
     healthy state in both conditions (cfg.ctx_state 'healthy'); K_ATP off. PD is selected by cfg.gpe_state only.
  F2 F with 95 GP-TI trains per STN cell (cfg.gpe_n_trains; GPe->STN convergence derived from Baufreton et al. 2009),
     unitary weight scaled so each cell's total GPe weight equals F's. The beta duty cycle (cfg.gpe_duty) and the PD
     depth (cfg.gpe_params) are set per condition. F2_N57 / F2_N130: the convergence bracket.
  F2c F2 (and brackets) with cfg.ctx_drive_scale 0.82 (healthy recalibrated to Mallet's control STN rate).

Usage in a sweep spec:  cfg = {**configs.overrides('E'), ...}  (sets cfg.config_name too, so outputs are labelled).
init.py checks that cfg matches its cfg.config_name (configs.check) before running, so a label cannot drift from the
parameters it names.
"""

CONFIGS = {
    'D': {'loc_grid': 'original', 'gpe_coverage_norm': False, 'ctx_topo_variant': None},
    'E': {'loc_grid': 'centred', 'gpe_coverage_norm': True, 'ctx_topo_variant': 'T1'},
    'F': {'loc_grid': 'centred', 'gpe_coverage_norm': True, 'ctx_topo_variant': 'T1', 'input_version': 4,
          'ctx_state': 'healthy', 'katp_gbar': 0.0, 'katp_dist': None},
}
_F = CONFIGS['F']
CONFIGS['F2'] = {**_F, 'gpe_n_trains': 95}           # convergence from Baufreton et al. 2009 (results/gpe_openloop_F2)
CONFIGS['F2_N57'] = {**_F, 'gpe_n_trains': 57}       # convergence bracket, lower
CONFIGS['F2_N130'] = {**_F, 'gpe_n_trains': 130}     # convergence bracket, upper
# F2c: F2 with the healthy state recalibrated to Mallet et al. 2008a's control STN rate (13.8-14.6 Hz) by one scalar on the
# cortical conductance per arrival, the same in healthy and PD (4-seed scan, sweeps/gpe_F2c_scan.py: 0.80 -> 13.65 Hz,
# 0.85 -> 14.84 Hz; interpolated to 14.2 Hz)
for _n in ('F2', 'F2_N57', 'F2_N130'):
    CONFIGS[_n.replace('F2', 'F2c')] = {**CONFIGS[_n], 'ctx_drive_scale': 0.82}
# PD beta depth of F2c at f = 0.82, sustained beta, refitted to 44.2 % coherent GP pairs with the corrected criterion
# (results/gpe_openloop_F2/coherence_criterion.py); set per condition via cfg.gpe_params
F2C_PD_DEPTH = 0.549


def overrides(name):
    return {'config_name': name, **CONFIGS[name]}


def check(cfg):
    name = getattr(cfg, 'config_name', None)
    if name is None:
        return
    if name not in CONFIGS:
        raise ValueError(f'unknown configuration {name!r} (known: {list(CONFIGS)})')
    bad = {k: (getattr(cfg, k, None), v) for k, v in CONFIGS[name].items() if getattr(cfg, k, None) != v}
    if bad:
        raise ValueError(f'cfg does not match configuration {name}: ' + ', '.join(f'{k}={a!r} (expected {b!r})' for k, (a, b) in bad.items()))
