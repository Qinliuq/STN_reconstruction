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
  F3  2 x 2 of GPe->STN strength (current | data unitary + depression) x placement (current | anatomical), with an
      upper bound (data unitary, no depression); per-connection GPe synapses (mod/Exp2SynD.mod).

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

# F3 (results/gpe_openloop_F3/parameters.md): 2 x 2 of GPe->STN strength (current totals | data unitary + short-term
# depression) x synapse placement (current | anatomical). All corners use per-connection Exp2SynD synapses
# (cfg.gpe_per_train). The healthy cortical scalar (cfg.ctx_drive_scale) is calibrated per corner and added afterwards.
F3_GPE_PLACEMENT = {'classes': {'proximal': [0, 100], 'distal': [100, 1e9]},   # Smith et al. 1990: 31 % perikarya,
                    'weights': {'soma': 0.31, 'proximal': 0.39, 'distal': 0.30}}  # 39 % proximal, 30 % distal dendrites
F3_CTX_PLACEMENT = {'classes': {'distal': [100, 1e9]}, 'weights': {'distal': 1.0}}  # Bevan 1995 / Chu 2017: distal
F3_DATA_GPE = {'gpe_unitary_nS': 6.82,                                 # Baufreton et al. 2009 minimal stimulation
               'gpe_std': {'U': 0.037, 'tau_rec_ms': 17300.0},         # Atherton et al. 2013 (tau_rec; U fitted)
               'gpe_kinetics': {'tau1': 0.4, 'tau2': 7.7, 'e': -84.0}}  # Atherton et al. 2013 dynamic clamp
_F2 = {k: v for k, v in CONFIGS['F2'].items()}
CONFIGS['F3_place'] = {**_F2, 'gpe_per_train': True, 'gpe_placement': F3_GPE_PLACEMENT, 'ctx_placement': F3_CTX_PLACEMENT}
CONFIGS['F3_cond'] = {**_F2, 'gpe_per_train': True, **F3_DATA_GPE}
CONFIGS['F3_both'] = {**CONFIGS['F3_cond'], 'gpe_placement': F3_GPE_PLACEMENT, 'ctx_placement': F3_CTX_PLACEMENT}
CONFIGS['F3_cond_nostd'] = {**CONFIGS['F3_cond'], 'gpe_std': None}       # upper bound: data total, no depression
# F3 main (combined corner) with its healthy recalibration. Scan (sweeps/gpe_F3_scan.py, 2 seeds, 3 s; all-cell mean rate):
# 1.5 -> 4.0, 2.5 -> 4.9, 4 -> 5.2, 6 -> 6.0, 10 -> 7.3, 16 -> 9.05 Hz (~2 Hz per doubling: distal cortical input saturates).
# 24 (19.2 nS per arrival) is the extrapolated ~10 Hz point: ~3x the compound and ~120x the quantal cortico-STN EPSC
# conductance (Chu et al. 2017, mouse), i.e. beyond the data.
F3_CTX_SCALE = 24.0
CONFIGS['F3'] = {**CONFIGS['F3_both'], 'ctx_drive_scale': F3_CTX_SCALE}
# F3b: as F3_both, with the cortical input as many near-quantal trains (no count found in the literature: 100 trains per
# cell, 0.5 nS ~ 3 quanta of 0.16 nS, Chu et al. 2017), distal; healthy set by the total arrival rate (ctx_rate_scale,
# filled in after the scan, sweeps/gpe_F3b_scan.py)
F3B_CTX = {'ctx_n_trains': 100, 'ctx_unitary_nS': 0.5}
CONFIGS['F3b_base'] = {**CONFIGS['F3_both'], **F3B_CTX}
# scan (2 seeds, 3 s, all-cell mean rate): x10 (8 Hz per train, 800 arrivals/s per cell) -> 2.0 Hz; x20 (16 Hz per train,
# 1600 /s, mean cortical conductance ~6 nS) -> 12.85 Hz
F3B_CTX_RATE_SCALE = 20.0
CONFIGS['F3b'] = {**CONFIGS['F3b_base'], 'ctx_rate_scale': F3B_CTX_RATE_SCALE}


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
# F3b attribution (sweeps/gpe_F3b_attrib.py): unitary GPe conductance without depression that gives the F3b healthy mean
# delivered GPe conductance (8.757 nS) in PD: 8.757 / (95 x 14.1 Hz x 1.45 x 9.055 ms)
F3B_NOSTD_MATCHED_NS = 0.498
CONFIGS['F3b_nostd_matched'] = {**CONFIGS['F3b'], 'gpe_std': None, 'gpe_unitary_nS': F3B_NOSTD_MATCHED_NS}
# Sweet-spot test (results/sweetspot, S4): F3b with the T3 hyperdirect topography (cfg.ctx_topo_variant 'T3': cortical
# arrival rate scaled by max(T_motor(x), 0.3), Plantinga 2018 motor territory, mean 1 over the model cells, same in
# healthy and PD) in place of T1 (uniform). Nothing else changed, nothing retuned.
CONFIGS['F3b_T3'] = {**CONFIGS['F3b'], 'ctx_topo_variant': 'T3'}
# PD direction (results/pd_direction): stress test I1 (K_ATP, as results/pd_state_E phase C: 6.5e-6 S/cm2, k_Ca 20 uM,
# PD only via katp_state) and sensitivity C3 (cortical arrival rate x1.3); every other PD component is a cfg switch
# outside the configuration check (cfg.gpe_release_scale, cfg.ctx_corr, cfg.ctx_syn_scale, cfg.ctx_motor_beta, ...)
CONFIGS['F3b_I1'] = {**CONFIGS['F3b'], 'katp_gbar': 6.5e-6, 'katp_kca': 0.02, 'katp_state': 'parkinsonian'}
CONFIGS['F3b_C3'] = {**CONFIGS['F3b'], 'ctx_rate_scale': F3B_CTX_RATE_SCALE * 1.3}
