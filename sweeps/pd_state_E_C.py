# Phase C (results/pd_state_E/phaseC): PD intrinsic and synaptic changes on configuration E, input seeds 1-5, uniform
# pallidal depth 0.5 (default uniform condition from Phase C on: same mean depth as graded) and graded depth.
# GPe->STN synaptic scale 1.45 in every PD state (Chu et al. 2015 measurement; 2.0 kept only in the Phase A bridge runs).
# Healthy references are unchanged (E_healthy, sweeps/pd_state_E.py; E_healthy20 for paired PPC).
#   P0   inputs only
#   P1   + K_ATP 6.5e-6 S/cm2 in both types (fallback: no lognormal fit exists, see below), k_Ca 20 uM, PD only
#   P2   + cortico-STN conductance x0.34 (Chu et al. 2017, async EPSC f x A), PD only
#   P2s  P2 with x0.26 (evoked EPSC; sensitivity bound, P2 only)
#   P3   P1 + P2
#   P0m  P0 + GPe baseline lowered so the realised PD GPe rate ~ 13.7 Hz (Mallet 2008, activation x0.43 of the model's
#        healthy 31.7 Hz); baseline from a seed-1 calibration (GPE_BASELINE_MALLET below)
# PD_C_SEEDS / PD_C_STATES restrict the set (smoke runs).
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'src'))
import configs  # noqa: E402

duration = 3000
seeds = [int(s) for s in os.environ.get('PD_C_SEEDS', '1,2,3,4,5').split(',')]
x_label = 'condition'
reference_group = 'healthy'
outdir = 'sweeps/out/pd_state_E'

E = configs.overrides('E')
PD = {'ctx_state': 'parkinsonian', 'gpe_state': 'parkinsonian'}
SCALE = 1.45
DEPTH = {'uniform05': {'beta_width': 1e9, 'beta_modulation': 0.5}, 'graded': {}}
# K_ATP: the requested per-cell lognormal (one distribution for both types) has NO fit to McIver's two targets together
# (results/pd_state_E/katp_lognormal/README.md: at 55% active the lowest reachable rate ratio is x0.53, at x0.287 the
# highest active fraction is 29%). Fallback as instructed: one uniform density, 6.5e-6 S/cm2 in both types (rate x0.285;
# silences every PV- cell in isolation), PD only, k_Ca 20 uM. The per-cell switch (cfg.katp_dist) stays available.
KATP = {'katp_gbar': 6.5e-6, 'katp_kca': 0.02}
CTX = {'P2': 0.34, 'P2s': 0.26}
GPE_BASELINE_MALLET = 4.3  # seed-1 calibration: baseline 6 -> GPe 15.1 Hz, 12 -> 19.9 Hz (both depths); linear to 13.7 Hz
STATES = {
    'P0': ({}, {}),
    'P1': (KATP, {}),
    'P2': ({'ctx_pd_gscale': CTX['P2']}, {}),
    'P2s': ({'ctx_pd_gscale': CTX['P2s']}, {}),
    'P3': ({**KATP, 'ctx_pd_gscale': CTX['P2']}, {}),
    'P0m': ({}, {'gpe_baseline_hz': GPE_BASELINE_MALLET}),
}
want = os.environ.get('PD_C_STATES', ','.join(STATES)).split(',')
conditions = []
for st in want:
    extra, gextra = STATES[st]
    if st == 'P0m' and gextra['gpe_baseline_hz'] is None:
        if 'PD_C_STATES' not in os.environ:
            continue
        gextra = {'gpe_baseline_hz': float(os.environ['GPE_BASELINE'])}
    for i, (dep, dp) in enumerate(DEPTH.items()):
        lab = f'C_{st}_{dep}' + (f"_b{os.environ['GPE_BASELINE']}" if st == 'P0m' and GPE_BASELINE_MALLET is None else '')
        conditions.append({'label': lab, 'group': 'parkinsonian', 'x': i,
                           'cfg': {**E, **PD, **extra, 'gpe_params': {'synapse_scale': SCALE, **dp, **gextra}}})
