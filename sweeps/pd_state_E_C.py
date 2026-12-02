# Phase C (results/pd_state_E/phaseC): PD intrinsic and synaptic changes on configuration E, input seeds 1-5, uniform
# pallidal depth 0.5 (default uniform condition from Phase C on: same mean depth as graded) and graded depth.
# GPe->STN synaptic scale 1.45 in every PD state (Chu et al. 2015 measurement; 2.0 kept only in the Phase A bridge runs).
# Healthy references are unchanged (E_healthy, sweeps/pd_state_E.py; E_healthy20 for paired PPC).
#   P0   inputs only
#   P1   + per-cell K_ATP, lognormal fitted to McIver 2019 in isolated cells (results/pd_state_E/katp_lognormal/fit.json),
#        same distribution in PV+ and PV-, k_Ca 20 uM, PD only (katp_state_scale healthy 0)
#   P2   + cortico-STN conductance x0.34 (Chu et al. 2017, async EPSC f x A), PD only
#   P2s  P2 with x0.26 (evoked EPSC; sensitivity bound, P2 only)
#   P3   P1 + P2
#   P0m  P0 + GPe baseline lowered so the realised PD GPe rate ~ 13.7 Hz (Mallet 2008, activation x0.43 of the model's
#        healthy 31.7 Hz); baseline from a seed-1 calibration (GPE_BASELINE_MALLET below)
# PD_C_SEEDS / PD_C_STATES restrict the set (smoke runs).
import json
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
FIT = os.path.join(HERE, '..', 'results', 'pd_state_E', 'katp_lognormal', 'fit.json')
KATP = {}
if os.path.exists(FIT):
    f = json.load(open(FIT))
    KATP = {'katp_dist': {'median': f['median'], 'sigma': f['sigma'], 'seed': 1}, 'katp_kca': 0.02}
CTX = {'P2': 0.34, 'P2s': 0.26}
GPE_BASELINE_MALLET = None  # set after the seed-1 calibration (results/pd_state_E/phaseC/README.md)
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
    if st in ('P1', 'P3') and not KATP:
        raise RuntimeError('K_ATP fit missing (results/pd_state_E/katp_lognormal/fit.json)')
    if st == 'P0m' and gextra['gpe_baseline_hz'] is None:
        if 'PD_C_STATES' not in os.environ:
            continue
        gextra = {'gpe_baseline_hz': float(os.environ['GPE_BASELINE'])}
    for i, (dep, dp) in enumerate(DEPTH.items()):
        lab = f'C_{st}_{dep}' + (f"_b{os.environ['GPE_BASELINE']}" if st == 'P0m' and GPE_BASELINE_MALLET is None else '')
        conditions.append({'label': lab, 'group': 'parkinsonian', 'x': i,
                           'cfg': {**E, **PD, **extra, 'gpe_params': {'synapse_scale': SCALE, **dp, **gextra}}})
