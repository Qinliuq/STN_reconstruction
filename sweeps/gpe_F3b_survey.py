# F3b intervention survey (run if F3b normalised beta, PPC and synchrony rise in PD in >= 4 of 5 seeds): untreated F3 PD and single / combined
# channel modulations on all STN cells (cfg.channel_block), PD 3 s as in v2 Table 6 (Mallet GP-TI rate, sustained beta, scale 1.45),
# seeds 1-5. Scored per seed against the untreated run of the same seed (results/gpe_openloop_F3/analyze_F3.py survey).
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 3000
seeds = [1, 2, 3, 4, 5]
outdir = 'sweeps/out/gpe_F3b_survey'
PD = {**configs.overrides('F3b'), 'gpe_state': 'parkinsonian', 'gpe_duty': 'sustained', 'gpe_params': {'beta_depth': configs.F2C_PD_DEPTH}}
BLOCKS = {'hcn0.75': {'gHCN': 0.75}, 'hcn0.5': {'gHCN': 0.5}, 'hcn0': {'gHCN': 0.0},
          'kir0.8': {'gKir': 0.8}, 'kir0.5': {'gKir': 0.5}, 'kir0': {'gKir': 0.0},
          'cat0.9': {'gCaT': 0.9}, 'cat0.8': {'gCaT': 0.8},
          'kv31x1.1': {'gKv31': 1.1}, 'kv31x1.3': {'gKv31': 1.3}, 'kv31x1.5': {'gKv31': 1.5},
          'hcn0.5_kv31x1.3': {'gHCN': 0.5, 'gKv31': 1.3}, 'cat0.9_kv31x1.3': {'gCaT': 0.9, 'gKv31': 1.3},
          'kir0.8_kv31x1.3': {'gKir': 0.8, 'gKv31': 1.3}}
conditions = [{'label': 'F3b_PD_untreated', 'group': 'untreated', 'x': 0, 'cfg': PD}]
conditions += [{'label': k, 'group': 'intervention', 'x': i + 1, 'cfg': {**PD, 'channel_block': v}} for i, (k, v) in enumerate(BLOCKS.items())]
# chunked launches (each inside the 2 h background limit): SURVEY_ONLY=kir0.8,kir0.5,kir0 keeps only those interventions
# (plus the untreated baseline, skipped once done)
_only = os.environ.get('SURVEY_ONLY')
if _only:
    _keep = set(_only.split(','))
    unknown = _keep - set(BLOCKS)
    if unknown:
        raise ValueError(f'SURVEY_ONLY: unknown interventions {sorted(unknown)}')
    conditions = [c for c in conditions if c['group'] == 'untreated' or c['label'] in _keep]
