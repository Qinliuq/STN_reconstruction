# F3 smoke test: F2c healthy s1 rerun with the F3 code (must be spike-identical to sweeps/out/gpe_F2c/F2c_healthy_s1),
# and 1 s healthy / PD runs of each F3 corner at the F2c cortical scalar 0.82 (feasibility only, not results).
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 3000
seeds = [1]
outdir = 'sweeps/out/gpe_F3_smoke'
PD = {'gpe_state': 'parkinsonian', 'gpe_duty': 'sustained', 'gpe_params': {'beta_depth': configs.F2C_PD_DEPTH}}
conditions = [{'label': 'F2c_healthy', 'cfg': {**configs.overrides('F2c'), 'save_gpe_arrivals': True}}]
for c in ('F3_place', 'F3_cond', 'F3_both', 'F3_cond_nostd'):
    conditions.append({'label': f'{c}_healthy', 'cfg': {**configs.overrides(c), 'ctx_drive_scale': 0.82, 'duration': 1000}})
    conditions.append({'label': f'{c}_PD', 'cfg': {**configs.overrides(c), 'ctx_drive_scale': 0.82, 'duration': 1000, **PD}})
