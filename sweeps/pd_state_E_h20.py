# Healthy references on configuration E at 20 s (input seeds 1-8), for a PAIRED per-seed PPC: on 3 s runs only 2/8 healthy
# seeds have a valid PPC (healthy beta episodes 0.5 Hz x 0.15 s). Same seeds and settings as E_healthy in
# sweeps/pd_state_E.py except the duration. Used only for PPC; other readouts keep the 3 s healthy references.
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 20000
seeds = [1, 2, 3, 4, 5, 6, 7, 8]
outdir = 'sweeps/out/pd_state_E'
conditions = [{'label': 'E_healthy20', 'group': 'healthy', 'x': 0,
               'cfg': {**configs.overrides('E'), 'ctx_state': 'healthy', 'gpe_state': 'healthy'}}]
