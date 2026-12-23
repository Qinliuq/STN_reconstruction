# Regenerates the reduced-state 58-cell healthy and PD runs of sweeps/scaleup.py (x1.0, skew-normal PV+, seeds 1-3),
# whose run folders no longer exist, for the per-type spike analysis (results/celltype_fullPD). Same configs, same
# seeds, same output folder; checked against the cached readouts results/scaleup/per_run/N58_{healthy,PD}_s*.json.
import os
import runpy

_spec = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'scaleup.py'))
duration = _spec['duration']
seeds = _spec['seeds']
outdir = _spec['outdir']
conditions = [c for c in _spec['conditions'] if c['label'] in ('N58_healthy', 'N58_PD')]
