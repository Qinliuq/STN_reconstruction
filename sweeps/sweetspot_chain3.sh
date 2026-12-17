#!/bin/bash
# After the placement-seed sweep (sweeps/sweetspot_placement.py) finishes: the soft-boundary shell runs, then the
# uniform-PV+ control at 1206 cells. Each at 2 jobs (LFP runs ~5 GB each).
cd "$(dirname "$0")/.."
while pgrep -f "sweep.py run sweeps/sweetspot_placement.py" > /dev/null; do sleep 60; done
python src/sweep.py run sweeps/sweetspot_shell.py --jobs 2 > sweeps/sweetspot_shell_run.log 2>&1
python src/sweep.py run sweeps/sweetspot_uniform1206.py --jobs 2 > sweeps/sweetspot_uniform1206_run.log 2>&1
