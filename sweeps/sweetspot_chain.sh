#!/bin/bash
# wait for orphaned runs, then the LFP round (3 jobs), then S1 at 1206 cells (2 jobs)
cd "$(dirname "$0")/.."
while pgrep -f "src/init.py" > /dev/null; do sleep 20; done
python src/sweep.py run sweeps/sweetspot_lfp.py --jobs 3 >> sweeps/sweetspot_lfp_run.log 2>&1
python src/sweep.py run sweeps/sweetspot_s1206.py --jobs 2 >> sweeps/sweetspot_s1206_run.log 2>&1
