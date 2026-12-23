#!/bin/bash
# T3b at 180 deg + uniform-PV+ 2x2 with LFP (2 jobs: ~4.8 GB per LFP run), then measured Pvalb at 1206 cells (2 jobs)
cd "$(dirname "$0")/.."
while pgrep -f "src/init.py" > /dev/null; do sleep 20; done
python src/sweep.py run sweeps/sweetspot_t3b180.py --jobs 2 >> sweeps/sweetspot_t3b180_run.log 2>&1
python src/sweep.py run sweeps/sweetspot_pvalb1206.py --jobs 2 >> sweeps/sweetspot_pvalb1206_run.log 2>&1
