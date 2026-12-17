#!/bin/bash
# full-PD sweet spot after the pd_direction step 3b runs; 2 jobs (LFP runs ~5 GB each)
cd "$(dirname "$0")/.."
while pgrep -f "pd_direction_chain2.sh" > /dev/null; do sleep 60; done
python src/sweep.py run sweeps/sweetspot_fullPD.py --jobs 2 > sweeps/sweetspot_fullPD_run.log 2>&1
