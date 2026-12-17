#!/bin/bash
# PD direction: step 3b after the step 4-5 chain
cd "$(dirname "$0")/.."
while pgrep -f "pd_direction_chain.sh" > /dev/null; do sleep 60; done
python src/sweep.py run sweeps/pd_direction_step3b.py --jobs 4 > sweeps/pd_direction_step3b.log 2>&1
