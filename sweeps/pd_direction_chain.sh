#!/bin/bash
# PD direction: after step 3, the closed loop (step 4, 58 cells) and the 603-cell confirmation (step 5)
cd "$(dirname "$0")/.."
while pgrep -f "sweep.py run sweeps/pd_direction_step3.py" > /dev/null; do sleep 60; done
python src/sweep.py run sweeps/pd_direction_step4.py --jobs 4 > sweeps/pd_direction_step4.log 2>&1
python src/sweep.py run sweeps/pd_direction_step5.py --jobs 3 > sweeps/pd_direction_step5.log 2>&1
