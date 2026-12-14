# Sweet-spot, LFP round (results/sweetspot; settings sweeps/sweetspot_common.py). 3 seeds, 3 s, 603 cells, measured Pvalb.
# Priority order:
#   T3b      PD only: uniform total cortical rate (T1) + motor-territory cortical beta, depth ~ T_motor(x), mean 0.2,
#            on the GPe common phase (cfg.ctx_motor_beta). Healthy T3b == healthy T1 by construction, so the T3b
#            PD - healthy difference uses the healthy runs of the S2 LFP rerun below (same configuration).
#   S2-LFP   S2 (measured Pvalb, T1) rerun, PD + healthy, with the LFP proxy recorded.
#   S1-1206  moved to sweeps/sweetspot_s1206.py.
# LFP proxy: NetPyNE recordLFP (line-source; src/lfp_compat.py for NEURON 9), 11 contacts on the model axis at 0.1
# spacing (diagonal x = y = f * 850 um) in two rows: 'mid' (z = 50 um, mid-slab: the specified row) and 'above'
# (z = 200 um, 100 um above the cell slab: sensitivity to single-cell proximity). recordStep 0.25 ms.
# Recording the LFP adds cvode events every 0.25 ms, which perturbs spike times at round-off level (checked at 58
# cells: ~1% of spikes shifted by one 0.05 ms step), so the S2-LFP runs are a fresh realisation of S2, not a copy.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sweetspot_common import cond, lfp_contacts  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/sweetspot'
LFP = lfp_contacts(rows=(('mid', 0.5), ('above', 2.0)))
conditions = [cond(600, 'PD', 'pvalb', 'T3b', extra=LFP, tag='_lfp'),
              cond(600, 'PD', 'pvalb', 'T1', extra=LFP, tag='_lfp'),
              cond(600, 'healthy', 'pvalb', 'T1', extra=LFP, tag='_lfp')]
# Memory: a 603-cell run with LFP holds ~3.5 GB, so run with --jobs 3 (4 jobs exceeded the 16 GB container limit).
# S1 at 1206 cells is in sweeps/sweetspot_s1206.py (run after this, --jobs 2).
