# Sweet-spot soft boundary (results/sweetspot; settings sweeps/sweetspot_common.py). Placement 2 (loc 2, conn 5), measured
# Pvalb, 603 cells, S2 (T1) and T3b at 180 deg, PD + healthy, 3 input seeds, extended contact row (-0.2 ... 1.2), with a
# low-beta shell (cfg.lfp_shell, width 0.2): PV- STN cells continuing the cell band 0.2 beyond both axis ends at the
# end-bin density, with their own beta-free cortical input, tonic healthy GPe input and receive-only STN -> shell
# excitation (no shell -> STN connection: the STN cells' spikes are bit-identical to the run without the shell,
# checked at 58 cells). The no-shell reference is the same placement in sweeps/sweetspot_placement.py (..._loc2_lfpx).
# Run with --jobs 2.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sweetspot_common import cond, lfp_contacts, placement_seeds  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/sweetspot'
x = {**lfp_contacts(rows=(('mid', 0.5), ('above', 2.0)), lo=-0.2, hi=1.2), **placement_seeds(2),
     'lfp_shell': {'width': 0.2, 'stn_input': True}}
conditions = [cond(600, 'healthy', 'pvalb', 'T1', extra=x, tag='_loc2_lfpx_shell'),
              cond(600, 'PD', 'pvalb', 'T1', extra=x, tag='_loc2_lfpx_shell'),
              cond(600, 'PD', 'pvalb', 'T3b180', extra=x, tag='_loc2_lfpx_shell')]
