# Sweet-spot placement seeds (results/sweetspot; settings sweeps/sweetspot_common.py). Every earlier run used one
# network (seeds loc 1, conn 4). Here two more networks, placement p = 2, 3 (loc = p, conn = 3 + p: cell positions,
# PV+ assignment and STN-STN wiring all change), for S2 (measured Pvalb, T1) and T3b at 180 deg (measured Pvalb),
# 603 cells, PD + healthy, 3 input seeds, LFP proxy on. Healthy is shared: T3b-180 PD - healthy uses the healthy T1 run
# of the same placement and input seed (healthy cortex unchanged).
# Contacts: the extended row, axis -0.2 ... 1.2 at 0.1 (0.2 beyond both ends of the nucleus, no cells there), rows
# 'mid' and 'above' as before; contacts 0 ... 1 sit exactly where the earlier runs' contacts sat.
# Order = priority (placement 2 first). Run with --jobs 2 (~5 GB per LFP run).
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sweetspot_common import cond, lfp_contacts, placement_seeds  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/sweetspot'
LFPX = lfp_contacts(rows=(('mid', 0.5), ('above', 2.0)), lo=-0.2, hi=1.2)
conditions = []
for p in (2, 3):
    x = {**LFPX, **placement_seeds(p)}
    conditions += [cond(600, 'healthy', 'pvalb', 'T1', extra=x, tag=f'_loc{p}_lfpx'),
                   cond(600, 'PD', 'pvalb', 'T1', extra=x, tag=f'_loc{p}_lfpx'),
                   cond(600, 'PD', 'pvalb', 'T3b180', extra=x, tag=f'_loc{p}_lfpx')]
