# Composition test in the FULL PD state (results/sweetspot_fullPD/composition): F-P / F-U with 6 input seeds and a
# placement noise floor. Full PD = G1+G2+G3+C2+C1 at c = 0.2, T3b 180 deg (as sweeps/sweetspot_fullPD.py), 603 cells,
# 3 s. Nothing retuned.
# LFP is OFF in every run here: recording the LFP changes the spike trains slightly (the healthy T1 runs at seed 1 with
# and without LFP differ), so LFP and non-LFP runs are never mixed in one ratio. Seeds 1-3 of F-P / F-U are therefore
# rerun without LFP; the existing LFP pairs at seeds 1-3 serve as an independent cross-check.
#   F-P      full PD, measured Pvalb, placement 1           N600_PD_pvalb_T3b_p180_full        + healthy N600_healthy_pvalb_T1
#   F-U      full PD, uniform PV+, placement 1               N600_PD_uniform_T3b_p180_full      + healthy N600_healthy_uniform_T1
#   F-U2     full PD, uniform PV+, placement 2 (noise floor) N600_PD_uniform_T3b_p180_full_loc2 + healthy N600_healthy_uniform_T1_loc2
# Noise floor = F-U2 / F-U (two uniform-PV+ networks differing only in the placement seed: positions and STN-STN
# wiring), seed matched, same PD - healthy raw beta profile definition as the composition ratio F-P / F-U.
# Healthy N600_healthy_{pvalb,uniform}_T1 seeds 1-3 already exist (no LFP) and are skipped by the runner.
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sweetspot_common import cond, placement_seeds  # noqa: E402
from sweetspot_fullPD import C, full  # noqa: E402

duration = 3000
seeds = [1, 2, 3, 4, 5, 6]
outdir = 'sweeps/out/sweetspot'
L2 = placement_seeds(2)
conditions = [C('N600_PD_pvalb_T3b_p180_full', full('pvalb')),
              C('N600_PD_uniform_T3b_p180_full', full('uniform')),
              C('N600_PD_uniform_T3b_p180_full_loc2', full('uniform', extra=L2)),
              cond(600, 'healthy', 'pvalb', 'T1'),
              cond(600, 'healthy', 'uniform', 'T1'),
              cond(600, 'healthy', 'uniform', 'T1', extra=L2, tag='_loc2')]
