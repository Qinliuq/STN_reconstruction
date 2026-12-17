# Sweet spot in the FULL PD state (results/sweetspot_fullPD): the sweet-spot conditions rerun with the PD state of
# results/pd_direction, G1+G2+G3+C2+C1 at c = 0.2 (sweeps/pd_direction_common.package), at 603 cells, 3 s, LFP recorded,
# F3b otherwise unchanged, scale-up rules as sweeps/scaleup_common.py. Healthy runs are the existing sweet-spot runs
# (N600_healthy_{pvalb,uniform}_T1_lfp, and the loc2/loc3 extended-contact and shell runs), reused after the exact
# reproduction check of one seed (label hcheck_..., not picked up by the analysis glob). Nothing retuned.
#   F-P    full PD, measured Pvalb, cortical beta T3b 180 deg           N600_PD_pvalb_T3b_p180_full_lfp
#   F-U    full PD, uniform PV+, T3b 180 deg                            N600_PD_uniform_T3b_p180_full_lfp
#   F-P0   full PD, Pvalb, T3b 0 deg (phase control)                    N600_PD_pvalb_T3b_full_lfp
#   F-PT1  full PD, Pvalb, no cortical beta (correlation kept)          N600_PD_pvalb_T1_full_lfp
#   F-P at placements 2 (seeds 1-3, so that the shell has a seed-matched no-shell partner) and 3 (seed 1), extended
#   contacts; F-P with the low-beta shell at placement 2 (as sweeps/sweetspot_shell.py), seeds 1-3
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pd_direction_common import package  # noqa: E402
from sweetspot_common import HEALTHY, PLACEMENT, cond, lfp_contacts, placement_seeds, sized  # noqa: E402

duration = 3000
seeds = [1, 2, 3]
outdir = 'sweeps/out/sweetspot'
BASE = {'stn_stn_ref_cells': 58, 'cache_efficient': True}
LFP = lfp_contacts(rows=(('mid', 0.5), ('above', 2.0)))
LFPX = lfp_contacts(rows=(('mid', 0.5), ('above', 2.0)), lo=-0.2, hi=1.2)
SHELL = {'lfp_shell': {'width': 0.2, 'stn_input': True}}


def full(placement, phase=180.0, beta=True, extra=None):
    c = package('G1', 'G2', 'G3', 'C2', 'C1', c=0.2, c1_beta=beta)
    if beta:
        c['ctx_motor_beta'] = {'depth_mean': 0.2, 'phase_deg': phase}
    return {**sized(c, 600), **BASE, **PLACEMENT[placement], **(extra or {})}


def C(label, cfg, s=None):
    d = {'label': label, 'group': 'parkinsonian', 'x': 600, 'cfg': cfg}
    if s:
        d['seeds'] = s
    return d


# exact-reproduction check of the reused healthy runs (H-P seed 1): must equal N600_healthy_pvalb_T1_lfp_s1 spike for spike
hc = cond(600, 'healthy', 'pvalb', 'T1', extra=LFP, tag='_lfp')
conditions = [dict(hc, label='hcheck_' + hc['label'], seeds=[1]),
              C('N600_PD_pvalb_T3b_p180_full_lfp', full('pvalb', extra=LFP)),
              C('N600_PD_pvalb_T1_full_lfp', full('pvalb', beta=False, extra=LFP)),
              C('N600_PD_uniform_T3b_p180_full_lfp', full('uniform', extra=LFP)),
              C('N600_PD_pvalb_T3b_full_lfp', full('pvalb', phase=0.0, extra=LFP)),
              C('N600_PD_pvalb_T3b_p180_full_loc2_lfpx', full('pvalb', extra={**LFPX, **placement_seeds(2)})),
              C('N600_PD_pvalb_T3b_p180_full_loc3_lfpx', full('pvalb', extra={**LFPX, **placement_seeds(3)}), s=[1]),
              C('N600_PD_pvalb_T3b_p180_full_loc2_lfpx_shell', full('pvalb', extra={**LFPX, **placement_seeds(2), **SHELL}))]
