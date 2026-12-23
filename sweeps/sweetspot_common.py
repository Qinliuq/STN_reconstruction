# Sweet-spot test (results/sweetspot): does ABSOLUTE beta output (raw beta cross-power, nu*m) peak in the axis interior
# where PV+ density is highest? Tests Jeon et al. 2022's hypothesis (Fig. S9) that cellular composition (S2/S3) and
# connectivity (S4) of the dorsolateral/middle STN shape the DBS sweet spot.
# Model: F3b, GPe->STN PD synapse scale x1.0, scale-up rules exactly as sweeps/scaleup_common.py. Nothing retuned.
# Every condition is labelled with: N, state, PV+ placement, cortical topography (and density profile for S5).
#   placement 'skew'    configuration D's skew-normal PV+ placement (cfg.pvp_placement 'gradient', the default)
#   placement 'pvalb'   measured Jeon 2022 Fig. 7H Pvalb fraction profile (cfg.pvp_placement 'profile', the
#                       digitised profile of drive-topography condition 2b, params/drive_topography.json)
#   placement 'uniform' PV+ share of every bin = 20% (cfg.pvp_placement 'uniform')
#   topography 'T1'     uniform cortical arrival rate (F3b default); 'T3' motor-territory hyperdirect (configs 'F3b_T3')
# PV+ fraction 20% in every condition; cells per bin unchanged (0.3/0.7/1/.../0.7/0.3) except S5.
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'src'))
import configs  # noqa: E402
from scaleup_common import HEALTHY, PD, sized  # noqa: E402

_P = json.load(open(os.path.join(HERE, '..', 'params', 'drive_topography.json')))
PLACEMENT = {'skew': {}, 'pvalb': dict(_P['placements']['pvalb']['cfg']), 'uniform': {'pvp_placement': 'uniform'}}
TOPO = {'T1': {}, 'T3': configs.overrides('F3b_T3')}
# T3b (replaces S4/T3): uniform total cortical arrival rate (T1, as F3b); in PD only, beta modulation of the motor-
# territory component, depth d_i = D T_motor(x_i), population mean 0.2 (the earlier PD cortical value,
# cortical_arrivals_v2 'parkinsonian'), on the GPe's 20.5 Hz common phase. Healthy cortex unchanged (= T1).
T3B_PD = {'ctx_motor_beta': {'depth_mean': 0.2}}
# T3b at 180 deg (the main T3b condition): cortical beta at the GPe trough, i.e. cortex in phase with STN firing. GPe
# (GP-TI) fires antiphase to STN and STN fires near the cortical beta peak (Mallet et al. 2008, 2012). The 0 deg runs
# (labels ..._T3b_lfp, cortex peaking with GPe inhibition) are kept as the anti-physiological control.
T3B_PD180 = {'ctx_motor_beta': {'depth_mean': 0.2, 'phase_deg': 180.0}}
SIZE = (850, 850, 100)  # cfg.sizeX/Y/Z (um); axis = (xnorm + ynorm) / 2, so contacts on the diagonal sit at axis f


def lfp_contacts(step=0.1, rows=(('mid', 0.5),), lo=0.0, hi=1.0):
    """LFP proxy contacts (NetPyNE recordLFP, line-source): one row along the model axis at `step` spacing, axis
    lo..hi (default 0..1; the 'soft boundary' runs use -0.2..1.2, i.e. 0.2 beyond both ends, where there are no
    cells), on the diagonal x = y = f * size, at depth z = zfrac * sizeZ for each row (zfrac 0.5 = mid-slab)."""
    f = [round(lo + i * step, 6) for i in range(int(round((hi - lo) / step)) + 1)]
    pts, ax, row = [], [], []
    for name, zf in rows:
        for v in f:
            pts.append([v * SIZE[0], v * SIZE[1], zf * SIZE[2]]); ax.append(v); row.append(name)
    return {'recordLFP': pts, 'lfp_contact_axis': ax, 'lfp_contact_row': row, 'recordStep': 0.25}


def cond(n, state, placement='skew', topo='T1', extra=None, tag=''):
    base = HEALTHY if state == 'healthy' else PD
    if topo in ('T3b', 'T3b180'):  # healthy T3b == healthy T1 by construction (at either phase)
        pd_ = T3B_PD180 if topo == 'T3b180' else T3B_PD
        c = {**sized(base, n), **PLACEMENT[placement], **(pd_ if state == 'PD' else {}), **(extra or {})}
    else:
        c = {**sized(base, n), **TOPO[topo], **PLACEMENT[placement], **(extra or {})}
    # T3b180 is labelled T3b_p180 so that analysis can map it to the T3b family (RUN_RE topology T\d[a-z]?)
    label = f'N{n}_{state}_{placement}_{"T3b_p180" if topo == "T3b180" else topo}{tag}'
    return {'label': label, 'group': 'healthy' if state == 'healthy' else 'parkinsonian', 'x': n, 'cfg': c,
            'placement': placement, 'topo': topo}


# Placement seeds (results/sweetspot, "placement seeds"): cell positions and PV+ assignment (seeds['loc']) and the
# STN-STN wiring (seeds['conn']) together. Placement p uses loc = p, conn = 3 + p, so p = 1 is the network of every
# earlier run (loc 1, conn 4); stim and cell seeds stay at NetPyNE's default 1. Input seeds vary as before.
def placement_seeds(p):
    return {'seeds': {'conn': 3 + p, 'stim': 1, 'loc': p, 'cell': 1}}
