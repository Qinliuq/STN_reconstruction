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


def cond(n, state, placement='skew', topo='T1', extra=None, tag=''):
    base = HEALTHY if state == 'healthy' else PD
    c = {**sized(base, n), **TOPO[topo], **PLACEMENT[placement], **(extra or {})}
    label = f'N{n}_{state}_{placement}_{topo}{tag}'
    return {'label': label, 'group': 'healthy' if state == 'healthy' else 'parkinsonian', 'x': n, 'cfg': c,
            'placement': placement, 'topo': topo}
