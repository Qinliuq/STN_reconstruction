# PD direction (results/pd_direction): F3b healthy vs PD packages built from switchable components. Healthy = F3b healthy
# (all components off). Nothing retuned; open-loop GPe unless a package says otherwise.
#   G1  GP-TI 33.7 -> 14.1 Hz, beta-patterned, sustained (the F3b PD GPe), synapse scale 1.0 (Mallet 2008a)
#   G2  GPe->STN synapse scale x1.45 (Fan 2012; Chu 2015)
#   G3  GPe->STN release probability x1.5, rested amplitude x1.5 (Baufreton & Bevan 2008)
#   C1  PD cortex: motor-territory beta on the GPe common phase at 180 deg, T3b depth (mean 0.2), plus within-cell
#       train correlation c (MIP, same mean rate) (Mallet 2008a; cortical beta synchrony in PD)
#   C2  cortico-STN conductance per arrival x0.7 (Chu 2017)
#   C3  cortical arrival rate x1.3 (sensitivity only)
#   I1  K_ATP (stress test; McIver 2019 via results/pd_state_E)
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

G2_SCALE, G3_SCALE, C2_SCALE = 1.45, 1.5, 0.7
T3B = {'depth_mean': 0.2, 'phase_deg': 180.0}
HEALTHY = {**configs.overrides('F3b'), 'gpe_state': 'healthy'}


def package(*comps, c=0.2, base='F3b', extra=None):
    """PD cfg for a set of component keys ('G1', 'G2', 'G3', 'C1', 'C2', 'C3', 'I1'). G1 is the PD GPe and is needed
    for every PD package (the GPe state switch); without it the GPe stays healthy."""
    comps = set(comps)
    name = 'F3b_I1' if 'I1' in comps else ('F3b_C3' if 'C3' in comps else base)
    if {'I1', 'C3'} <= comps:
        raise ValueError('I1 and C3 together need their own configuration')
    cfg = {**configs.overrides(name)}
    if 'G1' in comps:
        cfg.update({'gpe_state': 'parkinsonian', 'gpe_duty': 'sustained',
                    'gpe_params': {'beta_depth': configs.F2C_PD_DEPTH, 'synapse_scale': G2_SCALE if 'G2' in comps else 1.0}})
    elif 'G2' in comps:
        raise ValueError('G2 is defined on the PD GPe (G1)')
    else:
        cfg['gpe_state'] = 'healthy'
    if 'G3' in comps:
        cfg['gpe_release_scale'] = G3_SCALE
    if 'C2' in comps:
        cfg['ctx_syn_scale'] = C2_SCALE
    if 'C1' in comps:
        if 'G1' not in comps:
            raise ValueError('C1 is phase-locked to the PD GPe beta (G1)')
        cfg['ctx_motor_beta'] = dict(T3B)
        cfg['ctx_corr'] = {'c': c}
    return {**cfg, **(extra or {})}


def label(*comps, c=None, tag=''):
    s = '+'.join(comps) if comps else 'healthy'
    return s + (f'_c{c:g}' if c is not None else '') + tag
