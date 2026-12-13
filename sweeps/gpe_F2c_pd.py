# Configuration F2c PD runs, 10 s, seeds 1-8: 95 trains x {sustained, patient episodes}; 57 / 130 trains sustained;
# 95 trains sustained at depth 1.0 (sensitivity bound, ~70 % coherent pairs, not the main input).
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 10000
seeds = [1, 2, 3, 4, 5, 6, 7, 8]
outdir = 'sweeps/out/gpe_F2c'
D = configs.F2C_PD_DEPTH


def pd(c, duty, depth):
    return {**configs.overrides(c), 'gpe_state': 'parkinsonian', 'gpe_duty': duty, 'gpe_params': {'beta_depth': depth},
            'save_gpe_arrivals': True}


conditions = [
    {'label': 'F2c_PD_sustained', 'group': 'parkinsonian', 'x': 0, 'cfg': pd('F2c', 'sustained', D)},
    {'label': 'F2c_PD_episodes', 'group': 'parkinsonian', 'x': 1, 'cfg': pd('F2c', 'episodes', D)},
    {'label': 'F2c_N57_PD_sustained', 'group': 'parkinsonian', 'x': 2, 'cfg': pd('F2c_N57', 'sustained', D)},
    {'label': 'F2c_N130_PD_sustained', 'group': 'parkinsonian', 'x': 3, 'cfg': pd('F2c_N130', 'sustained', D)},
    {'label': 'F2c_PD_sustained_fulldepth', 'group': 'parkinsonian', 'x': 4, 'cfg': pd('F2c', 'sustained', 1.0)},
]
