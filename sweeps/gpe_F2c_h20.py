# Configuration F2c healthy, 20 s, 95 trains, seeds 1-8: PPC reference (scored against the same seed's PD phase series).
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
import configs  # noqa: E402

duration = 20000
seeds = [1, 2, 3, 4, 5, 6, 7, 8]
outdir = 'sweeps/out/gpe_F2c'
conditions = [{'label': 'F2c_healthy20', 'group': 'healthy', 'x': 0, 'cfg': configs.overrides('F2c')}]
