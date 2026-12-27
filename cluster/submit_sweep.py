"""Submit a sweep spec to Slurm: one MPI job per run (a killed job loses only that run) and, with metrics, one 1-core
job after it. Runs that already have a _timing.json are skipped. Prints the sbatch commands; --submit sends them.

    python cluster/submit_sweep.py sweeps/scaleup_5400_pilot.py --partition P --account A --env cluster/env.sh \
        --ranks 32 --mem-per-rank 2G --time 01:00:00 --tag _r32 --no-metrics [--submit]

Partition and account have no default. --env is a file with the cluster's module / environment commands (cluster/README.md).
"""
import argparse
import os
import shlex
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
os.chdir(ROOT)
sys.path.insert(0, 'src')
import sweep  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('spec')
ap.add_argument('--partition', required=True)
ap.add_argument('--account', required=True)
ap.add_argument('--env', required=True, help='file sourced in the job (modules, python environment)')
ap.add_argument('--ranks', type=int, required=True)
ap.add_argument('--mem-per-rank', required=True, help='e.g. 2G')
ap.add_argument('--time', required=True, help='wall time per run, HH:MM:SS')
ap.add_argument('--nodes', type=int, default=1)
ap.add_argument('--launcher', default='', help='default: mpiexec -n RANKS; e.g. "srun --mpi=pmix"')
ap.add_argument('--only', nargs='*', help='run names (<label>_s<seed>) to submit; default all')
ap.add_argument('--tag', default='', help='suffix of the output folder (e.g. one per rank count)')
ap.add_argument('--no-metrics', action='store_true')
ap.add_argument('--metrics-mem', default='12G')
ap.add_argument('--metrics-time', default='01:00:00')
ap.add_argument('--submit', action='store_true')
a = ap.parse_args()
if not os.path.isfile(a.env):
    sys.exit(f'{a.env} not found (see cluster/README.md)')

spec = sweep.load_spec(a.spec)
spec['outdir'] += a.tag
runs = [(c, s, sweep.run_dir(spec, c['label'], s)) for c in spec['conditions'] for s in c.get('seeds', spec['seeds'])]


def sbatch(args):
    print(shlex.join(['sbatch', *args]))
    if not a.submit:
        return 'JOBID'
    return subprocess.run(['sbatch', '--parsable', *args], check=True, capture_output=True, text=True).stdout.strip().split(';')[0]


for c, s, d in runs:
    name = os.path.basename(d)
    if a.only and name not in a.only:
        continue
    if os.path.exists(os.path.join(d, 'model_output_timing.json')):
        print('# done:', name)
        continue
    os.makedirs(d, exist_ok=True)
    sweep.write_cfg(spec, c, s, d)
    base = ['-p', a.partition, '-A', a.account]
    env = f'ALL,RUN_DIR={d},STN_ENV={a.env}'
    job = sbatch([*base, '-J', name, '-N', str(a.nodes), '-n', str(a.ranks), '-c', '1', f'--mem-per-cpu={a.mem_per_rank}',
                  '-t', a.time, '-o', f'{d}/slurm.log', f'--export={env},STN_LAUNCHER={a.launcher}', 'cluster/run_mpi.sbatch'])
    if not a.no_metrics:
        sbatch([*base, '-J', f'{name}_metrics', '-N', '1', '-n', '1', f'--mem={a.metrics_mem}', '-t', a.metrics_time,
                '-o', f'{d}/metrics.log', f'--dependency=afterok:{job}', '--kill-on-invalid-dep=yes', f'--export={env}',
                'cluster/metrics.sbatch'])
if not a.submit:
    print('# nothing submitted (add --submit)')
