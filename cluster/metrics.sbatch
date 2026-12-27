#!/bin/bash
# After a run (one core): network metrics (src/network_metrics.py) and the silent / < 1 Hz check. RUN_DIR as in run_mpi.sbatch.
set -eu
cd "$SLURM_SUBMIT_DIR"
[ -n "${STN_ENV:-}" ] && source "$STN_ENV"
export MPLBACKEND=Agg OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python cluster/check_run.py "$RUN_DIR"
python src/network_metrics.py "$RUN_DIR"
