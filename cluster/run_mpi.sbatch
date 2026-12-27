#!/bin/bash
# One network run over MPI, then nothing else: the run's spikes, LFP and timing are written when it ends.
# Do not call directly: cluster/submit_sweep.py sets partition, account, ranks, memory, wall time and these variables:
#   RUN_DIR (holds cfg_run.py), STN_ENV (file sourced for modules / environment), STN_LAUNCHER (e.g. "srun --mpi=pmix")
# Retry: a failed or timed-out job is requeued once; the second time it leaves $RUN_DIR/FAILED and stops.
#SBATCH --signal=B:USR1@120
#SBATCH --requeue
#SBATCH --open-mode=append
set -u
cd "$SLURM_SUBMIT_DIR"
[ -n "${STN_ENV:-}" ] && source "$STN_ENV"
export MPLBACKEND=Agg OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

give_up_or_requeue() {
    if [ "${SLURM_RESTART_COUNT:-0}" -lt 1 ]; then
        echo "$(date -u) $1: requeueing once"; scontrol requeue "$SLURM_JOB_ID"; sleep 60
    fi
    echo "$(date -u) $1, second attempt" | tee "$RUN_DIR/FAILED"; exit 1
}
trap 'kill "$pid" 2>/dev/null; give_up_or_requeue "wall time reached"' USR1

echo "$(date -u) job $SLURM_JOB_ID attempt $((${SLURM_RESTART_COUNT:-0} + 1)): $SLURM_NTASKS ranks on $SLURM_JOB_NODELIST, $RUN_DIR"
${STN_LAUNCHER:-mpiexec -n $SLURM_NTASKS} python src/init.py -mpi simConfig="$RUN_DIR/cfg_run.py" netParams=src/netParams.py \
    > "$RUN_DIR/run.log" 2>&1 &
pid=$!
wait "$pid"; code=$?
# the timing file is written last, so it marks a complete run
if [ "$code" -ne 0 ] || [ ! -s "$RUN_DIR/model_output_timing.json" ]; then
    tail -n 20 "$RUN_DIR/run.log"; give_up_or_requeue "exit code $code"
fi
rm -f "$RUN_DIR/FAILED"
echo "$(date -u) done"
