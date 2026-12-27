# Running the network on a Slurm cluster (MPI)

How the MPI build works and what it supports: header of `src/parallel.py`. One run by hand:

```
mpiexec -n 32 python src/init.py -mpi simConfig=<run dir>/cfg_run.py netParams=src/netParams.py
```

**Once per cluster**

1. Write `cluster/env.sh` (git-ignored) with the site's own commands: load Python, a compiler and an MPI library, and
   activate a Python environment. The repo has no defaults for these.
2. In that environment: `pip install neuron==9.0.2 netpyne==1.1.1 scipy pandas matplotlib`, and build mpi4py against the
   loaded MPI: `pip install --no-binary=mpi4py mpi4py`. If NEURON does not find the MPI library, set `MPI_LIB_NRN_PATH`
   to its `libmpi.so` in `env.sh`.
3. `nrnivmodl mod` in the repo root.

**Submitting**: `cluster/submit_sweep.py` sends one MPI job per run plus a 1-core metrics job. It prints the commands and
sends them only with `--submit`. Partition, account, ranks, memory per rank and wall time are required arguments.

- `run_mpi.sbatch`: a failed or timed-out run is requeued once, then leaves `FAILED` in its run folder.
- `metrics.sbatch`: `cell_check.json` (silent cells, cells below 1 Hz) and the usual `model_output_metrics.json`.
- `model_output_timing.json` in each run folder: wall time per phase, peak memory and MPI wait time over ranks.
