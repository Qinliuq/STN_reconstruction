# Step 0: MPI, reproducibility and a provisional cost

**Status.** The MPI path works and is exact. The 32 / 64-rank pilot has **not** been run: it needs the cluster. The cost
below comes from 5,400-cell runs of 40 ms on a 4-core container and is provisional until the pilot. Step 2 not started.

## 1. Reproducibility: exact

Seed 1, 1 s, LFP on, conditions H-P and F-P of `results/sweetspot_fullPD` (600 cells with the measured Pvalb placement; the
skew-normal placement gives 603). Reference: the original serial code (commit b30eb8f), not the modified one.

| state | spikes, serial | spikes, 16 ranks | spike times and cells | other saved arrays | LFP, largest difference |
|---|---|---|---|---|---|
| healthy | 10134 | 10134 | identical | identical | 7e-8 mV (of 0.39) |
| full PD | 13308 | 13308 | identical | identical | 7e-8 mV (of 0.25) |

- The LFP difference is the rounding of a sum over ranks. LFP does not feed back on the cells.
- The final code was rechecked at 58 cells (full PD, 0.7 s): serial and 3 ranks are both identical to the original code.
- This container (NEURON 9.0.2, NetPyNE 1.1.1) also reproduces the published 58-cell healthy run, 33 of 33 readouts.
- Check any pair of runs with `cluster/compare_runs.py`.

## 2. What had to change for MPI and for 5,400 cells (`src/parallel.py`)

None of this changes a parameter. Serial runs keep their old path.

| problem | handling |
|---|---|
| The code was single-process: GPe, metrics and logs assumed that every cell is local | `-mpi` switch; every random number depends on seed and cell index, never on the rank |
| GPe trains and synapse sites come from one shared random stream | every rank draws the full stream and keeps its own cells (about 10 s per simulated second) |
| NetPyNE's STN-STN rule builds two Python dicts of all 29 million pairs on every rank | same random stream read row by row with numpy: 1 s |
| 26 million cortical arrivals (3 s) as Python lists on every rank, each sent to all ranks | generated on rank 0, each rank receives its own cells' arrivals and plays them locally |
| Drawing 10^6 synapse sites one by one | vectorised, same stream: 17x faster, 6000 of 6000 site lists identical |
| Gathering all cell objects to rank 0 | only spikes, LFP and the logged arrays are gathered |
| Metrics would keep all ranks waiting | separate 1-core job (`cfg.metrics_in_run = False`); about 1 GB and 1 min in a synthetic test |

LFP needed no change: 22 contacts (0.1 spacing, two rows), each rank sums its own cells.

## 3. Network at 5,400 cells

`pop_order` 5400 with measured Pvalb gives 5,400 cells (1,080 PV+, 4,320 PV-), STN-STN in-degree 5.66 (5.63 at 600
cells), 175 cortical assemblies and 1,600 cortical arrivals/s per cell.

**GPe groups.** The task lists 48 groups. The earlier runs used the default 12, and `sweeps/scaleup_5400.py` keeps 12 so
that only size changes. In this configuration (95 independent trains per cell) groups are bookkeeping: their number shifts
the random draws, like a new seed, and changes no input statistic.

## 4. Provisional cost (`timing_local.csv`)

Measured on 4 ranks: 10,440 (healthy) and 10,590 (PD) core-seconds per simulated second, 1.9-2.0 per cell, the same per
cell as at 600 cells. Solver time differs by under 1% between ranks. Memory is about 0.3 GB per rank plus 1.7 MB per cell.

| | 32 ranks | 64 ranks |
|---|---|---|
| wall time per simulated second (estimate) | 5.6 min | 2.9 min |
| one 3 s run, with setup (estimate) | 17 min | 9 min |
| memory per rank (estimate; rank 0 about 2 GB more) | 0.6 GB | 0.45 GB |
| **Step 2, 7 runs (estimate)** | **65 core-hours** | **68 core-hours** |

These assume perfect scaling of the per-cell work and cores as fast as this container's. Fully packed nodes are often
slower, so plan for **65-100 core-hours**. The pilot itself should take about 8-12 core-hours.

## 5. Running the pilot

Set up `cluster/env.sh` first (`cluster/README.md`), then once for 32 and once for 64 ranks:

```
python cluster/submit_sweep.py sweeps/scaleup_5400_pilot.py --partition <P> --account <A> --env cluster/env.sh \
    --ranks 32 --mem-per-rank 2G --time 00:30:00 --tag _r32 --no-metrics --submit
```

Results: `sweeps/out/scaleup_5400_pilot_r32/*/model_output_timing.json`. The batch script's success, failure and
timeout paths were tested with stubbed Slurm commands only, not on a real scheduler.
