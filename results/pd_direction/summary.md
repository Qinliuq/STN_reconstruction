# PD direction: rate and bursting up, with the measured synaptic changes in

**Goal.** Build a PD condition where STN firing rate and bursting both rise from healthy in every seed, with the
measured dopamine-loss synaptic changes included. Normalised beta and synchrony must also rise (a constraint).
**Pass** = rate, burst rate, burst fraction, normalised beta and synchrony all up in every seed, against the matched
healthy run (same input seeds). Sizes are reported, not gated. Nothing in the healthy state was retuned.

**Model.** F3b (`src/configs.py`), open-loop GPe, 58 cells, 3 s, seeds 1-5 (input seeds: cortex s, GPe 100 + s).
Healthy = F3b healthy, all PD components off: 13.05 Hz (inside 8-20 Hz), burst fraction 0.054.

**Burst detector** (`network_metrics.find_bursts`, unchanged): a run of >= 3 spikes with every ISI < 20 ms, flanked on
both sides by pauses longer than 3 x the run's mean intra-run ISI. A burst counts if its first spike is at >= 500 ms.
Burst rate = bursts per s per cell (mean over cells). Burst fraction = share of all spikes that are in bursts.

## PD components (each a cfg switch; all off in healthy)

| key | switch | value | basis |
|---|---|---|---|
| G1 | `gpe_state 'parkinsonian'`, `gpe_duty 'sustained'`, beta depth 0.549, synapse scale 1.0 | GP-TI 33.7 -> 14.1 Hz, beta-patterned | Mallet 2008a |
| G2 | `gpe_params['synapse_scale']` | x1.45 | Fan 2012; Chu 2015 |
| G3 | `cfg.gpe_release_scale` (new) | U x1.5 **and** rested amplitude x1.5 | Baufreton & Bevan 2008 |
| C1 | `cfg.ctx_motor_beta` (T3b, depth mean 0.2, 180 deg) + `cfg.ctx_corr {'c': c}` (new) | c = 0.1, 0.2, 0.4 | Mallet 2008a; cortical beta synchrony |
| C2 | `cfg.ctx_syn_scale` (new) | conductance per arrival x0.7 | Chu 2017 |
| C3 | configuration `F3b_C3` | cortical arrival rate x1.3 | sensitivity only |
| I1 | configuration `F3b_I1` (K_ATP 6.5e-6 S/cm2, k_Ca 20 uM, as `results/pd_state_E` phase C) | PD only | McIver 2019 |

Specs: `sweeps/pd_direction_common.py` (`package()` builds each PD cfg from component keys), `sweeps/pd_direction_step*.py`.

**Additions and modelling choices not in the component table, with reasons:**
- **G3 scales the rested amplitude with U.** In `mod/Exp2SynD.mod` an event's amplitude is w x R (U sets only how much
  each event depletes). Raising release probability raises the first-IPSC amplitude as well as depression, so G3
  multiplies both U and the unitary conductance by 1.5. Raising U alone would have *lowered* delivered inhibition.
- **C1 correlation is a multiple-interaction process** (Kuhn et al. 2003). Each arrival of a cell's existing cortical
  stream becomes a mother event with probability 1/(N c) (N = 100 trains), and each mother event is copied, at the
  same time, to Binomial(N, c) distinct trains of that cell. Every train keeps its mean rate, and any two trains have
  zero-lag count correlation c. The correlation is within a cell. Cells share input only through the existing cortical
  assemblies (unchanged from healthy) and the shared beta phase. The beta part is T3b at 180 deg to the GPe (cortex in
  phase with STN firing, the GPe trough), depth graded by motor territory with mean 0.2.
- **No other additions were needed** (step 1 passes, so step 2 was not run).

## Step 1: factorial core (5 seeds)

Means over seeds; "up" = seeds with PD > healthy. Conductances are mean delivered conductance per cell (nS): GPe after
depression, cortex = arrivals x conductance per arrival x kernel area.

| package | rate (Hz) | burst rate (/s) | burst frac | norm beta | sync | g GPe | g ctx | pass |
|---|---|---|---|---|---|---|---|---|
| healthy | 13.05 | 0.21 | 0.054 | 0.020 | 0.011 | 8.76 | 5.98 | - |
| G1 | 25.11 (5/5 up) | 0.56 (5/5) | 0.077 (5/5) | 0.180 (5/5) | 0.112 (5/5) | 8.26 | 5.98 | **yes** |
| G1+G2 | 8.38 (0/5) | 0.10 (0/5) | 0.040 (0/5) | 0.305 (5/5) | 0.054 (5/5) | 11.97 | 5.98 | no |
| G1+G2+G3 | 7.55 (0/5) | 0.10 (0/5) | 0.041 (0/5) | 0.316 (5/5) | 0.049 (5/5) | 12.38 | 5.98 | no |
| G1+G2+G3+C2 | 2.49 (0/5) | 0.03 (0/5) | 0.037 (0/5) | 0.348 (5/5) | 0.018 (5/5) | 12.38 | 4.19 | no; 8-13 cells < 1 Hz per seed (fail) |
| ... +C1, c = 0.1 | 15.12 (5/5) | 1.22 (5/5) | 0.259 (5/5) | 0.184 (5/5) | 0.056 (5/5) | 12.38 | 4.16 | **yes** |
| ... +C1, c = 0.2 | 20.92 (5/5) | 2.37 (5/5) | 0.371 (5/5) | 0.117 (5/5) | 0.047 (5/5) | 12.38 | 4.16 | **yes** |
| ... +C1, c = 0.4 | 27.80 (5/5) | 3.83 (5/5) | 0.473 (5/5) | 0.068 (5/5) | 0.035 (5/5) | 12.38 | 4.15 | **yes** |

PD / healthy per seed, smallest to largest: c = 0.1: rate x1.13-1.18, burst rate x4.8-7.1, burst fraction x4.1-6.1;
c = 0.2: rate x1.56-1.63, burst rate x9.8-12.7, burst fraction x6.0-8.1.

Other readouts (means): intraburst rate 76 Hz healthy, 86-94 Hz with healthy cortex, 121-132 Hz with C1; spikes per
burst 3.1-3.4 everywhere; CV 0.79 healthy, 0.70-0.81 with healthy cortex, 1.02-1.12 with C1; PPC to the GPe beta phase
0.17-0.29 with healthy cortex, 0.07-0.19 with C1 (healthy, scored on the same seed's G1 phase series: -0.001).

**Which component flips rate and burst rate.**
- **G2 flips them down.** It raises delivered GPe conductance from 8.3 to 12.0 nS (1.37x healthy's 8.8). Depression
  makes delivered inhibition nearly independent of GP-TI rate, so the 33.7 -> 14.1 Hz drop barely lowers it, and the
  x1.45 scale lands on top.
- **G3 changes almost nothing** (12.0 -> 12.4 nS). With recovery at 17.3 s, a depressed train delivers about
  w x rate / (1 + U x rate x tau_rec), which is close to w / (U x tau_rec). Scaling w and U together cancels.
- **C2 pushes rate further down** (cortical conductance 6.0 -> 4.2 nS) and fails on its own terms: 8-13 cells per seed
  below 1 Hz.
- **C1 flips both back up, at every c tested.** It leaves the mean cortical conductance where C2 put it (4.16 nS), so
  the flip is not more mean drive. What C1 changes is the *variance*. Correlated trains arrive as volleys: at c = 0.2 a
  mother event hits about 20 trains at once (about 7 nS within a millisecond). Shot-noise variance scales by
  1 + (N - 1) c, i.e. x10.9, x20.8 and x40.6 at c = 0.1, 0.2 and 0.4 (SD x3.3, x4.6 and x6.4). Large, brief excitatory
  transients drive the cell through threshold in short high-frequency runs: intraburst rate rises to 121-132 Hz and
  CV to about 1.1. Mean rate and bursting rise together, against 1.4x healthy inhibition.
- **The constraint holds.** Normalised beta and synchrony stay up in every seed, in every package. Normalised beta
  falls as c rises (0.18, 0.12, 0.07, vs 0.02 healthy): correlated cortical volleys are not beta-locked, so they add
  spikes that dilute the per-spike beta locking.

So the main hypothesis holds in this model. The measured GPe->STN strengthening reverses the rate only while cortex is
healthy. With PD cortex (correlated, beta-modulated, at the same mean rate), the full set of measured synaptic changes
gives rate and bursting up in every seed.

## Step 2: not needed

Step 1 passes (the fullest package, at c = 0.1, 0.2 and 0.4), so no candidate mechanism was added. The GPe
pause-structure switch (`gpe_params['pause_deg']`, `src/gpe_openloop.py`) was written in case it was needed. It stays
off and untested.

## Step 3: leave-one-out on G1+G2+G3+C2+C1 (c = 0.2)

Running.
