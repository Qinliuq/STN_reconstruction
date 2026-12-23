# Check 2: synapse placement, volley troughs and T-type de-inactivation (2026-12-09)

No model changes. Cell: Gillies & Willshaw SThcell. It has a soma (L 18.8 µm, diam 18.3 µm) and 34 dendritic sections in 2 trees. Midpoint path distances from the soma: 4 sections < 50 µm, 6 at 50–150 µm, 24 at 150–300 µm (max 287 µm).

## Current placement (`src/stn_inputs.py`, `src/netParams.py`)

| input | PV+ cells | PV− cells | synapse |
|---|---|---|---|
| cortex | soma (0.5), one synapse | soma (0.5) | `glut` Exp2Syn, e 0 mV, 1/5 ms |
| GPe | one synapse at the midpoint of **each of the 34 dendritic sections**; each arrival goes to one at random. By section count: 12 % < 50 µm, 18 % at 50–150 µm, **71 % at 150–300 µm (distal)**; no somatic synapse | soma (0.5), one synapse | Exp2Syn, e −85 mV, 2/8 ms |
| STN→STN | soma (netpyne default; no `sec` given) | soma | `glut` |

So for PV+ cells the placement is the reverse of the anatomy brief: cortex on the soma, GPe mostly distal. For PV− cells, both inputs are on the soma.

## Volley troughs in the F2c PD runs (seed 1, 95 trains, sustained beta)

Recording-only reruns of F2c_PD_sustained_s1 (10 s) and F2c_healthy_s1 (3 s) record somatic Vm, somatic T availability (CaT `s`) and Vm at one distal dendrite (287 µm), every 0.5 ms (`record_run.py`). **Spikes are identical to the original runs** (12086 / 2531). Analysis: `volley_troughs.py` → `volleys.csv`, `cells.csv`. "Largest volleys" means the 10 largest local maxima per cell (≥ 25 ms apart) of the summed GPe conductance, all above that cell's 99th percentile. The control is the same windows at 200 random times per cell.

Median [10th, 90th percentile]:

| | peak summed g (nS) | somatic Vm min (mV) | distal Vm min (mV) | T availability s, max | ≥ 3 spikes ≤ 30 ms after trough |
|---|---|---|---|---|---|
| PD, PV+, largest volleys | 1.57 [1.51, 1.74] | −69.6 [−70.2, −65.2] | −62.9 | 0.0155 [0.0145, 0.0166] | 0 of 120 |
| PD, PV+, random windows | 0.88 | −69.7 [−70.1, −68.8] | −62.5 | 0.0153 | 0 of 2400 |
| PD, PV−, largest volleys | 1.21 [1.16, 1.31] | −62.8 [−69.6, −60.3] | −63.5 | 0.0176 [0.0157, 0.0202] | 0 of 460 |
| PD, PV−, random windows | 0.69 | −68.1 [−69.7, −60.1] | −63.3 | 0.0174 | 0 of 9200 |
| healthy, PV+, largest volleys | 2.00 | −69.6 | −63.2 | 0.0159 | 0 of 69 |
| healthy, PV−, largest volleys | 1.53 | −62.7 | −64.2 | 0.0202 | 0 of 263 |

Whole run, per cell (PD):
- The soma never goes below −70.4 mV (PV+) or −70.2 mV (PV−), which is the spike after-hyperpolarisation.
- The longest time continuously below −65 mV is 4.5 ms, and below −70 mV it is ≤ 1 ms.
- Maximum s is 0.017 (PV+) and 0.022 (PV−); the isolated spontaneous mean is 0.014–0.017.

**The largest GPe volleys produce no somatic hyperpolarisation beyond the spike after-hyperpolarisation.** Troughs and T de-inactivation during volleys are the same as at random times, and no volley is followed by a rebound-like burst. The distal dendrite (where most PV+ GPe synapses sit) does not hyperpolarise either: −63 mV at volleys and at random times.

## What produces the rebound in isolation (`rebound_isolated.py` → `rebound_isolated.csv`)

Isolated cells (no synaptic input, F2c channel settings, K_ATP off), firing spontaneously: PV+ 22 Hz, PV− 4 Hz. A somatic hyperpolarising current step starts at 1000 ms. A rebound burst is ≥ 3 spikes within 30 ms of release; for PV+ the first ISI must also be < ½ the spontaneous median ISI (45 ms). For PV−, spontaneous firing is too sparse for a median ISI, so the spike count alone is used.

Smallest step giving a rebound burst:

| step duration | PV+: trough (mV) / s at release | PV−: trough (mV) / s at release |
|---|---|---|
| 25 ms (≈ half a beta cycle) | **none**, even at −0.5 nA (trough −104 mV, s 0.14) | none (to −104 mV) |
| 50 ms | only at −0.5 nA: −104 mV / 0.29 | none (to −104 mV) |
| 100 ms | −0.06 nA: **−66 mV / 0.034** | −0.20 nA: **−81 mV / 0.18** |
| 300 ms | −0.06 nA: −69 mV / 0.028 | −0.15 nA: −77 mV / 0.12 |

Network volleys reach s 0.015–0.02 and no somatic hyperpolarisation, with each volley lasting about one beta half-cycle (≈ 25 ms). PV+ cells in isolation need a hyperpolarisation lasting about 100 ms, reaching about −66 mV (s ≈ 0.03). With E_GABA at −85 mV, a GABA conductance cannot drive the soma to the −104 mV needed for a 25–50 ms rebound. So in this cell model, beta-cycle-length inhibition cannot trigger a PV+ rebound at any conductance, and only pauses of about 100 ms or longer can.

## Why the volleys are so small: total GPe conductance

Per-arrival weights (logged, seed 1):

| state | PV+ (nS) | PV− (nS) |
|---|---|---|
| F2c healthy | 0.037 | 0.028 |
| F2c PD (×1.45 synapse scale) | 0.053 | 0.041 |
| F | 1.07 | 1.09 |

Baufreton 2009 measured a unitary GP→STN conductance of 6.82 nS. Mean summed GPe conductance per cell:
- model: 1.12 nS healthy, 0.68 nS PD;
- **my arithmetic** from data: 95 inputs × 33.7 Hz × 6.82 nS × 12.7 ms (area of the peak-normalised 2/8 ms kernel) ≈ 280 nS healthy, ≈ 120 nS at 14.1 Hz.

**The model's total GPe inhibition is about two orders of magnitude below that estimate.** It was inherited from the v3 connectivity: F2 fixed each cell's total to F's, and F's weights were never data-scaled. The estimate ignores short-term depression of GP→STN synapses and in-vivo shunting, so it is an upper bound, not a target.

## Consequence for F3 as specified

F3 keeps total conductances fixed. Moving GPe synapses to the soma or proximal dendrites at the current total (peak volley about 1.2–1.6 nS) is very unlikely to produce rebound. The PV+ rebound needs about −66 mV held for about 100 ms; as a rough current equivalent, that is about 3 nS of GABA sustained for 100 ms, about twice the current peak, held four times longer. At beta-cycle durations no GABA conductance suffices in this cell model, as shown above. I have not run F3. You may want to decide whether F3 should keep totals fixed, or whether the GPe total should first be set from data, before any placement change.
