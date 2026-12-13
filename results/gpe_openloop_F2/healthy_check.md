# Configuration F2: healthy check (2026-12-08). STOP RULE TRIGGERED, PD runs not started

8 input seeds, 3 s, healthy GPe (independent Poisson GP-TI trains at 33.7 Hz), compared per seed with F_healthy.
Each cell's total GPe weight is F's by construction: mean GPe conductance 1.121 nS (F2) vs 1.128 nS (F); per-cell
delivered conductance per second 95.8 vs 96.0 nS/s in the seed-1 smoke test.

| trains per cell | PV+ (Hz) F → F2 | PV− (Hz) F → F2 | all (Hz) F → F2 | per-seed range, all |
|---|---|---|---|---|
| 95 | 40.58 → 35.08 (−13.6 %) | 18.93 → 14.57 (−23.1 %) | 23.41 → 18.81 (−19.7 %) | −22.6 to −17.0 % |
| 57 | 40.58 → 35.31 (−13.0 %) | 18.93 → 14.75 (−22.1 %) | 23.41 → 19.01 (−18.8 %) | −20.8 to −17.0 % |
| 130 | 40.58 → 34.95 (−13.9 %) | 18.93 → 14.59 (−22.9 %) | 23.41 → 18.81 (−19.7 %) | −23.0 to −17.6 % |

All shifts exceed 10 %, in every seed. Not retuned.

**Why (conductance statistics, same mean).** Summed GPe conductance per cell, GABA kernel 2/8 ms:

| | mean (nS) | CV | ~99th percentile (nS) |
|---|---|---|---|
| F (≈ 3 trains) | 1.13 | 0.76 | 3.1 (shot-noise estimate) |
| F2, 57 trains | 1.12 | 0.16 | 1.57 |
| F2, 95 trains | 1.12 | 0.13 | 1.46 |
| F2, 130 trains | 1.12 | 0.11 | 1.41 |

(F2 values measured from the logged arrivals; they match the shot-noise formula, which is used for F, where arrivals
were not logged.) With ≈ 3 sparse trains the inhibition comes in large, separated events with gaps in which the cells
fire; with 57–130 trains the same mean inhibition is nearly tonic and suppresses firing more. The effect saturates
by 57 trains, so the shift is caused by going from sparse to data-like convergence, not by the exact N.

Rat comparison (F2 healthy, 95): median rate 15.0 Hz (16th percentile of the rat units; F healthy 19.6 Hz, 22nd);
CV 0.66 (rat 1.32).
