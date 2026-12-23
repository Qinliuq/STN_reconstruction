# Configuration F2: GPe→STN convergence and beta duty cycle. Parameters and sources, for review before any run (2026-12-08)

F2 = F with (1) the number of GP-TI trains per STN cell set from data and the unitary weight scaled so that healthy total GPe conductance per cell is unchanged, and (2) two beta duty-cycle levels. Everything else as F. **Nothing has been run.**

## 1. Convergence: what the papers give

**No paper read gives a measured number of GPe neurons converging on one STN neuron.** Sources read in full: Baufreton et al. 2009 (J Neurophysiol 102:532, doi 10.1152/jn.00305.2009), Fan et al. 2012 (J Neurosci 32:13718, doi 10.1523/JNEUROSCI.5750-11.2012), Chu et al. 2015 (Neuron 85:364, doi 10.1016/j.neuron.2014.12.022).

What is in the text (verbatim numbers, rat):

| quantity | value | source |
|---|---|---|
| GP synapses per STN neuron | **883** ("12.0 million synapses/13,600 STN neurons"); "almost 900 GP-STN inputs" | Baufreton 2009, Results "Estimation of divergence and convergence"; Discussion |
| maximum GP neurons per STN neuron | **883** ("the maximum number of GP neurons that could provide synaptic input onto a single STN neuron is also 883", 2.0 % of 43,700). Assumes one synapse per GP neuron; the authors say the true convergence "is likely to be considerably more restricted" | Baufreton 2009, same section |
| terminals per GP neuron in STN | 243 ± 147 (range 46–455, n = 10) | Baufreton 2009 |
| synapses per terminal | 12.0 M synapses / 10.6 M terminals = 1.13 (stereology); EM 0.63 ± 0.75 control, 1.26 ± 0.98 6-OHDA (Fan 2012) | Baufreton 2009; Fan 2012 |
| terminals of one GP axon on one STN neuron | "At least six"; 6 and 5 in two reconstructed examples; "unlikely to represent the maximal limit"; ≥ 19 of 23 connections were one of several contacts | Baufreton 2009, Results Fig. 4; Discussion |
| minimally evoked (unitary) peak conductance | mean 6.82 ± 7.19 nS (0.51–25.33, n = 24); maximal 11.32 ± 10.61 nS | Baufreton 2009, minimal stimulation |
| mIPSC (single-synapse) conductance | 0.73 ± 0.26 nS (n = 17); 0.70 ± 0.24 nS control (Fan 2012) | Baufreton 2009; Fan 2012 |
| synapse equivalence used by the authors | 5 nS ≈ 7 synapses, 25 nS ≈ 34 synapses (≈ 0.73 nS per synapse) | Baufreton 2009, dynamic clamp |
| Chu 2015 | no synapse or convergence counts (mIPSC frequency and amplitude only, mice) | Chu 2015 |

Derived estimates (my arithmetic from the numbers above; **not stated in any paper**):

| route | synapses per GP→STN connection | GP neurons per STN neuron |
|---|---|---|
| unitary conductance / mIPSC conductance: 6.82 / 0.73 | 9.3 | 883 / 9.3 ≈ **95** |
| maximal minimally evoked: 11.32 / 0.73 | 15.5 | ≈ 57 |
| ≥ 6 terminals × 1.13 synapses per terminal (lower bound on synapses per connection) | ≥ 6.8 | ≤ 130 |
| one synapse per GP neuron (authors' bound) | 1 | ≤ 883 |

So the data bracket convergence at about **57–130 GP neurons per STN neuron (central estimate ≈ 95)**, with 883 as a hard upper bound. F has about 3.05 trains per cell, roughly 30-fold too few.

**Per your rule, I stopped here: the target is a derivation, not a reported value.** Caveat on the 95: minimal stimulation may recruit more than one axon, and minimal-stimulation means are biased toward larger inputs, so 95 could be an underestimate.

## 2. Beta duty cycle

| level | definition | source |
|---|---|---|
| (a) rat-consistent | beta modulation present 100 % of the time | your spec (sustained beta through cortical activation in 6-OHDA rats, Mallet 2008b); no rat duty-cycle number found |
| (b) patient episodes | as F: 0.70 /s, mean 0.406 s, min 0.1 s (28 % of time) | Tinkhauser 2017 |

**Calibration problem for (a).** The locked fraction f = 0.82 was calibrated to 44.2 % coherent pairs at 28 % duty. At 100 % duty, the same test (`coherence_calib_duty.py`, 2 repeats per point, noisy) gives:
- A **fixed phase** (pure sinusoid) puts all power in one 0.98 Hz bin, so Mallet's two-consecutive-bin rule almost never fires: 10 % coherent pairs at f 0.82, depth 1. Real beta has bandwidth, so a fixed phase is not usable.
- **Back-to-back phase segments** with F's episode durations (new common phase every 0.1 s + Exp, mean 0.406 s), i.e. F's phase dynamics at 100 % duty:
  - depth 1: f 0.82 → 68 % coherent pairs; f at 44.2 % ≈ 0.67;
  - depth 0.5: f 0.82 → 42.5 %; f at 44.2 % ≈ 0.85;
  - depth 0.3: ≤ 9 % at any f.
- So keeping F's f = 0.82 and depth 1 at 100 % duty overshoots Mallet's 44.2 % (≈ 68 %).

## Implementation plan (once decided)

- `cfg.gpe_n_trains` (default None = F's v3 connectivity). When set: every STN cell gets exactly N independent GP-TI trains (no topography, as F); unitary weight × (n_F,cell / N), where n_F,cell is the cell's F train count, so each cell's healthy total GPe conductance is unchanged. Locked trains drawn per train with probability f.
- `cfg.gpe_beta_duty` ('episodes' = F, 'sustained' = back-to-back phase segments).
- Trains are independent across STN cells (no shared GP neurons). Justification: one GP neuron contacts ≤ 2 % of STN neurons, so in a 58-cell model the expected sharing is about 1 cell per GP neuron.
- New readouts: per-cell summed GPe conductance distribution (peak volley size, 1 ms bins), pause counts (ISI > threshold), and post-inhibitory rebound counts (spike bursts following a pause). Thresholds proposed: pause = ISI > 2 × the cell's median ISI and > 50 ms; rebound = ≥ 3 spikes within 30 ms following a pause, with the first ISI < ½ median ISI. These are definitions, not data; say if you prefer others.
- Runs: 8 seeds × {healthy 3 s, PD-sustained 10 s, PD-episodes 10 s}, plus 20 s healthy runs for PPC (F's 20 s healthy runs cannot be reused, because the healthy input changes with N).

## For your decision

1. **Convergence N:** (a) 95 (central derived estimate); (b) a bracket run, 57 / 95 / 130; (c) another value.
2. **Duty (a) calibration:** (i) keep f 0.82, depth 1 (overshoots coherence: ≈ 68 %); (ii) recalibrate f to 44.2 % at depth 1 (f ≈ 0.67); (iii) keep f 0.82 and lower depth to ≈ 0.5.
3. **Pause and rebound definitions** above: accept or replace.
