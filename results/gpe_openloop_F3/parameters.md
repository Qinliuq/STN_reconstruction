# Configuration F3: GPe→STN strength from data, short-term depression, anatomical placement. Values and sources, for review before the grid (2026-12-09)

Design (your 2×2 plus an upper bound). All other settings are F2c: 95 independent GP-TI trains per cell, Mallet GP-TI rates (33.7 / 14.1 Hz), sustained beta, f 0.82, depth 0.549, PD synapse scale ×1.45, healthy cortex in both states, no feedback, K_ATP off.

| | current placement | anatomical placement |
|---|---|---|
| current totals | F2c (reused) | `F3_place` |
| data unitary + depression | `F3_cond` | `F3_both` |
| data unitary, no depression (upper bound) | `F3_cond_nostd` | — |

Each corner gets its own healthy recalibration with the cortical scalar only (target 14.3 Hz).

## 1. Unitary GPe→STN conductance and convergence (Baufreton et al. 2009, J Neurophysiol 102:532, doi 10.1152/jn.00305.2009)

| quantity | value | where |
|---|---|---|
| minimal-stimulation (unitary) peak conductance | **6.82 ± 7.19 nS** (0.51–25.33, n = 24) | Results, minimal stimulation (read in full earlier; `results/gpe_openloop_F2/parameters.md`) |
| mIPSC (single synapse) | 0.73 ± 0.26 nS (n = 17) | same |
| GP synapses per STN neuron | 883 (12.0 M synapses / 13,600 STN neurons) | Results, "Estimation of divergence and convergence" (verbatim, re-checked) |
| conditions | 37 °C; P18–25 Sprague-Dawley rats; whole-cell, CsCl internal, hold −60 mV; g = I_peak/(V_m − E_GABAA), with E_GABAA from Nernst plus HCO3⁻ permeability 0.2 | Methods (verbatim, re-checked) |

**Reconciliation, nothing double-counted.** The convergence N = 95 was derived from these same three numbers: 883 synapses / (6.82 / 0.73 synapses per connection) = 95. Using unitary 6.82 nS × 95 trains gives a summed peak of 648 nS per cell, which equals 883 synapses × 0.73 nS = 645 nS. All numbers come from one paper, rat, 37 °C. The 57/130 brackets are not used in F3.

Each GP train → STN cell connection gets peak conductance 6.82 nS when rested (×1.45 in PD). No per-type factor is applied (the current 1.13/0.87 PV+/PV− split has no data source here).

## 2. Short-term depression (Atherton et al. 2013, J Neurosci 33:7130, doi 10.1523/JNEUROSCI.3576-12.2013, PMC3678728)

Rat (P16–38), slices, 35 °C, 1.6 mM Ca²⁺, minimal (unitary) stimulation, n = 29 connections:

| measured | value |
|---|---|
| paired-pulse ratio, 33 Hz | 1.1 ± 0.7 |
| steady state, % of IPSC1 (failures included) | 1 Hz: 66.1 ± 0.4 %; 33 Hz: 4.4 ± 6.1 %; 100 Hz: 3.4 ± 2.7 % (PMC text; the BioC version prints 0.034 %, unresolved) |
| onset at 33 Hz | monoexponential, τ = 0.58 ± 0.49 s |
| recovery after 10 s at 33 Hz | τ = 17.3 ± 18.9 s (n = 5) |
| recorded GPe pattern (33 Hz, CV 0.65) vs regular | steady state not different (1.86 vs 1.63 %) |
| first IPSC at 33 Hz | 8.9 ± 6.6 nS |
| dynamic-clamp kinetics used by the authors | τ_rise 0.4 ms, τ_decay 7.7 ms (9 connections), E = −84 mV |

No release-probability or Tsodyks–Markram parameters are reported. **Model:** one-pool depression, state per connection (`mod/Exp2SynD.mod`). Before each event, R recovers toward 1 with τ_rec; the event amplitude is w·R; then R ← R(1 − U).
- τ_rec = **17.3 s** (measured).
- U = **0.037**, fitted (least squares in log) to the 1 Hz and 33 Hz steady states with τ_rec fixed.

Check against the data not used in the fit:

| | model | data |
|---|---|---|
| 1 Hz steady state | 61.7 % | 66.1 % |
| 33 Hz steady state | 4.5 % | 4.4 % |
| 100 Hz steady state | 1.5 % | 3.4 % |
| paired-pulse ratio, 30 ms | 0.96 | 1.1 ± 0.7 |
| onset τ at 33 Hz | 0.77 s | 0.58 ± 0.49 s |

A unit test of the compiled synapse (33 Hz train) gives 2nd/1st 0.98 and last-second mean 4.6 %; at 1 Hz, 61.8 %.

Connections start at the Poisson steady state of their train's rate (R0 = 1/(1 + U r τ_rec): 0.044 at 33.7 Hz, 0.100 at 14.1 Hz). The 0.5 s analysis window would otherwise include the depression onset.

**Consequence, my arithmetic (mean summed GPe conductance per cell = 95 × rate × 6.82 nS × R × kernel area; area 9.06 ms for 0.4/7.7 ms):**

| | healthy (33.7 Hz) | PD (14.1 Hz, ×1.45) | PD/healthy |
|---|---|---|---|
| current totals (F2c) | 1.12 nS | 0.68 nS | ×0.61 |
| data + depression | ≈ 8.8 nS | ≈ 12.0 nS | **×1.37** |
| data, no depression | ≈ 198 nS | ≈ 120 nS | ×0.61 |

With depression, a GP neuron firing at 14.1 Hz transmits about 10 % of its rested amplitude per spike, against 4.4 % at 33.7 Hz. Together with the ×1.45 PD scale, mean GPe inhibition is **higher in PD than in healthy**. This follows directly from Atherton's numbers and Mallet's rates.

## 3. Kinetics

Data rows use Atherton's dynamic-clamp kinetics: τ_rise 0.4 ms, τ_decay 7.7 ms, E −84 mV. The current GPe synapse is 2/8 ms, −85 mV, kept in the current-totals rows. The decay and reversal barely differ. The rise does matter: at the same peak, 2/8 ms carries 40 % more charge (kernel areas 12.7 vs 9.06 ms). Because 6.82 nS is a peak conductance measured with fast kinetics, I pair it with the measured kinetics.

## 4. Placement

The model cell has 34 dendritic sections:
- **proximal**: 10 sections, diameter 1.23–3.1 µm, midpoints 17–89 µm, total 370 µm;
- **distal**: 24 sections, diameter 0.49–0.77 µm, midpoints 152–287 µm, total 4134 µm.

Distance classes [0, 100) and [100, ∞) µm reproduce this diameter split exactly. Within a class, a site is drawn with probability ∝ section length; the synapse sits at the section midpoint.

| input | anatomical placement | source |
|---|---|---|
| GPe | **31 % soma, 39 % proximal, 30 % distal** (per train) | Smith, Bolam & von Krosigk 1990, Eur J Neurosci 2:500 (rat, PHA-L + GABA EM), abstract: "symmetrical synaptic contacts predominantly with the proximal dendrites (39%) … less frequently with the perikarya (31%) and the distal dendrites (30%)". Baufreton 2009 EM: 6 terminals of one axon "with the soma and proximal dendrite"; 5 "with the soma". Bevan 1997 (J Neurosci 17:308, abstract): pallidal terminals contact "all parts of the dendritic tree, including distal regions" |
| cortex | **100 % distal** (per arrival) | Bevan, Francis & Bolam 1995 (J Comp Neurol 361:491), abstract: cortical terminals contact "the dendrites and spines"; thalamic terminals contact "larger postsynaptic targets, and therefore presumably more proximal regions". Chu et al. 2017 (Neuron 95:1306, PMC5679443): "Cortico-STN axon terminals synapse with distal dendrites and to a lesser degree dendritic spines (Bevan et al., 1995)" |

Notes:
- Smith 1990 places 30 % of pallidal terminals on distal dendrites. I used the data rather than an all-perisomatic/proximal placement. Smith's proximal/distal boundary is not in the abstract (the full text is not accessible). Bevan 1997 reportedly uses 1–1.5 µm dendrite diameter, which matches the model's split at 1.23/0.77 µm, but that is unverified.
- No percentages exist for cortical terminals, so all go to distal shafts (the cell has no spines).
- Current placement, for contrast: cortex on the soma in both types; GPe on 34 dendritic sections uniformly in PV+ cells (71 % distal), soma in PV− cells.

## 5. Cortical drive and the cortico-STN data

The current cortical input is about 80 arrivals/s per cell, `glut` Exp2Syn (1/5 ms, 0 mV), at 0.8 nS × 0.82 = **0.66 nS per arrival** in F2c (×topography). Mean ≈ 80 × 0.66 nS × 7.5 ms ≈ 0.4 nS.

Data (no unitary/minimal-stimulation cortico-STN EPSC found for rat; Steiner et al. 2019 has minimal stimulation, but its full text was not reachable):
- **Quantal** (Sr²⁺-asynchronous) cortico-STN EPSC, mouse, −80 mV: 12.6 pA [10.8–19.6] (n = 24), i.e. **≈ 0.16 nS per synapse** (E_AMPA 0 mV) (Chu 2017).
- Optogenetic compound EPSC at 2.6 mW/mm²: 488 pA [405–552] (n = 18), ≈ 6.1 nS for many fibres together (Chu 2017).
- AMPA decay 6.8 ms [4.6–7.8] (Chu 2017).

**F2c already uses about 4× the quantal size per arrival.** Each corner's recalibrated scalar will be reported as nS per arrival, in quanta, and against the 6.1 nS compound response.

## 6. Coherent-pair fraction

The coherence test uses GP spike trains. F3 changes only the synapses, not the trains (same generator, same RNG draws: the per-train counts are only kept, see `gpe_openloop.py`). The fraction stays 48.1 ± 3.5 % at depth 0.549, so **no depth refit**.

## 7. Conductance state

Resting input conductance of isolated cells (`resting_conductance.py`, linearised at the held potential):
- PV−: 11.4–14.6 nS between −61 and −70 mV (R_in 69–88 MΩ).
- PV+: keeps bursting under hyperpolarising holds; 10–18 nS, state dependent.
- Reference: **≈ 12 nS**.

The grid reports mean summed GPe and cortical conductance per cell relative to this.

## 8. Smoke test (`sweeps/gpe_F3_smoke.py`, seed 1; not results)

F2c healthy s1 rerun with the F3 code: **spike-identical** to the saved run (2531 spikes).

Corners at F2c's cortical scalar (0.82), 1 s runs (mean rate from 0.5 s, so noisy):

| corner | healthy PV+ / PV− (Hz) | PD PV+ / PV− (Hz) |
|---|---|---|
| F3_place | 14.7 / 6.6 | 24.8 / 10.1 |
| F3_cond | 2.3 / 0.0 | 11.7 / 0.1 |
| F3_both | 6.8 / 0.9 | 11.2 / 2.0 |
| F3_cond_nostd | 0 / 0 | 0 / 0 |

So every corner needs a larger cortical scalar to reach 14.3 Hz. Data strength without depression silences every cell at the current cortical drive. Run time per 1 s run is about 3.5 min with 4 in parallel, comparable to F2c.

## 9. Switches (all off by default; F2c checked spike-identical)

`cfg.gpe_per_train`, `cfg.gpe_unitary_nS`, `cfg.gpe_std`, `cfg.gpe_kinetics`, `cfg.gpe_placement`, `cfg.ctx_placement` (`src/cfg.py`); configurations `F3_place`, `F3_cond`, `F3_both`, `F3_cond_nostd` (`src/configs.py`).
