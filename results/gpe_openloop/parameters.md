# Open-loop GPe PD model (configuration F): parameters and sources, for review before any run (2026-12-03)

**Implementation**
- Configuration F (`src/configs.py`) = E + `input_version 4` (`src/gpe_openloop.py`) + `ctx_state 'healthy'` + K_ATP off (`katp_gbar 0`, `katp_dist None`).
- PD is selected by `cfg.gpe_state` alone.
- GPe→STN connectivity and the F2 weight normalisation are E's: the same v3 groups, Gaussian connections and random draws, checked identical. Each group→cell connection is one GP-TI spike train.
- No STN→GPe coupling exists in this mode. The GPe rate is fixed, so feedback is structurally off.
- Every train has the same parameters, so the drive has no spatial topography.

**Status**
- Only a 2.5 s smoke test (one seed, both states) has been run, to check the pipeline. No results from it are used.
- Sweep specs are ready: `sweeps/gpe_openloop.py` (F_healthy, F_PD; 8 seeds) and `sweeps/gpe_openloop_h20.py` (F_healthy20).

## Parameters

| parameter | value | source (verbatim value, location) | status |
|---|---|---|---|
| PD GP-TI rate | **14.1 Hz** | Mallet et al. 2008b (J Neurosci 28:14245), Results "Dichotomy…": GP-TI "during β oscillations (14.1 ± 0.5 Hz …)", lesioned rats (Fig 6, 280 TI neurons) | data |
| healthy GP-TI rate | **33.7 Hz (proposed)** | **Control GP-TI rate not reported** in Mallet 2008b, Mallet 2012 (lesioned rats only) or Abdi 2015 (qualitative only: lesioned prototypic neurons "hypoactive compared with" dopamine-intact). Proposal: pooled control GP rate in cortical activation, 33.7 ± 1.3 Hz (Mallet 2008b, n = 149). | **needs your decision** |
| healthy train statistics | independent homogeneous Poisson, no beta | your spec. Control: 0.6 % of GP pairs (3/491) coherent at 15–30 Hz (Mallet 2008b). | spec / data |
| fraction of beta-coherent pairs (target) | 44.2 % lesioned (897/2028), 0.6 % control | Mallet 2008b, Results "Neural basis…": GP–GP pairs of all types pooled, cortical activation, 15–30 Hz. Significance: coherence above the p = 0.05 limit in ≥ 2 consecutive bins. 100 s per neuron. | data |
| locked fraction f of GP-TI trains | **0.82** (range 0.70–1.0) | Calibrated so that the generator's trains, analysed with Mallet's test, give 44.2 % coherent pairs (`coherence_calib.py`). The range comes from the unstated segment length: 0.5 s and 1 s give 0.82, 2 s gives 0.70, and 0.25 s cannot reach 44 % at any f. | derived |
| locking depth (sinusoidal rate modulation) | **1.0** | Not reported numerically. Mallet 2008b says only that GP-TI fired "a single spike, or sometimes a spike doublet, during most β cycles". **The 44.2 % constrains it.** With 28 % of the time in episodes, depth 0.5 gives ≤ 6 % coherent pairs at any f, and depth 1.0 with f = 1 gives 66 %. So depth must be near its maximum. | derived (bound) |
| beta frequency | **20.5 Hz** | Mallet 2008b: "The mean peak frequency of the cortical β oscillations in these rats was 20.5 ± 0.4 Hz" (n = 11 lesioned rats); GP-LFP peak 19.6 ± 0.4 Hz | data |
| phase spread across GP-TI trains | **SD 0.94 rad (54°)** | Mallet 2008b: GP-TI fired at "37 ± 7 degrees" relative to the cortical β peak (mean ± SEM, n = 59). SD = 7° × √59. | derived |
| GP-TI phase relative to STN | **validation, not an input** | Mallet 2008b: STN at 244 ± 6°, GP-TI at 37 ± 7°: "lagged that of STN neurons by … 153 degrees". STN–GP-TI coherence phase "clustered around 180 degrees". The cortex carries no beta in F and STN does not drive GPe, so STN phase is emergent. Its preferred phase relative to the GP-TI rate peak will be compared with the data value: STN fires 207° after the GP-TI peak (≡ −153°). | validation |
| beta episode rate | **0.70 /s** | Tinkhauser et al. 2017 (Brain 140:2968), PD patients OFF levodopa, STN-LFP: "[0.70 ± 0.03 …], across all burst durations above 0.1 s"; ON 0.58 ± 0.056 | data (human) |
| episode duration | **mean 0.406 s; min 0.1 s; min + exponential** | Tinkhauser 2017: "mean burst duration before (0.406 s ± 0.030)" levodopa; bursts < 100 ms not considered. Exponential shape (not given): its median, 0.312 s, matches the reported mean of median durations, "0.297 s ± 0.014". | data (human) + shape assumption |
| fraction of time in episodes | 28 % (implied) | 0.70/s × 0.406 s. Consistent with Tinkhauser's 75th-percentile threshold (25 % above threshold). | derived |
| phase across episodes | new random common phase at each onset | not given. Bursts are separate events. | assumption |
| GPe→STN synaptic scale, PD | **×1.45** | Chu et al. 2015 (Neuron 85:364): mIPSC frequency ×1.47, frequency × amplitude ×1.42 | data |
| cortex | healthy T1 in both states | your spec | spec |
| STN→GPe feedback, K_ATP | off | your spec | spec |

**Why patient episode statistics.** The rat 6-OHDA burst paper (Cagnan et al. 2019, PNAS) gives the detection rule (75th percentile, > 50 ms, 15–35 Hz) but no burst rate or duration in the text I read; its supplement was not read. Mallet 2008a/b give none.

## Targets for the readouts

| quantity | control | 6-OHDA | source |
|---|---|---|---|
| STN rate, cortical activation | 13.8 ± 2.7 (oscillating) / 14.6 ± 2.0 Hz (non-oscillating) | 34.0 ± 3.4 / 29.5 ± 3.7 Hz | Mallet et al. 2008a (J Neurosci 28:4795), Results. Group n = 18 control, 24 lesioned. Pooled means are not stated. |
| **PD/healthy STN rate ratio** | | **2.0–2.5** (29.5/14.6 to 34.0/13.8). About 2.2 if the subgroups are the 6/18 and 14/24 oscillating units. | derived |
| GP rate ratio (GP-TI PD / proposed healthy) | | ×0.42 (14.1/33.7) | |

**Expected direction, not a result.** Net GPe→STN conductance per cell is ×0.42 × 1.45 = ×0.61 of healthy, so STN rates should rise. That is the data's direction, and the opposite of every Phase C state.

**For your decision**
1. **Healthy GP-TI rate.** Options:
   - (a) 33.7 Hz, the pooled control activation rate (proposed). In control rats 75 % of GP neurons are tonic and unclassified, and only 10 % are GP-TI.
   - (b) 31.7 Hz, the realised configuration-E healthy GPe rate. This minimises the healthy shift, but it comes from the model, not the data.
   - (c) another source you prefer.
2. **Run length.** At 0.70 episodes/s, a 3 s run (2.5 s analysed) holds about 1.75 episodes, so per-seed PPC and β readouts in PD rest on one or two episodes.
   - I propose 10 s PD runs; the healthy runs stay 3 s for the rate check, plus the 20 s healthy runs for PPC.
   - Alternatively keep 3 s throughout, as in earlier phases.
