# Check 1: brain state of the STN targets (2026-12-09)

Sources: Mallet et al. 2008a, J Neurosci 28:4795 (doi 10.1523/JNEUROSCI.0123-08.2008, PMC6670450), read on the PMC page. The PMC XML and BioC versions are not available for this paper, so quotes are fragments taken from that page read. Mallet et al. 2008b, J Neurosci 28:14245 (doi 10.1523/JNEUROSCI.4199-08.2008, PMC4243385), BioC full text. Quotes from 2008b are checked against the downloaded text.

## Where 13.8–14.6 and 29.5–34.0 Hz come from

- **State: cortical activation (the beta state).** The Fig. 1I legend (2008a) reads: "Mean firing rates of STN neurons during activated brain state. Data are means ±1 SEM. *p < 0.001." The sentences that give the numbers do not name a state themselves. The paragraph closes on synchronised beta firing "during the activated state", and 2008a gives no SWA STN firing rate anywhere.
- **They are subgroup means, not a range of population means.** Control: "oscillatory STN neurons exhibited similar firing rates to nonoscillatory STN neurons (13.8 ± 2.7 Hz and 14.6 ± 2.0 Hz, respectively; p = 0.8)". Lesioned: oscillating 34.0 ± 3.4 Hz, non-oscillating 29.5 ± 3.7 Hz (p = 0.4). The population means are shown only graphically (Fig. 1I).
- Units: 18 control (6 oscillatory) and 24 lesioned (14 oscillatory). The text does not attach a state to these counts. Anaesthesia: urethane 1.3 g/kg, with supplemental ketamine/xylazine. States were classed by ECoG (loss of the ~1 Hz slow oscillation, delta and spindles); activation was spontaneous or elicited by a 10–15 s hindpaw pinch, about 95 s per state.
- Population means weighted by those counts (**my arithmetic**; the paper does not say the rate subgroups use exactly these units): control (6 × 13.8 + 12 × 14.6)/18 = **14.3 Hz**, lesioned (14 × 34.0 + 10 × 29.5)/24 = **32.1 Hz**, ratio **2.24**.

## Activated-state STN CV and bursting

| measure | 2008a | 2008b |
|---|---|---|
| rate | activated only (above) | "STN neurons were hyperactive during both brain states in lesioned rats compared with controls (supplemental Fig. 1G)": graph only |
| ISI CV | not stated | "The coefficients of variation of STN activity decreased in lesioned rats compared with controls during activation but not SWA (supplemental Fig. 1G)": **direction only, graph only** |
| burst measure | none; qualitative: lesioned neurons "fired either bursts of spikes or single spikes in time with many ... beta" cycles | none; qualitative: "STN neurons discharged a 'burst' of spikes or a single spike in time with most (but not necessarily all) β cycles" (lesioned) |

2008b n: SWA 23 control / 32 lesioned; activation 23 / 49 (6 / 11 rats). The supplement (Fig. 1G) was not reachable: jneurosci.org returns 403, and PMC lists no supplementary files. **No activated-state STN CV value and no burst measure, for control or lesioned, can be obtained from Mallet 2008. Per your rule, I have not substituted any.**

## Re-scoring F2c (N95 sustained, main condition) against state-matched targets

| quantity | activated-state target | F2c | gap |
|---|---|---|---|
| healthy rate | 13.8–14.6 Hz (subgroups), 14.3 weighted | 14.27 Hz | none (calibrated to it) |
| PD rate | 29.5–34.0 Hz (subgroups), 32.1 weighted | 21.5 Hz mean (PV+ 39.3, PV− 16.8) | model at 67 % of the weighted target; 73 % of the lower subgroup |
| PD/healthy ratio | 2.0–2.5 (subgroups), 2.24 weighted | 1.51 ± 0.02 (all conditions 1.49–1.52) | model reaches 41 % of the target rate increase (0.51 of 1.24); **the gap stays** |
| ISI CV, PD vs control | lower in lesioned (direction only) | 0.631 → 0.558 (−12 %, z −13) | **direction matches**; size not testable |
| bursting | no measure | −27 % (z −1.4; PV+ −78 %) | **not testable** |

The held-out rat units (CV 1.32, rate 29.0 Hz) are slow-wave recordings. They are lesioned SWA, not activated-state lesioned data. Mallet 2008b reports that lesioned and control CV do *not* differ in SWA but do in activation. The earlier statement "CV far too low (0.59 vs 1.32)" therefore compared an activated-state model with SWA data, and should not be read as a failure of the activated-state model. The PD rate comparison with those units is also state-mismatched, although Mallet's lesioned activated subgroups (29.5–34.0 Hz) are about the same as the rat units' median (29.0 Hz), so the conclusion that the PD rate is too low holds against both.

**How much of each gap remains.**
- Rate ratio: all of it remains. 1.51 vs 2.0–2.5, about 59 % of the target increase missing. It was always scored against activated-state data.
- CV: the gap reported earlier disappears as a state mismatch. Against the activated-state target only the direction can be tested, and it matches.
- Bursting: no state-matched target exists in Mallet 2008, so the gap is unmeasured, not closed.
