# Phase B: literature targets for the PD state (configuration E programme)

Sources were read from the papers' full text and supplements, 2026-12-01: PMC author manuscripts and the Cell Press
supplementary PDFs. No values are assumed. All values are medians [interquartile range] unless stated otherwise.
"n" is mice/neurons, as the papers report it.

## 1. McIver et al. 2019, Cell Rep 28:992–1002 (doi 10.1016/j.celrep.2019.06.076)

These are cell-attached recordings of autonomous firing in ex vivo slices, at 35 °C, in mice. The cells are STN neurons identified as receiving
motor-cortex input (optogenetic response), so they sit in the motor territory. Dopamine depletion is by unilateral MFB 6-OHDA,
recorded 2–3 weeks later.

**Control vs dopamine-depleted (Figure 1E, Table S1)**

| measure | control (vehicle) | 6-OHDA | test |
|---|---|---|---|
| frequency (Hz), all recorded neurons incl. silent | 9.4 [3.4, 13.9], n = 12/66 | 2.7 [0, 7.4], n = 5/51 | MWU p < 0.0001 (Holm 0.0001) |
| CV of ISI (active neurons) | 0.20 [0.14, 0.36], n = 12/53 | 0.35 [0.20, 0.86], n = 5/28 | MWU p = 0.0012 (Holm 0.0073) |
| % autonomously active | 80 % (53/66) | 55 % (28/51) | Fisher p = 0.0045 (Holm 0.009) |

- The ratio of 6-OHDA to control medians is 0.29.
- The active fraction falls from 0.80 to 0.55, a ratio of 0.69.

**K_ATP inhibition: glibenclamide 100 nM, paired within cell (Figure 4F, Table S4)**

| | control | + glibenclamide | test |
|---|---|---|---|
| vehicle, frequency (Hz) | 10.8 [7.1, 15.1] | 14.5 [8.3, 17.5] | WSR p = 0.0027, n = 9/16 |
| 6-OHDA, frequency (Hz) | 0.94 [0, 1.7] | 7.1 [2.6, 11.9] | WSR p = 0.00018 (Holm 0.0009), n = 10/16 |
| vehicle, CV | 0.12 [0.076, 0.19] | 0.092 [0.066, 0.11] | p = 0.018 |
| 6-OHDA, CV | 1.2 [0.92, 1.7] | 0.22 [0.089, 0.60] | p = 0.0098 (Holm 0.039), n = 10/10 → 9/10 |
| Δ frequency (Hz) | vehicle 1.2 [0.69, 3.9] | 6-OHDA 6.4 [1.2, 9.2] | MWU p = 0.035 |

**ROS breakdown: membrane-permeable catalase (Figure 4D, Table S4)**

| | control | + catalase | test |
|---|---|---|---|
| vehicle, frequency (Hz) | 10.2 [7.7, 14.3] | 13.8 [11.3, 18.0] | WSR p = 0.00073, n = 7/13 |
| 6-OHDA, frequency (Hz) | 2.4 [0.49, 3.5] | 8.5 [7.0, 10.1] | WSR p = 0.0020 (Holm 0.0078), n = 6/10 |
| 6-OHDA, CV | 1.5 [0.48, 2.3] | 0.15 [0.12, 0.20] | p = 0.0078 (Holm 0.039), n = 6/8 |

**Rescue reaches the control level (Figure 4G)**
- Firing in 6-OHDA slices after glibenclamide (7.1 Hz) or catalase (8.5 Hz) does not differ from control (9.4 Hz): MWU p = 0.50 and 0.74.
- Catalase on top of glibenclamide adds nothing (Figure 4H): 9.1 → 10.8 Hz, p = 0.56, n = 5/8. The two act through a common
  pathway: ROS (H2O2) opens K_ATP.
- Dialysis with 2 mM ATP does not change firing (Figure 4K). So the effect is not ATP depletion; K_ATP is opened by ROS.
- Apamin (SK block) has no effect (Figure S3).

**Consequence for the model's target**
- The PD loss of autonomous firing is K_ATP-mediated and fully reversible by K_ATP block.
- It appears as a lower population median rate (×0.29) and a smaller active fraction (×0.69).
- Active PD cells fire irregularly (CV 0.35 overall; 1.2–1.5 in the drug-experiment subsets).

## 2. Chu et al. 2017, Neuron 95:1306–1318 (doi 10.1016/j.neuron.2017.08.038)

Motor cortex → STN in mice, 6-OHDA vs vehicle, ex vivo. The authors' summary: "cortico-STN transmission strength had diminished by
50–75% through loss of axo-dendritic and axo-spinous synapses".

| quantity (figure) | vehicle | 6-OHDA | ratio (6-OHDA / vehicle) |
|---|---|---|---|
| optogenetically evoked AMPAR EPSC at 2.6 mW/mm², −80 mV (Figure 1A–D) | 488 [405–552] pA, n = 3/18 | 129 [103–242] pA, n = 3/16 | **0.26** |
| asynchronous (Sr²⁺) EPSC frequency (Figure 1G, H) | 14.9 [7.8–24.9] Hz, n = 4/24 | 5.9 [3.8–10.6] Hz, n = 4/19 | 0.40 |
| asynchronous EPSC amplitude (Figure 1G, I) | 12.6 [10.8–19.6] pA | 10.8 [9.7–12.0] pA | 0.86 |
| asynchronous frequency × amplitude (computed from the medians above) | 188 | 64 | **0.34** |
| vGluT1 terminal density (Figure 2A–C) | 19.2 [15.1–23.7] M/mm³, 31 samples/8 mice | 13.2 [8.8–14.7] M/mm³, 30/8 | 0.69 |
| paired-pulse ratio EPSC2/EPSC1 (Figure 1E, F) | 0.81 [0.61–0.86] | 0.75 [0.54–1.07] | n.s.: release probability unchanged |
| supplement: AMPAR EPSC (AMPA:NMDA experiment) | 632 [475–833] pA, n = 3/21 | 288 [167–380] pA, n = 3/20 | 0.46 |
| supplement: NMDAR EPSC | 51 [34–107] pA | 30 [15–37] pA | 0.59 |
| Table S3: excitation:inhibition (async EPSC f×A / mIPSC f×A) | 0.42 | 0.11 | 0.26 |

- **Range of the reduction in transmission strength: ×0.26–0.46.** The authors summarise it as a 50–75 % loss.
- The terminal count falls less (×0.69). The authors attribute the larger fall in transmission to loss of functional inputs plus postsynaptic
  changes.

**Proposed model factor (for your confirmation): ×0.34 on the cortical conductance per arrival, PD state only.**
- This is the asynchronous frequency × amplitude ratio. It measures number of functional inputs × unitary size, and it does not depend on ChR2
  expression level, unlike the evoked amplitude.
- The evoked-amplitude ratio (0.26) and the supplement AMPAR ratio (0.46) bracket it.
- These are motor-cortex inputs. The model's cortical arrivals stand for all cortical input.

## 3. Chu et al. 2015, Neuron 85:364–376 (doi 10.1016/j.neuron.2014.12.022)

GPe → STN miniature IPSCs (mIPSCs) in mice, eGFP-expressing (NMDAR-intact) STN neurons, vehicle vs 6-OHDA (Figure 8F, G):

| | vehicle | 6-OHDA | ratio |
|---|---|---|---|
| mIPSC frequency | 13.5 [7.7, 22.1] Hz, n = 45 neurons | 19.8 [12.6, 31.5] Hz, n = 45 | **1.47** |
| mIPSC amplitude | 31 [28, 37] pA | 30 [26, 34] pA | 0.97 (n.s.) |
| frequency × amplitude (Chu 2017 Table S2, same data) | 418.5 | 594.0 | **1.42** |

- **Chu 2015 measures a ~1.4–1.5× increase**, carried by synapse number (frequency) with unitary amplitude unchanged.
- The paper also cites Fan et al. 2012 for "~40–100%" augmentation, i.e. ×1.4–2.0. That range is Fan's (rat), not a Chu 2015 measurement.

**The model's PD synaptic scale of 2.0 does not fall inside the Chu 2015 measurement (1.42–1.47).**
- 2.0 is the upper end of the 40–100% range that Chu 2015 attributes to Fan et al. 2012.
- The paper gives no interval on the ratio itself. The per-group IQRs are wide and overlap, so 2.0 cannot be formally excluded, but it is
  ~35–40% above the measured point estimate.
- In the model, 2.0 multiplies the per-arrival conductance, i.e. the unitary amplitude. In the data, the amplitude is unchanged and the
  synapse number rises. Per presynaptic spike the two are equivalent in total conductance; the model does not distinguish them.
- **Not changed here.** You asked not to recalibrate, and this mismatch is reported for your decision.

## 4. K_ATP calibration in isolated cells (k_Ca = 20 µM, same density in PV+ and PV−)

See `katp_calib/README.md`.

## 5. Mallet et al. 2008, J Neurosci 28:14245–14258 (doi 10.1523/JNEUROSCI.4199-08.2008), added for Phase C

GP (= GPe) single units recorded in urethane-anaesthetised rats: 18 control rats and 27 rats with 6-OHDA lesions. Values are means ± SEM.
They are quoted verbatim from the Results and the Figure 5 legend, read on the PMC article page (PMC4243385). The PDF was not reachable.

| state | control | 6-OHDA | ratio |
|---|---|---|---|
| cortical activation (the state with β oscillations in lesioned rats) | 33.7 ± 1.3 Hz, n = 149 neurons | 14.6 ± 0.4 Hz, n = 478 | **0.43** |
| slow-wave activity (SWA) | 25.9 ± 1.0 Hz, n = 171 | 20.2 ± 0.5 Hz, n = 487 | 0.78 |
| CV (activation / SWA) | 0.43 ± 0.01 / 0.49 ± 0.01 | 0.74 ± 0.01 / 1.28 ± 0.02 | |

- Lesioned GP neurons fire at a lower rate than controls "regardless of brain state (Fig. 5A,B)". The comparison is shown in the figure, with p < 0.01 asterisks; no test statistic is given in the text.
- Lesioned GP-TI / GP-TA neurons (Figure 6I,J; TI 280 and TA 62 neurons): 24.2 ± 0.7 / 11.8 ± 1.1 Hz in SWA and 14.1 ± 0.5 / 19.4 ± 1.4 Hz during β oscillations.
  In lesioned SWA, 72% of GP neurons are GP-TI, 17% GP-TA and 12% not modulated (n = 487).
- The paper itself is inconsistent on one count: the Fig. 1 legend gives 483 lesioned SWA neurons, while the text and Fig. 5 give 487.
- STN neurons were "hyperactive during both brain states in lesioned rats compared with controls". The values are only in supplemental Fig. 1G, which I did not read.

**Model comparison and implied PD GPe rate**
- In configuration E (scale 2.0), the realised GPe group rate is 31.7 ± 0.4 Hz healthy and 29.9 ± 0.3 Hz PD, i.e. ×0.94 (8 seeds). The model's
  rate-based STN→GPe feedback barely lowers the GPe rate in PD.
- **The data-implied PD GPe rate is ×0.43 (activation) → 13.7 Hz.** It is applied to the realised model healthy rate. The model's healthy rate (31.7 Hz) is close to
  Mallet's control activation rate (33.7 Hz), and the absolute lesioned value is 14.6 Hz.
- I use the activation ratio because the model's PD state carries β, which in Mallet's lesioned rats occurs during activation.
- The SWA ratio (×0.78 → 24.7 Hz) is the alternative. It is closer to the anaesthetised conditions of the held-out rat STN recordings.
