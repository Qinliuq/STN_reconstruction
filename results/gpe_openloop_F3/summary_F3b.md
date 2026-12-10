# F3b: near-quantal cortical convergence, direction check and intervention survey

**What changed from F3.** Each STN cell's single oversized cortical train (19.2 nS per arrival) is replaced by many
near-quantal trains. Everything else is the F3 combined corner:
- Baufreton unitary GPe->STN conductance (6.82 nS) with Atherton short-term depression;
- Smith 1990 GPe placement; distal cortical placement;
- open-loop GPe with 95 trains per cell and sustained beta at depth 0.549.

All new switches (`cfg.ctx_n_trains`, `cfg.ctx_unitary_nS`, `cfg.ctx_rate_scale`) are off by default
(`src/cfg.py`, `src/configs.py: F3b`).

**Rules applied (user message D).** Required: normalised beta, PPC and synchrony rise from healthy to PD in at least 4 of
5 seeds. Rate, CV and bursting are reported only. Stop only on a failed required direction, silent cells or
depolarisation block. None of these happened.

**Correction to F3 (carried over).** F3 used bursting and CV as direction criteria. That was wrong: there is no
activated-state burst target, and "CV down" rests on one qualitative statement. F3's healthy CV and bursting are also
not interpretable while its cortical arrivals are ~120x quantal (`summary_F3.md`, correction note).

**Attribution caveat (carried over).** F3 and F3b ran only the combined corner (data strength + depression + placement).
They cannot say how much of the beta gain or the rate reversal comes from strength, depression or placement. The two
attribution conditions in section 4 test the strength/depression part of the rate reversal only; placement is untested.
They place the reversal in the PD/healthy mean GPe conductance ratio (1.37x). Lowering it to about 1.0x, by dropping the
x1.45 synapse scale or by static synapses at matched conductance, restores the PD rate rise (1.6-1.9x) in every seed.

## 1. Cortical convergence

- **Train count.** No source gives the number of cortical inputs per STN neuron: PubMed searches found no count.
  The user's default was used: 100 trains per cell at 0.5 nS each (about 3 quanta of 0.16 nS; Chu et al. 2017), distal.
- **Calibration** (2 seeds, 3 s, `sweeps/gpe_F3b_scan.py`). The total arrival rate was the only free scalar:

  | total-rate scale | per train | arrivals per cell | healthy rate (PV+ / PV-) |
  |---|---|---|---|
  | x10 | 8 Hz | 800 /s | 2.0 Hz (5.0 / 1.2) |
  | x20 | 16 Hz | 1600 /s | 12.85 Hz (22.2 / 10.4) |

  x20 was adopted. The 5-seed healthy rate is 13.05 Hz.
- **Excitatory conductance needed.** The mean cortical conductance is about 6.0 nS per cell (1600 /s x 0.5 nS x 7.5 ms),
  i.e. 0.5x resting input conductance (~12 nS). The target is reached with plausible unitary sizes (0.5 nS, 16 Hz per
  train), so this result does not point to a missing glutamatergic source (thalamic Pf, PPN). None was added.
- **Effect on firing pattern.** Healthy bursting fell from about 33% of spikes (F3) to about 5%. Healthy CV fell from
  1.08 to 0.79. Both support the view that the oversized cortical units drove F3's irregular, bursty healthy state.

## 2. Direction check: healthy vs PD (5 seeds)

PD runs are 10 s with sustained beta; healthy runs are 3 s, with PPC from 20 s healthy runs.

| feature | healthy | PD | seeds in expected direction | role |
|---|---|---|---|---|
| normalised beta | 0.020 | 0.328 | 5/5 up | required, passes |
| PPC | -0.000 | 0.301 | 5/5 up | required, passes |
| synchrony | 0.011 | 0.058 | 5/5 up | required, passes |
| rate (Hz) | 13.05 | 8.45 | 0/5 up | reported only |
| CV | 0.79 | 0.86 | 0/5 down | reported only |
| bursting (fraction of spikes) | 0.054 | 0.043 | 0/5 up | reported only |
| beta fraction | 0.23 | 0.61 | 5/5 up | reported only |

- **All three required directions pass in every seed.** The effects are 3-40x larger than in F2c, where synchrony only
  reached 3 of 5 seeds under the same rule (`main_F3b/directions.csv`).
- **Rate still falls in PD**, in both cell types: PV+ 22.6 -> 13.9 Hz, PV- 10.6 -> 7.0 Hz. This is documented and was
  not tuned, as agreed. The experimental direction (Mallet 2008a) is a rise; F2c had one (14.1 -> 21.4 Hz).
- **CV and bursting** move against the expected directions, but both are small changes and neither is a criterion.
- **No cell is silent or below 1 Hz in any run.** There is no sign of depolarisation block.
- **Conductance state** (`main_F3b/F3b/conductance_rates.csv`):

  | state | delivered GPe | cortical | total synaptic / resting |
  |---|---|---|---|
  | healthy | 8.8 nS | 6.0 nS | 1.2x |
  | PD | 12.0 nS | 6.0 nS | 1.5x |

  The PD/healthy GPe conductance ratio is 1.37. Depression cancels most of the rate drop from 33.7 to 14.1 Hz, and
  the PD synapse scale of 1.45 then tips the balance.
- **n_eff.** Of the 19 axial profile bins, 2 are flagged with n_eff < 8.

## 3. Intervention survey (14 conditions x 5 seeds, PD, 3 s)

**Method.** Each intervention is compared with untreated F3b PD of the same seed (3 s; 8.38 Hz, normalised beta 0.305,
PPC 0.283, synchrony 0.054).
- "Toward healthy" means the change has the sign of healthy - PD from section 2.
- Verdicts: toward if at least 4/5 seeds agree; away if at most 1/5; mixed otherwise.
- Gap = mean change / (healthy - PD), the fraction of the PD-to-healthy gap closed. This is the same scale as v2 Table 6.
- Full outputs: `survey_F3b/survey_scores.csv`, `survey_F3b/v2_differences.csv`.

**Bursting sign.** In F3b, healthy bursts slightly *more* than PD (section 2). "Toward healthy" for bursting therefore
means more bursting, the opposite of v2's sense. Bursting is reported only and is listed separately below.

| intervention | rate change (v2) | normalised beta | PPC | synchrony | beta fraction |
|---|---|---|---|---|---|
| HCN x0.75 | +1% (+1%) | toward 4/5 (+0.03) | toward 4/5 (+0.02) | toward 4/5 (+0.01) | mixed 3/5 (+0.00) |
| HCN x0.5 | +3% (+1%) | toward 4/5 (+0.03) | toward 4/5 (+0.03) | mixed 2/5 (-0.01) | mixed 3/5 (-0.01) |
| HCN x0 | +7% (+9%) | toward 4/5 (+0.07) | toward 5/5 (+0.07) | mixed 3/5 (+0.02) | away 1/5 (-0.02) |
| Kir x0.8 | +5% (+5%) | toward 4/5 (+0.01) | away 1/5 (-0.01) | away 0/5 (-0.06) | away 0/5 (-0.03) |
| Kir x0.5 | +14% (+14%) | toward 4/5 (+0.01) | mixed 3/5 (-0.01) | away 0/5 (-0.16) | away 1/5 (-0.08) |
| Kir x0 | +29% (+27%) | toward 4/5 (+0.01) | mixed 3/5 (0.00) | away 0/5 (-0.34) | away 0/5 (-0.13) |
| CaT x0.9 | -18% (-19%) | away 1/5 (-0.06) | away 0/5 (-0.06) | toward 5/5 (+0.18) | toward 4/5 (+0.06) |
| CaT x0.8 | -35% (-36%) | away 0/5 (-0.16) | away 1/5 (-0.13) | toward 5/5 (+0.31) | toward 5/5 (+0.16) |
| Kv3.1 x1.1 | -13% (-6%) | away 1/5 (-0.08) | away 0/5 (-0.09) | toward 5/5 (+0.09) | mixed 3/5 (+0.03) |
| Kv3.1 x1.3 | -33% (-18%) | away 1/5 (-0.14) | away 0/5 (-0.17) | toward 5/5 (+0.25) | toward 4/5 (+0.11) |
| Kv3.1 x1.5 | -49% (-28%) | away 0/5 (-0.31) | away 0/5 (-0.28) | toward 5/5 (+0.41) | toward 5/5 (+0.18) |
| HCN x0.5 + Kv3.1 x1.3 | -30% (-17%) | away 0/5 (-0.12) | away 1/5 (-0.11) | toward 5/5 (+0.26) | toward 5/5 (+0.11) |
| CaT x0.9 + Kv3.1 x1.3 | -47% (-35%) | away 0/5 (-0.30) | away 0/5 (-0.27) | toward 5/5 (+0.36) | toward 5/5 (+0.20) |
| Kir x0.8 + Kv3.1 x1.3 | -29% (-13%) | away 0/5 (-0.16) | away 0/5 (-0.17) | toward 5/5 (+0.20) | toward 4/5 (+0.09) |

Each cell gives the verdict, the seeds toward healthy, and the gap in brackets. No cell is silent in any of the
70 intervention runs.

**One rule describes the whole survey: direction follows the rate change.**
- *Interventions that lower the rate* (CaT down, Kv3.1 up, all three combinations) move normalised beta and PPC away
  from healthy. They move synchrony and beta fraction toward healthy, consistently (5/5 for synchrony).
- *Interventions that raise the rate* (HCN and Kir block) do the opposite. Normalised beta moves slightly toward healthy.
  Synchrony is flat with HCN block and clearly away from healthy with Kir block.
- **A plausible reading, not tested here:** in F3b, beta is imposed by the beta-patterned GPe inhibition. Slower cells
  spend more of each cycle under inhibition control, so they phase-lock more (PPC up) and their spectra concentrate in
  beta. Faster cells escape the inhibition more often. The improved population synchrony seen at lower rate is then a
  side effect of lower rate, not a cure.
- **The rate changes themselves match v2 closely** for HCN, Kir and CaT. Kv3.1 rate effects are roughly twice v2's.

### Interventions whose direction differs from v2 Table 6

Compared on the shared readouts: v2 beta power vs F3b normalised beta, beta fraction, synchrony, and rate sign. A
"mixed" F3b verdict against a clear v2 direction is also listed. v2 has no PPC column.

**Beta (normalised beta here; beta power in v2) reverses in 9 of 14 interventions:**
- Kir x0.8 / x0.5 / x0 (v2 away; F3b toward 4/5). The effect is negligible: gap +0.005 to +0.007, vs v2 -0.29 to -2.64.
- CaT x0.9 and x0.8 (v2 toward, +0.42 and +1.02; F3b away, -0.06 and -0.16).
- Kv3.1 x1.1, x1.3 and x1.5 (v2 toward, +0.06 / +0.86 / +0.84; F3b away, -0.08 / -0.14 / -0.31).
- All three Kv3.1 x1.3 combinations (v2 toward, +0.64 to +0.92; F3b away, -0.12 to -0.30).

**Synchrony differs in 5:**
- HCN x0.75 (v2 away; F3b toward 4/5, but the gap is only +0.01).
- HCN x0.5 and x0 (v2 away; F3b mixed).
- Kv3.1 x1.1 (v2 away, -0.38; F3b toward 5/5, +0.09).
- HCN x0.5 + Kv3.1 x1.3 (v2 away, -0.18; F3b toward 5/5, +0.26).

**Beta fraction differs in 7:**
- HCN x0.75 and x0.5 (v2 toward; F3b mixed).
- HCN x0 (v2 toward, +1.33; F3b away 1/5, -0.02).
- Kir x0.8 (v2 toward, +0.03; F3b away 0/5, -0.03).
- CaT x0.9 and x0.8, and CaT x0.9 + Kv3.1 x1.3 (v2 away; F3b toward).
- Kv3.1 x1.1 (v2 away; F3b mixed).

**Rate sign:** no intervention differs from v2.

**Bursting** (reported only; opposite sign convention, see above). The verdict label differs from v2 in 13 of 14
interventions; the exception is HCN x0.5 + Kv3.1 x1.3. In raw terms, bursting rises with HCN block (+0.4 to +1.4 of the
gap) and falls with every other intervention. Because F3b's own healthy-PD bursting difference is small and reversed,
these labels say little about rescue.

### The two v2 claims most at risk

- **"Kir block worsens beta."** Partly upheld. Beta power is unchanged (gap below 0.01). But synchrony (up to -0.34 of
  the gap at Kir x0) and beta fraction (up to -0.13) clearly worsen. The claim holds for synchrony and beta fraction,
  not for beta power.
- **"Kv3.1 x1.3 is the most rate-efficient rescue."** Not upheld. In F3b, Kv3.1 x1.3 moves normalised beta and PPC away
  from healthy in at least 4 of 5 seeds, at -33% rate. Only HCN x0.75 moves all of beta, PPC and synchrony toward healthy
  together (4/5 each), and only by 1-3% of the gap.

**Undermined earlier tables.** v2 Table 6's beta-based ranking of the CaT and Kv3.1 rescues, and of their combinations,
does not survive the F3b input model. It should not be cited as a model prediction without that caveat.

## 4. Rate-direction attribution (PD only, 3 s, 5 seeds)

**Conditions** (`sweeps/gpe_F3b_attrib.py`, `attrib_F3b/attribution.csv`, `attrib_F3b/directions.csv`). Each is
compared with F3b healthy (3 s; PPC from healthy20):
- **untreated:** F3b PD as surveyed (3 s);
- **scale x1.0:** GPe->STN state synapse scale 1.0 instead of 1.45, with depression kept;
- **no depression, matched:** `cfg.gpe_std` None, unitary 0.498 nS (instead of 6.82 nS), chosen analytically so the
  mean delivered PD GPe conductance equals the F3b healthy mean (8.76 nS). Config `F3b_nostd_matched`.

| condition | PD rate (PV+ / PV-) | PD / healthy rate | mean GPe g, PD (healthy 8.76 nS) | norm beta | PPC | sync | seeds in expected direction (rate, beta, PPC, sync, CV, bursts) |
|---|---|---|---|---|---|---|---|
| untreated | 8.4 Hz (14.3 / 6.8) | 0.64 (0.62-0.67) | 11.97 nS (1.37x) | 0.305 | 0.283 | 0.054 | 0, 5, 5, 5, 0, 0 |
| scale x1.0 | 25.1 Hz (35.7 / 22.4) | 1.93 (1.87-1.98) | 8.26 nS (0.94x) | 0.180 | 0.168 | 0.112 | 5, 5, 5, 5, 5, 5 |
| no depression, matched | 21.3 Hz (31.3 / 18.8) | 1.64 (1.61-1.67) | 8.78 nS (1.00x) | 0.200 | 0.191 | 0.102 | 5, 5, 5, 5, 5, 5 |

The data reference is Mallet 2008a: PD rate ~32 Hz, PD/healthy ratio ~2.2. Scale x1.0 comes closest (25 Hz, 1.9x).
No cell is silent or below 1 Hz.

**What this attributes.** F3b's rate reversal comes from the mean GPe conductance in PD being 1.37x healthy, not from
the depression dynamics themselves:
- *Why 1.37x.* Depression makes the delivered conductance per train almost independent of GP rate: rate x R0 is 1.50
  in healthy (33.7 Hz) and 1.41 in PD (14.1 Hz). So the GP rate drop no longer reduces inhibition. The PD synapse
  scale x1.45 then makes PD inhibition stronger than healthy.
- *Removing either factor restores the rise.* Dropping the x1.45 (mean GPe g 0.94x healthy) or replacing depression with
  a static synapse at matched mean conductance (1.00x) gives a rate rise in every seed.
- *Patterning drives the rise.* At equal mean GPe conductance, the beta-patterned PD inhibition still raises the rate
  1.6x. Clustering inhibition into beta cycles leaves windows of release, which drive spiking.
- *The other reported directions follow.* Both conditions also show CV down and bursting up. So the "reported only"
  failures of section 2 belong to the same 1.37x conductance excess.
- *Beta stays strong.* Normalised beta, PPC and synchrony all remain far above healthy in both conditions (5/5). Beta
  is somewhat weaker than untreated (normalised beta 0.18-0.20 vs 0.30), but synchrony is about 2x higher.

**What it does not settle.**
- The matched condition was tuned to the healthy mean by construction. It shows that the reversal sits in the mean
  conductance ratio, not that 0.498 nS is a data value.
- Which input is off remains open: the x1.45 (Chu et al. 2015, mIPSC frequency x amplitude in slices), the Atherton
  depression parameters (U was fitted), or the unitary 6.82 nS. Each is a candidate.
- Placement was not varied.

**Consequence for the survey.** The survey ran in the untreated F3b PD state, where rate falls in PD. Its "direction
follows rate" rule (section 3) may be specific to that state. Re-running the survey on the scale x1.0 PD state would test
this. Not done; it needs a decision on which PD state to adopt.

## Files

- **Configs and specs:** `src/configs.py` (`F3b_base`, `F3b`, `F3B_NOSTD_MATCHED_NS`); `sweeps/gpe_F3b_scan.py`,
  `sweeps/gpe_F3b.py`, `sweeps/gpe_F3b_survey.py` (chunked with `SURVEY_ONLY`), `sweeps/gpe_F3b_attrib.py`.
- **Analysis:** `results/gpe_openloop_F3/analyze_F3.py main|survey|attrib F3b`.
- **Outputs:** `main_F3b/`, `survey_F3b/`, `attrib_F3b/`.
