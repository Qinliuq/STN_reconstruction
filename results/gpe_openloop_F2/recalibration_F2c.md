# Configuration F2c: healthy recalibration and corrected coherence criterion (2026-12-08)

## Healthy recalibration
- Target: population-mean STN rate 13.8-14.6 Hz (Mallet et al. 2008a, controls, cortical activation). The 45 held-out rat
  units are lesioned and are used for PD only.
- Knob: **cortical conductance per arrival** × s (`cfg.ctx_drive_scale`, src/stn_inputs.py), the same in healthy and PD.
  Arrival statistics, GPe rates, depth, convergence (95), GPe synapse scale 1.45 (PD) and intrinsic properties unchanged.
- Scan (95 trains, seeds 1-4, 3 s; sweeps/gpe_F2c_scan.py), mean rate all cells (PV+, PV-):
  s 0.80: 13.65 (29.3, 9.6); 0.85: 14.84 (30.6, 10.7); 0.90: 16.04 (32.0, 11.9); 0.95: 17.37 (33.5, 13.2); 1.00: 18.65.
  Linear interpolation to 14.2 Hz gives 0.823; **s = 0.82** used.
- Result (8 seeds, 3 s): 95 trains 14.27 ± 0.30 Hz (PV+ 29.95, PV- 10.18); 57 trains 14.48; 130 trains 14.35. All in
  Mallet's control range. No cell below 5 Hz in any of the 24 x 58 cell-runs; lowest PV- cell 5.6 Hz (95 trains),
  PV- 5th percentile 7.2 Hz.

## Coherence criterion
- Mallet's rule as implemented (1 s Hanning segments, 100 s, 15-30 Hz, >= 2 consecutive bins above the p = 0.05 limit)
  gives 9.7 % false-positive pairs for independent Poisson trains (14,160 pairs), vs Mallet's control 0.6 % (3/491).
- Alternatives (false positives): Bonferroni per-bin alpha 0.05/16: 0.14 %; two significant bins >= 3 bins apart at
  alpha 0.05: 13.2 % (worse: more bin pairs are tested).
- **Corrected criterion: Mallet's two-consecutive-bin rule at a per-bin alpha of 0.0074** (limit 0.048 for 100
  segments), fitted so that healthy false positives are 0.62 %; held-out healthy trains: 0.66 %.
- **Refitted PD depth at f = 0.82, sustained beta: 0.549** (check at 0.549: 48.1 ± 3.5 % coherent pairs, 4 samples
  of 1770 pairs; the curve is steep, 28.8 % at 0.5 and 60.4 % at 0.6). Full depth 1.0: 68.8 %.
  The same depth is used for patient episodes (not recalibrated); with episodes it gives 1.9 % coherent pairs.
- Files: coherence_criterion.py/.json/.png/.log. (depth_calib.* holds the superseded 0.447 fit with the uncorrected rule.)
