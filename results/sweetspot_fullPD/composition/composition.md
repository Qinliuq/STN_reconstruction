# Composition in the full PD state: F-P / F-U vs a placement noise floor

(analyze_composition.py; runs sweeps/sweetspot_fullPD_comp.py, LFP off; decision rule in the script header, fixed before seeds 4-6 were analysed)

Seeds: [1, 2, 3, 4, 5, 6]. Ratio = seed-matched PD - healthy raw beta profile ratio. Composition C = F-P / F-U (placement 1); noise floor N = F-U2 / F-U (uniform PV+, placement 2 vs 1). x = 1 labelled dorsolateral.

## Verdict: **no measurable composition effect**

seed-mean F-P/F-U inside the placement noise band at every position, global test not significant.

## 1. Is F-P / F-U different from 1?

- Seed mean ranges 0.900 - 1.005; per-position SD across seeds (log) 0.020 - 0.108.
- Pointwise 95% t-interval excludes 1 at: 0.15, 0.20, 0.25 (uncorrected, 19 correlated positions).
- Global sign-flip test, max_x |mean log C|: 1.111x, p = 0.062 (64 sign patterns; smallest possible p 0.031). Same test on the noise floor: 1.055x, p = 0.125.

## 2. Consistent shape across seeds?

- Composition: mean pairwise r of seed profiles 0.21 (range -0.80 to 0.90); leave-one-out r 0.64, -0.58, 0.79, 0.60, 0.51, 0.69.
- Noise floor: mean pairwise r -0.05 (range -0.83 to 0.92); leave-one-out r 0.02, -0.45, 0.52, -0.56, 0.14, 0.37.
- A fixed network difference (either the composition or the placement) is the same in every input seed, so either ratio can have a seed-consistent shape; what matters is whether the composition one exceeds the floor.

## 3. Against the placement noise floor

- Seed-mean composition inside the floor band (1 x exp(+-2 RMS of log N over seeds)) at 19/19 positions.
- Fraction of each composition seed curve inside the band: 1.00, 1.00, 0.74, 1.00, 0.74, 0.95.
- RMS_x |log R| per seed: composition 0.04, 0.03, 0.12, 0.05, 0.11, 0.06 (mean 0.070), floor 0.03, 0.08, 0.04, 0.03, 0.10, 0.04 (mean 0.053); paired sign-flip p = 0.438.

## 4. Beta-rate correlation (reported, not gated)

- Composition: r(C, rate ratio) seed mean profile 0.88; by seed 0.44, -0.34, 0.82, 0.18, 0.80, 0.89. Rate ratio range 0.970 - 1.017.
- Noise floor: by seed 0.66, 0.38, -0.14, 0.76, -0.28, 0.71; rate ratio range 0.990 - 1.002.

## Cross-check: LFP-recorded pairs vs non-LFP pairs (same seeds)

- Seeds [1, 2, 3]: RMS of the difference in log C 0.001; RMS |log C| with LFP 0.077, without 0.077; r by seed 1.00, 1.00, 1.00.

## Profiles (seed mean)

| x | 0.05 | 0.10 | 0.15 | 0.20 | 0.25 | 0.30 | 0.35 | 0.40 | 0.45 | 0.50 | 0.55 | 0.60 | 0.65 | 0.70 | 0.75 | 0.80 | 0.85 | 0.90 | 0.95 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| F-P/F-U mean | 0.942 | 0.922 | 0.907 | 0.900 | 0.904 | 0.919 | 0.941 | 0.965 | 0.986 | 1.000 | 1.005 | 1.003 | 0.998 | 0.993 | 0.989 | 0.986 | 0.985 | 0.986 | 0.989 |
| 95% CI lo | 0.841 | 0.842 | 0.835 | 0.826 | 0.825 | 0.837 | 0.863 | 0.898 | 0.932 | 0.955 | 0.964 | 0.962 | 0.957 | 0.956 | 0.957 | 0.961 | 0.964 | 0.962 | 0.957 |
| 95% CI hi | 1.056 | 1.009 | 0.985 | 0.981 | 0.991 | 1.008 | 1.025 | 1.037 | 1.044 | 1.047 | 1.047 | 1.045 | 1.040 | 1.032 | 1.022 | 1.011 | 1.006 | 1.010 | 1.021 |
| floor F-U2/F-U mean | 0.959 | 0.951 | 0.948 | 0.948 | 0.953 | 0.961 | 0.970 | 0.976 | 0.975 | 0.970 | 0.965 | 0.965 | 0.971 | 0.980 | 0.987 | 0.989 | 0.986 | 0.981 | 0.975 |
| band lo | 0.870 | 0.867 | 0.861 | 0.857 | 0.859 | 0.870 | 0.883 | 0.891 | 0.893 | 0.892 | 0.891 | 0.895 | 0.904 | 0.914 | 0.921 | 0.922 | 0.918 | 0.909 | 0.897 |
| band hi | 1.149 | 1.154 | 1.161 | 1.167 | 1.164 | 1.150 | 1.133 | 1.123 | 1.120 | 1.121 | 1.122 | 1.117 | 1.106 | 1.094 | 1.086 | 1.084 | 1.089 | 1.100 | 1.115 |
| rate ratio F-P/F-U | 0.970 | 0.972 | 0.974 | 0.977 | 0.980 | 0.984 | 0.988 | 0.993 | 0.998 | 1.002 | 1.006 | 1.010 | 1.013 | 1.015 | 1.017 | 1.016 | 1.016 | 1.015 | 1.014 |
| reduced state F-P/F-U | 0.947 | 0.956 | 0.967 | 0.978 | 0.987 | 0.994 | 1.000 | 1.006 | 1.013 | 1.019 | 1.023 | 1.027 | 1.032 | 1.038 | 1.044 | 1.049 | 1.052 | 1.053 | 1.052 |
