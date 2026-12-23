# Interventions, full PD state: tables (analyze_interventions.py)

## Runs with a silent cell or a cell < 1 Hz (fail for that run)

none

## Untreated full PD vs healthy (seed means; seeds up)

| N | seeds | rate | burst_rate | burst_frac | cv | norm_beta | ppc | sync | beta_frac | nu_m | raw_beta |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 58 | 5 | 13 -> 21 (5/5 up) | 0.21 -> 2.48 (5/5 up) | 0.0545 -> 0.386 (5/5 up) | 0.786 -> 1.07 (5/5 up) | 0.0236 -> 0.119 (5/5 up) | -0.0024 -> 0.116 (5/5 up) | 0.0121 -> 0.0478 (5/5 up) | 0.242 -> 0.695 (5/5 up) | 1.91 -> 7.33 (5/5 up) | 3.63 -> 53.8 (5/5 up) |
| 600 | 3 | 12.6 -> 21.1 (3/3 up) | 0.214 -> 2.44 (3/3 up) | 0.0558 -> 0.38 (3/3 up) | 0.783 -> 1.08 (3/3 up) | 0.00364 -> 0.116 (3/3 up) | -0.000667 -> 0.118 (3/3 up) | 0.00146 -> 0.0458 (3/3 up) | 0.275 -> 0.902 (3/3 up) | 0.64 -> 7.24 (3/3 up) | 0.541 -> 52.5 (3/3 up) |

## Q1. Sign of (intervention - untreated PD): reduced / full, 58 cells

Reduced = F3b survey (GPe change only, x1.45, skew-normal PV+), full = this run. FLIP = sign changes.

| intervention | rate_change_full_pct | rate | burst_rate | burst_frac | cv | norm_beta | ppc | sync | beta_frac | nu_m | raw_beta |
|---|---|---|---|---|---|---|---|---|---|---|---|
| hcn0.75 | 1.3 | +/+ | n/a/+ | +/+ | +/+ | -/- | -/- | -/- | -/+ FLIP | n/a/+ | -/+ FLIP |
| hcn0.5 | 2.5 | +/+ | n/a/+ | +/+ | +/+ | -/- | -/- | +/- FLIP | +/+ | n/a/+ | +/+ |
| hcn0 | 4.4 | +/+ | n/a/+ | +/+ | +/+ | -/- | -/- | -/- | +/+ | n/a/+ | +/+ |
| kir0.8 | 1.2 | +/+ | n/a/- | -/- | -/- | -/+ FLIP | +/+ | +/+ | +/+ | n/a/+ | +/+ |
| kir0.5 | 3.1 | +/+ | n/a/- | -/- | -/- | -/+ FLIP | +/+ | +/+ | +/+ | n/a/+ | +/+ |
| kir0 | 6.9 | +/+ | n/a/+ | -/- | -/- | -/+ FLIP | -/+ FLIP | +/+ | +/+ | n/a/+ | +/+ |
| cat0.9 | -8.9 | -/- | n/a/- | -/- | -/+ FLIP | +/+ | +/+ | -/- | -/+ FLIP | n/a/- | -/- |
| cat0.8 | -18.5 | -/- | n/a/- | -/- | -/- | +/+ | +/+ | -/- | -/- | n/a/- | -/- |
| kv31x1.1 | -5.1 | -/- | n/a/- | -/- | -/- | +/+ | +/+ | -/+ FLIP | -/+ FLIP | n/a/- | -/- |
| kv31x1.3 | -13.5 | -/- | n/a/- | -/- | -/- | +/+ | +/+ | -/- | -/- | n/a/- | -/- |
| kv31x1.5 | -20.9 | -/- | n/a/- | -/- | -/- | +/+ | +/+ | -/- | -/- | n/a/- | -/- |
| hcn0.5_kv31x1.3 | -10.9 | -/- | n/a/- | -/- | -/- | +/+ | +/+ | -/- | -/- | n/a/- | -/- |
| cat0.9_kv31x1.3 | -22.2 | -/- | n/a/- | -/- | -/- | +/+ | +/+ | -/- | -/- | n/a/- | -/- |
| kir0.8_kv31x1.3 | -12.3 | -/- | n/a/- | -/- | -/- | +/+ | +/+ | -/+ FLIP | -/- | n/a/- | -/- |

Flips: 12 of 112 comparable signs.

### Rule "lower rate <-> higher per-spike beta"

| intervention | reduced_norm_beta | reduced_ppc | full_norm_beta | full_ppc |
|---|---|---|---|---|
| hcn0.75 | holds | holds | holds | holds |
| hcn0.5 | holds | holds | holds | holds |
| hcn0 | holds | holds | holds | holds |
| kir0.8 | holds | breaks | breaks | breaks |
| kir0.5 | holds | breaks | breaks | breaks |
| kir0 | holds | holds | breaks | breaks |
| cat0.9 | holds | holds | holds | holds |
| cat0.8 | holds | holds | holds | holds |
| kv31x1.1 | holds | holds | holds | holds |
| kv31x1.3 | holds | holds | holds | holds |
| kv31x1.5 | holds | holds | holds | holds |
| hcn0.5_kv31x1.3 | holds | holds | holds | holds |
| cat0.9_kv31x1.3 | holds | holds | holds | holds |
| kir0.8_kv31x1.3 | holds | holds | holds | holds |

- reduced_norm_beta: holds for 14/14 interventions
- reduced_ppc: holds for 12/14 interventions
- full_norm_beta: holds for 11/14 interventions
- full_ppc: holds for 11/14 interventions

## Full state: seeds toward healthy per readout

| intervention | N | n | fail_runs | rate_change_pct | rate_toward | burst_rate_toward | burst_frac_toward | cv_toward | norm_beta_toward | ppc_toward | sync_toward | beta_frac_toward | nu_m_toward | raw_beta_toward |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hcn0.75 | 58 | 5 | 0 | 1.26 | 0/5 | 0/5 | 1/5 | 1/5 | 3/5 | 3/5 | 2/5 | 1/5 | 0/5 | 0/5 |
| hcn0.5 | 58 | 5 | 0 | 2.5 | 0/5 | 0/5 | 0/5 | 0/5 | 4/5 | 5/5 | 2/5 | 1/5 | 0/5 | 0/5 |
| hcn0 | 58 | 5 | 0 | 4.4 | 0/5 | 0/5 | 0/5 | 0/5 | 5/5 | 5/5 | 3/5 | 1/5 | 1/5 | 1/5 |
| kir0.8 | 58 | 5 | 0 | 1.2 | 0/5 | 3/5 | 5/5 | 5/5 | 1/5 | 2/5 | 0/5 | 1/5 | 0/5 | 0/5 |
| kir0.5 | 58 | 5 | 0 | 3.14 | 0/5 | 3/5 | 4/5 | 4/5 | 2/5 | 1/5 | 0/5 | 0/5 | 0/5 | 0/5 |
| kir0 | 58 | 5 | 0 | 6.86 | 0/5 | 2/5 | 4/5 | 5/5 | 1/5 | 1/5 | 0/5 | 0/5 | 0/5 | 0/5 |
| cat0.9 | 58 | 5 | 0 | -8.93 | 5/5 | 5/5 | 5/5 | 3/5 | 0/5 | 0/5 | 4/5 | 3/5 | 5/5 | 5/5 |
| cat0.8 | 58 | 5 | 0 | -18.5 | 5/5 | 5/5 | 5/5 | 5/5 | 0/5 | 0/5 | 4/5 | 5/5 | 5/5 | 5/5 |
| kv31x1.1 | 58 | 5 | 0 | -5.11 | 5/5 | 5/5 | 5/5 | 5/5 | 0/5 | 0/5 | 1/5 | 0/5 | 5/5 | 5/5 |
| kv31x1.3 | 58 | 5 | 0 | -13.5 | 5/5 | 5/5 | 5/5 | 5/5 | 0/5 | 0/5 | 3/5 | 3/5 | 5/5 | 5/5 |
| kv31x1.5 | 58 | 5 | 0 | -20.9 | 5/5 | 5/5 | 5/5 | 5/5 | 0/5 | 0/5 | 3/5 | 5/5 | 5/5 | 5/5 |
| hcn0.5_kv31x1.3 | 58 | 5 | 0 | -10.9 | 5/5 | 5/5 | 5/5 | 5/5 | 0/5 | 0/5 | 3/5 | 4/5 | 5/5 | 5/5 |
| cat0.9_kv31x1.3 | 58 | 5 | 0 | -22.2 | 5/5 | 5/5 | 5/5 | 5/5 | 0/5 | 0/5 | 4/5 | 5/5 | 5/5 | 5/5 |
| kir0.8_kv31x1.3 | 58 | 5 | 0 | -12.3 | 5/5 | 5/5 | 5/5 | 5/5 | 0/5 | 0/5 | 2/5 | 3/5 | 5/5 | 5/5 |
| hcn0.5 | 600 | 3 | 0 | 2.22 | 0/3 | 0/3 | 0/3 | 0/3 | 3/3 | 3/3 | 3/3 | 2/3 | 0/3 | 0/3 |
| kv31x1.3 | 600 | 3 | 0 | -13.4 | 3/3 | 3/3 | 3/3 | 3/3 | 0/3 | 0/3 | 2/3 | 3/3 | 3/3 | 3/3 |
| kv31x1.5 | 600 | 3 | 0 | -20.6 | 3/3 | 3/3 | 3/3 | 3/3 | 0/3 | 0/3 | 3/3 | 3/3 | 3/3 | 3/3 |
| cat0.9_kv31x1.3 | 600 | 3 | 0 | -21.7 | 3/3 | 3/3 | 3/3 | 3/3 | 0/3 | 0/3 | 3/3 | 3/3 | 3/3 | 3/3 |

## Full state: fraction of the PD-healthy gap closed

| intervention | N | rate_gap | burst_rate_gap | burst_frac_gap | cv_gap | norm_beta_gap | ppc_gap | sync_gap | beta_frac_gap | nu_m_gap | raw_beta_gap |
|---|---|---|---|---|---|---|---|---|---|---|---|
| hcn0.75 | 58 | -0.033 | -0.0426 | -0.0341 | -0.0135 | 0.0134 | 0.0109 | 0.00576 | -0.00523 | -0.0114 | -0.0184 |
| hcn0.5 | 58 | -0.0653 | -0.0681 | -0.0476 | -0.0271 | 0.0325 | 0.0297 | 0.0141 | -0.0179 | -0.0167 | -0.0275 |
| hcn0 | 58 | -0.115 | -0.131 | -0.0911 | -0.0473 | 0.081 | 0.0674 | 0.0235 | -0.0159 | -0.0141 | -0.0233 |
| kir0.8 | 58 | -0.0315 | 0.00426 | 0.0175 | 0.0139 | -0.017 | -0.0129 | -0.0493 | -0.0134 | -0.0243 | -0.0385 |
| kir0.5 | 58 | -0.0822 | 0.00365 | 0.037 | 0.0295 | -0.022 | -0.0244 | -0.0843 | -0.0503 | -0.0545 | -0.0873 |
| kir0 | 58 | -0.179 | -0.0146 | 0.0519 | 0.0591 | -0.0655 | -0.042 | -0.147 | -0.0845 | -0.129 | -0.213 |
| cat0.9 | 58 | 0.233 | 0.195 | 0.117 | -0.00173 | -0.1 | -0.0974 | 0.064 | -0.00436 | 0.068 | 0.105 |
| cat0.8 | 58 | 0.483 | 0.409 | 0.277 | 0.0285 | -0.193 | -0.19 | 0.117 | 0.023 | 0.163 | 0.243 |
| kv31x1.1 | 58 | 0.134 | 0.173 | 0.148 | 0.0703 | -0.0855 | -0.0615 | -0.0267 | -0.0232 | 0.0244 | 0.0385 |
| kv31x1.3 | 58 | 0.353 | 0.456 | 0.403 | 0.187 | -0.176 | -0.151 | 0.0228 | 0.00722 | 0.1 | 0.154 |
| kv31x1.5 | 58 | 0.546 | 0.646 | 0.583 | 0.305 | -0.271 | -0.234 | 0.0527 | 0.0341 | 0.168 | 0.25 |
| hcn0.5_kv31x1.3 | 58 | 0.284 | 0.398 | 0.354 | 0.174 | -0.113 | -0.104 | 0.0323 | 0.0234 | 0.0913 | 0.14 |
| cat0.9_kv31x1.3 | 58 | 0.58 | 0.617 | 0.536 | 0.237 | -0.302 | -0.26 | 0.0581 | 0.0205 | 0.176 | 0.261 |
| kir0.8_kv31x1.3 | 58 | 0.321 | 0.453 | 0.406 | 0.197 | -0.188 | -0.159 | -0.0126 | 0.000849 | 0.0782 | 0.121 |
| hcn0.5 | 600 | -0.055 | -0.07 | -0.0488 | -0.0233 | 0.0329 | 0.0296 | 0.0105 | 0.00026 | -0.00585 | -0.0108 |
| kv31x1.3 | 600 | 0.332 | 0.467 | 0.416 | 0.212 | -0.142 | -0.142 | 0.00598 | 0.00724 | 0.0831 | 0.147 |
| kv31x1.5 | 600 | 0.51 | 0.642 | 0.581 | 0.311 | -0.222 | -0.214 | 0.0311 | 0.0122 | 0.136 | 0.235 |
| cat0.9_kv31x1.3 | 600 | 0.537 | 0.595 | 0.511 | 0.222 | -0.228 | -0.218 | 0.0397 | 0.0104 | 0.147 | 0.253 |

## Q2. Ranking on absolute beta output (mean gap closed of nu*m and population raw beta), N = 58

| intervention | abs_gap | nu_m_gap | nu_m_toward | raw_beta_gap | raw_beta_toward | rate_change_pct | norm_beta_gap | norm_beta_toward | fail_runs |
|---|---|---|---|---|---|---|---|---|---|
| cat0.9_kv31x1.3 | 0.218 | 0.176 | 5/5 | 0.261 | 5/5 | -22.2 | -0.302 | 0/5 | 0 |
| kv31x1.5 | 0.209 | 0.168 | 5/5 | 0.25 | 5/5 | -20.9 | -0.271 | 0/5 | 0 |
| cat0.8 | 0.203 | 0.163 | 5/5 | 0.243 | 5/5 | -18.5 | -0.193 | 0/5 | 0 |
| kv31x1.3 | 0.127 | 0.1 | 5/5 | 0.154 | 5/5 | -13.5 | -0.176 | 0/5 | 0 |
| hcn0.5_kv31x1.3 | 0.116 | 0.0913 | 5/5 | 0.14 | 5/5 | -10.9 | -0.113 | 0/5 | 0 |
| kir0.8_kv31x1.3 | 0.0994 | 0.0782 | 5/5 | 0.121 | 5/5 | -12.3 | -0.188 | 0/5 | 0 |
| cat0.9 | 0.0867 | 0.068 | 5/5 | 0.105 | 5/5 | -8.93 | -0.1 | 0/5 | 0 |
| kv31x1.1 | 0.0315 | 0.0244 | 5/5 | 0.0385 | 5/5 | -5.11 | -0.0855 | 0/5 | 0 |
| hcn0.75 | -0.0149 | -0.0114 | 0/5 | -0.0184 | 0/5 | 1.26 | 0.0134 | 3/5 | 0 |
| hcn0 | -0.0187 | -0.0141 | 1/5 | -0.0233 | 1/5 | 4.4 | 0.081 | 5/5 | 0 |
| hcn0.5 | -0.0221 | -0.0167 | 0/5 | -0.0275 | 0/5 | 2.5 | 0.0325 | 4/5 | 0 |
| kir0.8 | -0.0314 | -0.0243 | 0/5 | -0.0385 | 0/5 | 1.2 | -0.017 | 1/5 | 0 |
| kir0.5 | -0.0709 | -0.0545 | 0/5 | -0.0873 | 0/5 | 3.14 | -0.022 | 2/5 | 0 |
| kir0 | -0.171 | -0.129 | 0/5 | -0.213 | 0/5 | 6.86 | -0.0655 | 1/5 | 0 |

## Q2. Ranking on absolute beta output (mean gap closed of nu*m and population raw beta), N = 603

| intervention | abs_gap | nu_m_gap | nu_m_toward | raw_beta_gap | raw_beta_toward | rate_change_pct | norm_beta_gap | norm_beta_toward | fail_runs |
|---|---|---|---|---|---|---|---|---|---|
| cat0.9_kv31x1.3 | 0.2 | 0.147 | 3/3 | 0.253 | 3/3 | -21.7 | -0.228 | 0/3 | 0 |
| kv31x1.5 | 0.185 | 0.136 | 3/3 | 0.235 | 3/3 | -20.6 | -0.222 | 0/3 | 0 |
| kv31x1.3 | 0.115 | 0.0831 | 3/3 | 0.147 | 3/3 | -13.4 | -0.142 | 0/3 | 0 |
| hcn0.5 | -0.00833 | -0.00585 | 0/3 | -0.0108 | 0/3 | 2.22 | 0.0329 | 3/3 | 0 |

## A2 pick: rate and bursting toward healthy (mean gap closed, rate / burst rate / burst fraction, each capped at 1), 58 cells

| intervention | rb_gap | rate_gap | burst_rate_gap | burst_frac_gap | rate_change_pct |
|---|---|---|---|---|---|
| kv31x1.5 | 0.592 | 0.546 | 0.646 | 0.583 | -20.9 |
| cat0.9_kv31x1.3 | 0.578 | 0.58 | 0.617 | 0.536 | -22.2 |
| kir0.8_kv31x1.3 | 0.393 | 0.321 | 0.453 | 0.406 | -12.3 |
| cat0.8 | 0.389 | 0.483 | 0.409 | 0.277 | -18.5 |
| hcn0.5_kv31x1.3 | 0.345 | 0.284 | 0.398 | 0.354 | -10.9 |
| cat0.9 | 0.182 | 0.233 | 0.195 | 0.117 | -8.93 |
| kv31x1.1 | 0.151 | 0.134 | 0.173 | 0.148 | -5.11 |
| kir0.8 | -0.00324 | -0.0315 | 0.00426 | 0.0175 | 1.2 |
| kir0.5 | -0.0138 | -0.0822 | 0.00365 | 0.037 | 3.14 |
| hcn0.75 | -0.0366 | -0.033 | -0.0426 | -0.0341 | 1.26 |
| kir0 | -0.0473 | -0.179 | -0.0146 | 0.0519 | 6.86 |
| hcn0 | -0.112 | -0.115 | -0.131 | -0.0911 | 4.4 |

## Q3. 58 -> 603 consistency, full state

| intervention | readout | sign_58 | sign_603 | toward_58 | toward_603 | gap_58 | gap_603 | flip |
|---|---|---|---|---|---|---|---|---|
| hcn0.5 | rate | + | + | 0/5 | 0/3 | -0.0653 | -0.055 | False |
| hcn0.5 | burst_rate | + | + | 0/5 | 0/3 | -0.0681 | -0.07 | False |
| hcn0.5 | burst_frac | + | + | 0/5 | 0/3 | -0.0476 | -0.0488 | False |
| hcn0.5 | cv | + | + | 0/5 | 0/3 | -0.0271 | -0.0233 | False |
| hcn0.5 | norm_beta | - | - | 4/5 | 3/3 | 0.0325 | 0.0329 | False |
| hcn0.5 | ppc | - | - | 5/5 | 3/3 | 0.0297 | 0.0296 | False |
| hcn0.5 | sync | - | - | 2/5 | 3/3 | 0.0141 | 0.0105 | False |
| hcn0.5 | beta_frac | + | - | 1/5 | 2/3 | -0.0179 | 0.00026 | True |
| hcn0.5 | nu_m | + | + | 0/5 | 0/3 | -0.0167 | -0.00585 | False |
| hcn0.5 | raw_beta | + | + | 0/5 | 0/3 | -0.0275 | -0.0108 | False |
| kv31x1.3 | rate | - | - | 5/5 | 3/3 | 0.353 | 0.332 | False |
| kv31x1.3 | burst_rate | - | - | 5/5 | 3/3 | 0.456 | 0.467 | False |
| kv31x1.3 | burst_frac | - | - | 5/5 | 3/3 | 0.403 | 0.416 | False |
| kv31x1.3 | cv | - | - | 5/5 | 3/3 | 0.187 | 0.212 | False |
| kv31x1.3 | norm_beta | + | + | 0/5 | 0/3 | -0.176 | -0.142 | False |
| kv31x1.3 | ppc | + | + | 0/5 | 0/3 | -0.151 | -0.142 | False |
| kv31x1.3 | sync | - | - | 3/5 | 2/3 | 0.0228 | 0.00598 | False |
| kv31x1.3 | beta_frac | - | - | 3/5 | 3/3 | 0.00722 | 0.00724 | False |
| kv31x1.3 | nu_m | - | - | 5/5 | 3/3 | 0.1 | 0.0831 | False |
| kv31x1.3 | raw_beta | - | - | 5/5 | 3/3 | 0.154 | 0.147 | False |

Sign flips 58 -> 603: 1 of 20.

Reduced state (x1.0, results/scaleup) signs for the same two, for reference:

| intervention | size | rate | burst_rate | burst_frac | cv | norm_beta | ppc | sync | beta_frac | nu_m | raw_beta |
|---|---|---|---|---|---|---|---|---|---|---|---|
| hcn0.5 | 58 | + | n/a | + | + | - | - | - | + | n/a | n/a |
| hcn0.5 | 600 | + | n/a | + | + | - | - | - | - | n/a | n/a |
| kv31x1.3 | 58 | - | n/a | - | + | + | + | - | - | n/a | n/a |
| kv31x1.3 | 600 | - | n/a | - | + | + | + | - | - | n/a | n/a |

## Q4. Sweet spot at 603 cells (PD - healthy)

| cond | n | raw_beta_x_max | raw_beta_x_max_seeds | raw_beta_dv | raw_beta_dv_seeds | raw_beta_peak | nu_m_x_max | nu_m_dv | lfp_mid_max_pair | lfp_mid_where | lfp_mid_where_seeds | lfp_mid_dorsal_over_interior | lfp_mid_x_max_interior | lfp_above_max_pair | lfp_above_where | lfp_above_where_seeds | lfp_above_dorsal_over_interior | lfp_above_x_max_interior | raw_beta_shift | lfp_mid_shift | lfp_above_shift | moves_sweet_spot | scale_vs_untreated |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PD | 3 | 0.95 | 0.95 0.95 0.95 | 4.86 | 4.34 4.75 5.61 | 100 | 0.95 | 2.18 | 0.95 | dorsal end | dorsal end, dorsal end, dorsal end | 2.51 | 0.65 | 0.95 | dorsal end | dorsal end, dorsal end, dorsal end | 1.95 | 0.85 | 0 | 0 | 0 | False | 1 |
| hcn0.5 | 3 | 0.95 | 0.95 0.95 0.95 | 4.86 | 4.32 4.80 5.57 | 101 | 0.95 | 2.18 | 0.95 | dorsal end | dorsal end, dorsal end, dorsal end | 2.52 | 0.65 | 0.95 | dorsal end | dorsal end, dorsal end, dorsal end | 1.94 | 0.85 | 0 | 0 | 0 | False | 1.01 |
| kv31x1.3 | 3 | 0.95 | 0.95 0.95 0.95 | 4.91 | 4.45 4.77 5.61 | 86.4 | 0.95 | 2.19 | 0.95 | dorsal end | dorsal end, dorsal end, dorsal end | 2.4 | 0.65 | 0.95 | dorsal end | dorsal end, dorsal end, dorsal end | 2.01 | 0.55 | 0 | 0 | 0 | False | 0.863 |
| kv31x1.5 | 3 | 0.95 | 0.95 0.95 0.95 | 4.76 | 4.31 4.62 5.44 | 77.4 | 0.95 | 2.16 | 0.95 | dorsal end | dorsal end, dorsal end, dorsal end | 2.31 | 0.65 | 0.95 | dorsal end | dorsal end, dorsal end, dorsal end | 1.95 | 0.55 | 0 | 0 | 0 | False | 0.773 |
| cat0.9_kv31x1.3 | 3 | 0.95 | 0.95 0.95 0.95 | 4.86 | 4.34 4.89 5.46 | 76.1 | 0.95 | 2.17 | 0.95 | dorsal end | dorsal end, dorsal end, dorsal end | 2.36 | 0.65 | 0.95 | dorsal end | dorsal end, dorsal end, dorsal end | 1.93 | 0.55 | 0 | 0 | 0 | False | 0.76 |

