# Per cell type, reduced vs full PD state: tables (analyze_celltype.py)

Runs with a silent cell or a cell < 1 Hz: none

## normalised beta (subsampled pairs, primary)

| state | N | cond | seeds | PV+ | PV− | PV−/PV+ | seeds PV− > PV+ |
|---|---|---|---|---|---|---|---|
| reduced | 58 | healthy | 3 | 0.0119 | 0.0253 | 2.12 | 3/3 |
| reduced | 58 | PD | 3 | 0.117 | 0.199 | 1.69 | 3/3 |
| reduced | 603 | healthy | 3 | 0.0011 | 0.00424 | 3.86 | 2/3 |
| reduced | 603 | PD | 3 | 0.114 | 0.181 | 1.59 | 3/3 |
| reduced | 1206 | healthy | 3 | 0.000218 | -0.00161 | -7.4 | 0/3 |
| reduced | 1206 | PD | 3 | 0.118 | 0.19 | 1.61 | 3/3 |
| full | 58 | healthy | 5 | 0.0109 | 0.0225 | 2.06 | 5/5 |
| full | 58 | PD | 5 | 0.158 | 0.107 | 0.675 | 0/5 |
| full | 603 | healthy | 3 | 0.003 | 0.00352 | 1.17 | 1/3 |
| full | 603 | PD | 3 | 0.13 | 0.113 | 0.868 | 0/3 |
| full | 1206 | healthy | 3 | 0.000218 | -0.00161 | -7.4 | 0/3 |
| full | 1206 | PD | 3 | 0.168 | 0.109 | 0.652 | 0/3 |

## normalised beta (exact all pairs, check)

| state | N | cond | seeds | PV+ | PV− | PV−/PV+ | seeds PV− > PV+ |
|---|---|---|---|---|---|---|---|
| reduced | 58 | healthy | 3 | 0.0119 | 0.0253 | 2.12 | 3/3 |
| reduced | 58 | PD | 3 | 0.117 | 0.199 | 1.69 | 3/3 |
| reduced | 603 | healthy | 3 | 0.0011 | 0.00379 | 3.44 | 2/3 |
| reduced | 603 | PD | 3 | 0.114 | 0.182 | 1.59 | 3/3 |
| reduced | 1206 | healthy | 3 | 0.000227 | 0.000878 | 3.86 | 2/3 |
| reduced | 1206 | PD | 3 | 0.118 | 0.19 | 1.61 | 3/3 |
| full | 58 | healthy | 5 | 0.0109 | 0.0225 | 2.06 | 5/5 |
| full | 58 | PD | 5 | 0.158 | 0.107 | 0.675 | 0/5 |
| full | 603 | healthy | 3 | 0.00283 | 0.004 | 1.41 | 2/3 |
| full | 603 | PD | 3 | 0.13 | 0.112 | 0.865 | 0/3 |
| full | 1206 | healthy | 3 | 0.000227 | 0.000878 | 3.86 | 2/3 |
| full | 1206 | PD | 3 | 0.166 | 0.11 | 0.665 | 0/3 |

## PPC to the pallidal phase

| state | N | cond | seeds | PV+ | PV− | PV−/PV+ | seeds PV− > PV+ |
|---|---|---|---|---|---|---|---|
| reduced | 58 | healthy | 3 | 0.000309 | -0.00302 | -9.78 | 0/3 |
| reduced | 58 | PD | 3 | 0.105 | 0.178 | 1.7 | 3/3 |
| reduced | 603 | healthy | 3 | 0.000169 | 0.000412 | 2.43 | 2/3 |
| reduced | 603 | PD | 3 | 0.114 | 0.178 | 1.56 | 3/3 |
| reduced | 1206 | healthy | 3 | -0.00058 | -5.58e-06 | 0.00962 | 2/3 |
| reduced | 1206 | PD | 3 | 0.113 | 0.181 | 1.61 | 3/3 |
| full | 58 | healthy | 5 | 0.00117 | -0.00212 | -1.81 | 1/5 |
| full | 58 | PD | 5 | 0.151 | 0.114 | 0.754 | 0/5 |
| full | 603 | healthy | 3 | -0.0001 | -0.000809 | 8.08 | 1/3 |
| full | 603 | PD | 3 | 0.132 | 0.115 | 0.867 | 0/3 |
| full | 1206 | healthy | 3 | -0.00058 | -5.58e-06 | 0.00962 | 2/3 |
| full | 1206 | PD | 3 | 0.155 | 0.11 | 0.708 | 0/3 |

## ν·m

| state | N | cond | seeds | PV+ | PV− | PV−/PV+ | seeds PV− > PV+ |
|---|---|---|---|---|---|---|---|
| reduced | 58 | healthy | 3 | 2.41 | 1.67 | 0.696 | 0/3 |
| reduced | 58 | PD | 3 | 12.1 | 9.97 | 0.822 | 0/3 |
| reduced | 603 | healthy | 3 | 0.893 | 0.502 | 0.562 | 1/3 |
| reduced | 603 | PD | 3 | 11.7 | 9.39 | 0.803 | 0/3 |
| reduced | 1206 | healthy | 3 | 0.298 | 0.3 | 1.01 | 2/3 |
| reduced | 1206 | PD | 3 | 11.9 | 9.55 | 0.803 | 0/3 |
| full | 58 | healthy | 5 | 2.44 | 1.58 | 0.646 | 0/5 |
| full | 58 | PD | 5 | 10.3 | 6.54 | 0.635 | 0/5 |
| full | 603 | healthy | 3 | 0.925 | 0.569 | 0.615 | 1/3 |
| full | 603 | PD | 3 | 9.25 | 6.74 | 0.729 | 0/3 |
| full | 1206 | healthy | 3 | 0.298 | 0.3 | 1.01 | 2/3 |
| full | 1206 | PD | 3 | 10.5 | 6.61 | 0.629 | 0/3 |

## m (beta loading)

| state | N | cond | seeds | PV+ | PV− | PV−/PV+ | seeds PV− > PV+ |
|---|---|---|---|---|---|---|---|
| reduced | 58 | healthy | 3 | 0.113 | 0.158 | 1.39 | 2/3 |
| reduced | 58 | PD | 3 | 0.342 | 0.446 | 1.3 | 3/3 |
| reduced | 603 | healthy | 3 | 0.0424 | 0.0503 | 1.19 | 2/3 |
| reduced | 603 | PD | 3 | 0.337 | 0.426 | 1.26 | 3/3 |
| reduced | 1206 | healthy | 3 | 0.0135 | 0.0297 | 2.2 | 2/3 |
| reduced | 1206 | PD | 3 | 0.341 | 0.436 | 1.28 | 3/3 |
| full | 58 | healthy | 5 | 0.113 | 0.149 | 1.32 | 4/5 |
| full | 58 | PD | 5 | 0.399 | 0.327 | 0.82 | 0/5 |
| full | 603 | healthy | 3 | 0.042 | 0.0555 | 1.32 | 2/3 |
| full | 603 | PD | 3 | 0.36 | 0.335 | 0.932 | 0/3 |
| full | 1206 | healthy | 3 | 0.0135 | 0.0297 | 2.2 | 2/3 |
| full | 1206 | PD | 3 | 0.407 | 0.332 | 0.816 | 0/3 |

## rate (Hz)

| state | N | cond | seeds | PV+ | PV− | PV−/PV+ | seeds PV− > PV+ |
|---|---|---|---|---|---|---|---|
| reduced | 58 | healthy | 3 | 22.4 | 10.4 | 0.465 | 0/3 |
| reduced | 58 | PD | 3 | 35.7 | 22.4 | 0.626 | 0/3 |
| reduced | 603 | healthy | 3 | 21.9 | 10.2 | 0.466 | 0/3 |
| reduced | 603 | PD | 3 | 34.8 | 22.1 | 0.635 | 0/3 |
| reduced | 1206 | healthy | 3 | 22 | 10.2 | 0.464 | 0/3 |
| reduced | 1206 | PD | 3 | 35 | 21.9 | 0.628 | 0/3 |
| full | 58 | healthy | 5 | 22.6 | 10.6 | 0.466 | 0/5 |
| full | 58 | PD | 5 | 25.8 | 19.6 | 0.761 | 0/5 |
| full | 603 | healthy | 3 | 21.7 | 10.3 | 0.474 | 0/3 |
| full | 603 | PD | 3 | 25.6 | 19.9 | 0.778 | 0/3 |
| full | 1206 | healthy | 3 | 22 | 10.2 | 0.464 | 0/3 |
| full | 1206 | PD | 3 | 25.8 | 19.7 | 0.761 | 0/3 |

# Reproduction checks

## Reduced 58-cell runs regenerated (sweeps/scaleup_regen58.py) vs cached readouts (results/scaleup/per_run/N58_*.json, every numeric key, exact)

| run | keys_compared | keys_different | different | status |
|---|---|---|---|---|
| N58_healthy_s1 | 36 | 0 |  | identical |
| N58_healthy_s2 | 36 | 0 |  | identical |
| N58_healthy_s3 | 36 | 0 |  | identical |
| N58_PD_s1 | 36 | 0 |  | identical |
| N58_PD_s2 | 36 | 0 |  | identical |
| N58_PD_s3 | 36 | 0 |  | identical |

## Reduced 603 / 1206 runs (sweet-spot S1) vs results/scaleup/per_run.csv (scale-up runs at 600 / 1200)

84 values compared; max relative difference 4.4e-05; 78 differ by more than 1e-6 (per_run.csv is written at 5 significant digits).

