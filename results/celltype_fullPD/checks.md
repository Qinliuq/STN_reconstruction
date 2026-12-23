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

