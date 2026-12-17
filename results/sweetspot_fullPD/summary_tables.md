## Healthy reproduction check

```
{"status": "not run yet"}
```

## Holds / weakens / fails

| claim | reduced PD state (old) | full PD (new) | status |
|---|---|---|---|

## Direction check at 603 cells (PD vs matched healthy, per seed)

| condition | state | seeds | rate H -> PD (ratio range; seeds up) | burst_rate H -> PD (ratio range; seeds up) | burst_frac H -> PD (ratio range; seeds up) | norm_beta H -> PD (ratio range; seeds up) | sync H -> PD (ratio range; seeds up) | cv H -> PD (ratio range; seeds up) | g GPe H -> PD (nS) | g ctx H -> PD (nS) | silent / < 1 Hz |
|---|---|---|---|---|---|---|---|---|---|---|---|
| F-P (Pvalb, T3b 180) | reduced | 3 | 12.6 -> 29.5 (x2.34-2.35; 3/3) | 0.214 -> 0.972 (x4.14-4.80; 3/3) | 0.0558 -> 0.105 (x1.72-2.01; 3/3) | 0.00364 -> 0.329 (x37.48-612.46; 3/3) | 0.00146 -> 0.248 (x83.24-508.14; 3/3) | 0.783 -> 0.676 (x0.85-0.87; 0/3) | 8.76 -> 8.25 | nan -> nan | none |
| F-U (uniform, T3b 180) | reduced | 3 | 12.5 -> 29.5 (x2.35-2.36; 3/3) | 0.207 -> 0.916 (x3.98-4.77; 3/3) | 0.0541 -> 0.0998 (x1.70-1.95; 3/3) | 0.00381 -> 0.327 (x35.51-954.23; 3/3) | 0.0014 -> 0.247 (x84.37-570.21; 3/3) | 0.783 -> 0.675 (x0.86-0.86; 0/3) | 8.76 -> 8.25 | nan -> nan | none |
| F-P0 (Pvalb, T3b 0) | reduced | 3 | 12.6 -> 23.3 (x1.85-1.86; 3/3) | 0.214 -> 0.536 (x2.35-2.61; 3/3) | 0.0558 -> 0.0783 (x1.30-1.47; 3/3) | 0.00364 -> 0.0194 (x2.48-33.08; 3/3) | 0.00146 -> 0.0104 (x3.67-20.04; 3/3) | 0.783 -> 0.742 (x0.94-0.95; 0/3) | 8.76 -> 8.25 | nan -> nan | none |
| F-PT1 (Pvalb, no ctx beta) | reduced | 3 | 12.6 -> 24.7 (x1.96-1.96; 3/3) | 0.214 -> 0.539 (x2.22-2.70; 3/3) | 0.0558 -> 0.075 (x1.18-1.45; 3/3) | 0.00364 -> 0.173 (x19.45-324.29; 3/3) | 0.00146 -> 0.0981 (x33.07-203.17; 3/3) | 0.783 -> 0.717 (x0.92-0.92; 0/3) | 8.76 -> 8.25 | nan -> nan | none |
| F-P placement 2 | reduced | 3 | 12.6 -> 29.6 (x2.34-2.37; 3/3) | 0.211 -> 0.972 (x4.14-4.92; 3/3) | 0.0552 -> 0.105 (x1.74-2.03; 3/3) | 0.00391 -> 0.327 (x33.56-569.55; 3/3) | 0.00144 -> 0.25 (x78.51-446.88; 3/3) | 0.782 -> 0.677 (x0.86-0.87; 0/3) | 8.76 -> 8.25 | nan -> nan | none |
| F-P placement 3 | reduced | 3 | 12.6 -> 29.5 (x2.33-2.36; 3/3) | 0.208 -> 0.974 (x4.22-4.96; 3/3) | 0.0542 -> 0.106 (x1.76-2.06; 3/3) | 0.00402 -> 0.33 (x32.71-405.55; 3/3) | 0.00157 -> 0.251 (x78.95-348.73; 3/3) | 0.779 -> 0.675 (x0.86-0.88; 0/3) | 8.76 -> 8.25 | nan -> nan | none |
| F-P placement 2 + shell | reduced | 3 | 12.6 -> 29.6 (x2.34-2.37; 3/3) | 0.211 -> 0.972 (x4.14-4.92; 3/3) | 0.0552 -> 0.105 (x1.74-2.03; 3/3) | 0.00391 -> 0.327 (x33.56-569.55; 3/3) | 0.00144 -> 0.25 (x78.51-446.88; 3/3) | 0.782 -> 0.677 (x0.86-0.87; 0/3) | 8.76 -> 8.25 | nan -> nan | none |

## Population numbers (PD, seed mean)

| condition | state | rate (Hz) | raw beta (Hz^2) | normalised beta |
|---|---|---|---|---|
| F-P (Pvalb, T3b 180) | reduced | 29.49 | 295.8 | 0.3288 |
| F-U (uniform, T3b 180) | reduced | 29.45 | 290.1 | 0.3268 |
| F-P0 (Pvalb, T3b 0) | reduced | 23.25 | 9.7 | 0.0194 |
| F-PT1 (Pvalb, no ctx beta) | reduced | 24.66 | 100.6 | 0.1725 |
| F-P placement 2 | reduced | 29.57 | 296.3 | 0.3274 |
| F-P placement 3 | reduced | 29.53 | 297.6 | 0.3299 |
| F-P placement 2 + shell | reduced | 29.57 | 296.3 | 0.3274 |
