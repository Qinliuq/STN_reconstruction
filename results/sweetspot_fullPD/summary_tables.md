## Healthy reproduction check

```
{"status": "identical", "n_spikes": [25086, 25086], "lfp_identical": true}
```

## Holds / weakens / fails

| claim | reduced PD state (old) | full PD (new) | status |
|---|---|---|---|
| F-P spike profile: raw beta, PD - healthy (Hz^2) | max 0.95 (edge), d/v 5.84 | max 0.95 (edge; seeds 0.95, 0.95, 0.95), d/v 4.86 (4.34, 4.75, 5.61) | **holds** |
| F-P spike profile: raw beta, PD (Hz^2) | max 0.95 (edge), d/v 5.82 | max 0.95 (edge; seeds 0.95, 0.95, 0.95), d/v 4.77 (4.33, 4.60, 5.50) | **holds** |
| F-P spike profile: nu*m, PD (Hz) | max 0.95 (edge), d/v 2.42 | max 0.95 (edge; seeds 0.95, 0.95, 0.95), d/v 2.18 (2.05, 2.16, 2.35) | **holds** |
| F-P spike profile: normalised beta, PD | max 0.95 (edge), d/v 2.55 | max 0.95 (edge; seeds 0.95, 0.95, 0.95), d/v 3.60 (3.25, 3.58, 4.07) | **holds** |
| F-P spike profile: PPC, PD | max 0.95 (edge), d/v 2.49 | max 0.95 (edge; seeds 0.95, 0.95, 0.95), d/v 3.60 (3.27, 3.43, 4.17) | **holds** |
| F-P spike profile: rate, PD (Hz) | max 0.90 (interior), d/v 1.51 | max 0.80 (interior; seeds 0.85, 0.70, 0.85), d/v 1.15 (1.15, 1.13, 1.16) | **weakens** |
| Topography ratio F-P / F-PT1 (cortical beta topography) | 1.1 -> 5.9, max 0.95 | 1.0 -> 5.6, max 0.95 (seeds 0.95, 0.95, 0.95); d/v by seed 6.1, 4.3, 7.0 | **holds** |
| Composition F-P / F-U: small and follows the rate ratio | range 0.95-1.05, d/v 1.11, r 0.99 (0.90, 0.94, 0.97) | range 0.91-1.03, d/v 1.08 (rate 1.05), r 0.76 (0.43, -0.36, 0.82); largest deviation 9% vs 5% | **fails** |
| Phase control F-P0: U-shaped PD - healthy raw beta (interior minimum) | min at 0.55 (0.11 of max), ends (ventral / dorsal) 0.96 / 1.00 of max | min at 0.65 (seeds 0.65, 0.65, 0.65; 0.09 of max), ends (ventral / dorsal) 1.00 / 0.20 of max | **weakens** |
| Phase control F-P0: population beta far below F-P (180 deg) | 10 vs 296 Hz^2 (x0.03) | 5 vs 52 Hz^2 (x0.10; seeds 0.11, 0.10, 0.08) | **holds** |
| LFP monopolar max, F-P, mid row | 0.70 | 0.70 (0.70, 0.70, 0.70) | **holds** |
| LFP monopolar max, F-P, above row | 0.80 | 0.80 (0.80, 0.80, 0.70) | **holds** |
| LFP bipolar max at the dorsal end pair (T3b conditions, seed x row cases) | 18/18 cases; F-P mid dorsal end / interior max 2.96 | 18/18 cases; F-P mid dorsal end / interior max 2.51 | **holds** |
| LFP bipolar cancellation, F-P interior pairs (mid; above) | 0.89; 0.90 | 0.85; 0.92 | **holds** |
| LFP F-P placement 2, mid row: bipolar max (core contacts), extended pair 0.95 / interior max | dorsal end (dorsal end, dorsal end, dorsal end); 0.95/inner 1.48; seeds 3 | dorsal end (dorsal end, dorsal end, dorsal end); 0.95/inner 1.27; extended max by seed 0.95, 0.95, 0.95; seeds 3 | **holds** |
| LFP F-P placement 2, above row: bipolar max (core contacts), extended pair 0.95 / interior max | dorsal end (dorsal end, dorsal end, dorsal end); 0.95/inner 1.99; seeds 3 | dorsal end (dorsal end, dorsal end, dorsal end); 0.95/inner 1.82; extended max by seed 0.95, 0.95, 0.95; seeds 3 | **holds** |
| LFP F-P placement 3, mid row: bipolar max (core contacts), extended pair 0.95 / interior max | dorsal end (dorsal end, dorsal end, dorsal end); 0.95/inner 1.57; seeds 3 | dorsal end (dorsal end); 0.95/inner 1.24; extended max by seed 0.95; seeds 1 | **holds** |
| LFP F-P placement 3, above row: bipolar max (core contacts), extended pair 0.95 / interior max | dorsal end (dorsal end, dorsal end, dorsal end); 0.95/inner 2.16; seeds 3 | dorsal end (dorsal end); 0.95/inner 1.59; extended max by seed 0.95; seeds 1 | **holds** |
| LFP F-P placement 2 + shell, mid row: bipolar max (core contacts), extended pair 0.95 / interior max | dorsal end (dorsal end, dorsal end, dorsal end); 0.95/inner 1.67; seeds 3 | dorsal end (dorsal end, dorsal end, dorsal end); 0.95/inner 1.35; extended max by seed 0.95, 0.95, 0.95; seeds 3 | **holds** |
| LFP F-P placement 2 + shell, above row: bipolar max (core contacts), extended pair 0.95 / interior max | dorsal end (dorsal end, dorsal end, dorsal end); 0.95/inner 2.01; seeds 3 | dorsal end (dorsal end, dorsal end, dorsal end); 0.95/inner 1.84; extended max by seed 0.95, 0.95, 0.95; seeds 3 | **holds** |

## Direction check at 603 cells (PD vs matched healthy, per seed)

| condition | state | seeds | rate H -> PD (ratio range; seeds up) | burst_rate H -> PD (ratio range; seeds up) | burst_frac H -> PD (ratio range; seeds up) | norm_beta H -> PD (ratio range; seeds up) | sync H -> PD (ratio range; seeds up) | cv H -> PD (ratio range; seeds up) | g GPe H -> PD (nS) | g ctx H -> PD (nS) | silent / < 1 Hz |
|---|---|---|---|---|---|---|---|---|---|---|---|
| F-P (Pvalb, T3b 180) | full PD | 3 | 12.6 -> 21.1 (x1.67-1.69; 3/3) | 0.214 -> 2.44 (x10.87-11.94; 3/3) | 0.0558 -> 0.38 (x6.50-7.14; 3/3) | 0.00364 -> 0.116 (x13.50-209.42; 3/3) | 0.00146 -> 0.0458 (x15.40-93.79; 3/3) | 0.783 -> 1.08 (x1.37-1.38; 3/3) | 8.76 -> 12.38 | nan -> 4.18 | none |
| F-P (Pvalb, T3b 180) | reduced | 3 | 12.6 -> 29.5 (x2.34-2.35; 3/3) | 0.214 -> 0.972 (x4.14-4.80; 3/3) | 0.0558 -> 0.105 (x1.72-2.01; 3/3) | 0.00364 -> 0.329 (x37.48-612.46; 3/3) | 0.00146 -> 0.248 (x83.24-508.14; 3/3) | 0.783 -> 0.676 (x0.85-0.87; 0/3) | 8.76 -> 8.25 | nan -> nan | none |
| F-U (uniform, T3b 180) | full PD | 3 | 12.5 -> 21.1 (x1.67-1.69; 3/3) | 0.207 -> 2.44 (x11.23-12.38; 3/3) | 0.0541 -> 0.381 (x6.81-7.37; 3/3) | 0.00381 -> 0.118 (x12.97-337.43; 3/3) | 0.0014 -> 0.0453 (x15.50-103.15; 3/3) | 0.783 -> 1.08 (x1.37-1.39; 3/3) | 8.76 -> 12.38 | nan -> 4.18 | none |
| F-U (uniform, T3b 180) | reduced | 3 | 12.5 -> 29.5 (x2.35-2.36; 3/3) | 0.207 -> 0.916 (x3.98-4.77; 3/3) | 0.0541 -> 0.0998 (x1.70-1.95; 3/3) | 0.00381 -> 0.327 (x35.51-954.23; 3/3) | 0.0014 -> 0.247 (x84.37-570.21; 3/3) | 0.783 -> 0.675 (x0.86-0.86; 0/3) | 8.76 -> 8.25 | nan -> nan | none |
| F-P0 (Pvalb, T3b 0) | full PD | 3 | 12.6 -> 19.6 (x1.55-1.57; 3/3) | 0.214 -> 2.24 (x10.01-11.13; 3/3) | 0.0558 -> 0.38 (x6.49-7.28; 3/3) | 0.00364 -> 0.0135 (x1.60-21.73; 3/3) | 0.00146 -> 0.00476 (x1.70-7.88; 3/3) | 0.783 -> 1.08 (x1.38-1.39; 3/3) | 8.76 -> 12.38 | nan -> 4.18 | none |
| F-P0 (Pvalb, T3b 0) | reduced | 3 | 12.6 -> 23.3 (x1.85-1.86; 3/3) | 0.214 -> 0.536 (x2.35-2.61; 3/3) | 0.0558 -> 0.0783 (x1.30-1.47; 3/3) | 0.00364 -> 0.0194 (x2.48-33.08; 3/3) | 0.00146 -> 0.0104 (x3.67-20.04; 3/3) | 0.783 -> 0.742 (x0.94-0.95; 0/3) | 8.76 -> 8.25 | nan -> nan | none |
| F-PT1 (Pvalb, no ctx beta) | full PD | 3 | 12.6 -> 20 (x1.58-1.60; 3/3) | 0.214 -> 2.32 (x10.14-11.51; 3/3) | 0.0558 -> 0.386 (x6.44-7.36; 3/3) | 0.00364 -> 0.0547 (x6.37-100.54; 3/3) | 0.00146 -> 0.0196 (x6.50-40.89; 3/3) | 0.783 -> 1.09 (x1.38-1.40; 3/3) | 8.76 -> 12.38 | nan -> 4.18 | none |
| F-PT1 (Pvalb, no ctx beta) | reduced | 3 | 12.6 -> 24.7 (x1.96-1.96; 3/3) | 0.214 -> 0.539 (x2.22-2.70; 3/3) | 0.0558 -> 0.075 (x1.18-1.45; 3/3) | 0.00364 -> 0.173 (x19.45-324.29; 3/3) | 0.00146 -> 0.0981 (x33.07-203.17; 3/3) | 0.783 -> 0.717 (x0.92-0.92; 0/3) | 8.76 -> 8.25 | nan -> nan | none |
| F-P placement 2 | full PD | 3 | 12.6 -> 21 (x1.66-1.69; 3/3) | 0.211 -> 2.43 (x10.50-12.84; 3/3) | 0.0552 -> 0.382 (x6.37-7.60; 3/3) | 0.00391 -> 0.116 (x11.76-207.56; 3/3) | 0.00144 -> 0.0453 (x14.00-82.52; 3/3) | 0.782 -> 1.08 (x1.37-1.38; 3/3) | 8.76 -> 12.38 | nan -> 4.18 | none |
| F-P placement 2 | reduced | 3 | 12.6 -> 29.6 (x2.34-2.37; 3/3) | 0.211 -> 0.972 (x4.14-4.92; 3/3) | 0.0552 -> 0.105 (x1.74-2.03; 3/3) | 0.00391 -> 0.327 (x33.56-569.55; 3/3) | 0.00144 -> 0.25 (x78.51-446.88; 3/3) | 0.782 -> 0.677 (x0.86-0.87; 0/3) | 8.76 -> 8.25 | nan -> nan | none |
| F-P placement 3 | full PD | 1 | 12.6 -> 21 (x1.66-1.66; 1/1) | 0.22 -> 2.41 (x10.95-10.95; 1/1) | 0.0572 -> 0.376 (x6.58-6.58; 1/1) | 0.00131 -> 0.119 (x91.02-91.02; 1/1) | 0.000845 -> 0.0463 (x54.77-54.77; 1/1) | 0.781 -> 1.08 (x1.38-1.38; 1/1) | 8.76 -> 12.37 | nan -> 4.17 | none |
| F-P placement 3 | reduced | 3 | 12.6 -> 29.5 (x2.33-2.36; 3/3) | 0.208 -> 0.974 (x4.22-4.96; 3/3) | 0.0542 -> 0.106 (x1.76-2.06; 3/3) | 0.00402 -> 0.33 (x32.71-405.55; 3/3) | 0.00157 -> 0.251 (x78.95-348.73; 3/3) | 0.779 -> 0.675 (x0.86-0.88; 0/3) | 8.76 -> 8.25 | nan -> nan | none |
| F-P placement 2 + shell | full PD | 3 | 12.6 -> 21 (x1.66-1.69; 3/3) | 0.211 -> 2.43 (x10.50-12.84; 3/3) | 0.0552 -> 0.382 (x6.37-7.60; 3/3) | 0.00391 -> 0.116 (x11.76-207.56; 3/3) | 0.00144 -> 0.0453 (x14.00-82.52; 3/3) | 0.782 -> 1.08 (x1.37-1.38; 3/3) | 8.76 -> 12.38 | nan -> 4.18 | none |
| F-P placement 2 + shell | reduced | 3 | 12.6 -> 29.6 (x2.34-2.37; 3/3) | 0.211 -> 0.972 (x4.14-4.92; 3/3) | 0.0552 -> 0.105 (x1.74-2.03; 3/3) | 0.00391 -> 0.327 (x33.56-569.55; 3/3) | 0.00144 -> 0.25 (x78.51-446.88; 3/3) | 0.782 -> 0.677 (x0.86-0.87; 0/3) | 8.76 -> 8.25 | nan -> nan | none |

## Population numbers (PD, seed mean)

| condition | state | rate (Hz) | raw beta (Hz^2) | normalised beta |
|---|---|---|---|---|
| F-P (Pvalb, T3b 180) | reduced | 29.49 | 295.8 | 0.3288 |
| F-P (Pvalb, T3b 180) | full PD | 21.06 | 52.5 | 0.1156 |
| F-U (uniform, T3b 180) | reduced | 29.45 | 290.1 | 0.3268 |
| F-U (uniform, T3b 180) | full PD | 21.06 | 53.1 | 0.1185 |
| F-P0 (Pvalb, T3b 0) | reduced | 23.25 | 9.7 | 0.0194 |
| F-P0 (Pvalb, T3b 0) | full PD | 19.57 | 5.1 | 0.0135 |
| F-PT1 (Pvalb, no ctx beta) | reduced | 24.66 | 100.6 | 0.1725 |
| F-PT1 (Pvalb, no ctx beta) | full PD | 19.98 | 21.7 | 0.0547 |
| F-P placement 2 | reduced | 29.57 | 296.3 | 0.3274 |
| F-P placement 2 | full PD | 21.01 | 52.6 | 0.1164 |
| F-P placement 3 | reduced | 29.53 | 297.6 | 0.3299 |
| F-P placement 3 | full PD | 20.99 | 53.8 | 0.1193 |
| F-P placement 2 + shell | reduced | 29.57 | 296.3 | 0.3274 |
| F-P placement 2 + shell | full PD | 21.01 | 52.6 | 0.1164 |
