# LFP proxy in the full PD state vs the reduced state (results/sweetspot_fullPD/analyze_fullPD.py)

Same analysis as results/sweetspot/lfp_analysis.py and lfp_placement.py (their unmodified outputs for both states are in detail/). LFP PROXY: NetPyNE line-source LFP of a 2-D model; beta 15-30 Hz; contacts at 0.1; bipolar = adjacent difference at the midpoint; PD - healthy uses the healthy T1 run of the same placement, contacts and seed. Edge pairs = 0.05 and 0.95.

## Main conditions (placement 1, core contacts)

| condition | row | monopolar max: reduced | full PD (seeds) | bipolar max: reduced | full PD (seeds) | bipolar max where: reduced (seeds) | full PD (seeds) | dorsal end / interior max: reduced | full PD | interior max: reduced | full PD | cancellation (interior): reduced | full PD |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| F-P (Pvalb, T3b 180) | mid | 0.70 | 0.70 (0.70, 0.70, 0.70) | 0.95 | 0.95 (0.95, 0.95, 0.95) | dorsal end (dorsal end, dorsal end, dorsal end) | dorsal end (dorsal end, dorsal end, dorsal end) | 2.96 | 2.51 | 0.65 | 0.65 | 0.89 | 0.85 |
| F-P (Pvalb, T3b 180) | above | 0.80 | 0.80 (0.80, 0.80, 0.70) | 0.95 | 0.95 (0.95, 0.95, 0.95) | dorsal end (dorsal end, dorsal end, dorsal end) | dorsal end (dorsal end, dorsal end, dorsal end) | 2.02 | 1.95 | 0.85 | 0.85 | 0.90 | 0.92 |
| F-U (uniform, T3b 180) | mid | 0.70 | 0.70 (0.70, 0.70, 0.70) | 0.95 | 0.95 (0.95, 0.95, 0.95) | dorsal end (dorsal end, dorsal end, dorsal end) | dorsal end (dorsal end, dorsal end, dorsal end) | 2.16 | 1.75 | 0.65 | 0.65 | 0.91 | 0.85 |
| F-U (uniform, T3b 180) | above | 0.80 | 0.80 (0.80, 0.70, 0.80) | 0.95 | 0.95 (0.95, 0.95, 0.95) | dorsal end (dorsal end, dorsal end, dorsal end) | dorsal end (dorsal end, dorsal end, dorsal end) | 2.10 | 1.93 | 0.55 | 0.55 | 0.92 | 0.92 |
| F-P0 (Pvalb, T3b 0) | mid | 0.70 | 0.80 (0.80, 0.70, 0.80) | 0.95 | 0.95 (0.95, 0.95, 0.95) | dorsal end (dorsal end, dorsal end, dorsal end) | dorsal end (dorsal end, dorsal end, dorsal end) | 2.19 | 1.61 | 0.65 | 0.55 | 0.88 | 0.83 |
| F-P0 (Pvalb, T3b 0) | above | 0.80 | 0.80 (0.80, 0.80, 0.80) | 0.95 | 0.95 (0.95, 0.95, 0.95) | dorsal end (dorsal end, dorsal end, dorsal end) | dorsal end (dorsal end, dorsal end, dorsal end) | 1.62 | 1.40 | 0.55 | 0.55 | 0.91 | 0.92 |
| F-PT1 (Pvalb, no ctx beta) | mid | 0.70 | 0.30 (0.30, 0.60, 0.30) | 0.95 | 0.25 (0.25, 0.15, 0.25) | dorsal end (interior, dorsal end, dorsal end) | interior (interior, interior, interior) | 1.10 | 0.63 | 0.15 | 0.25 | 0.92 | 0.81 |
| F-PT1 (Pvalb, no ctx beta) | above | 0.70 | 0.70 (0.70, 0.70, 0.70) | 0.95 | 0.15 (0.15, 0.15, 0.05) | dorsal end (interior, dorsal end, dorsal end) | interior (interior, interior, ventral end) | 1.09 | 0.85 | 0.15 | 0.15 | 0.96 | 0.94 |

## Absolute size (PD - healthy, seed mean, uV^2): maximum of each profile

| condition | row | monopolar: reduced | full PD | bipolar: reduced | full PD |
|---|---|---|---|---|---|
| F-P (Pvalb, T3b 180) | mid | 234 | 145 | 55.3 | 36.5 |
| F-P (Pvalb, T3b 180) | above | 24.1 | 15.1 | 3.35 | 1.96 |
| F-U (uniform, T3b 180) | mid | 225 | 146 | 49.4 | 30.9 |
| F-U (uniform, T3b 180) | above | 21.6 | 14.7 | 3.04 | 1.98 |
| F-P0 (Pvalb, T3b 0) | mid | 129 | 81.1 | 30.5 | 20.6 |
| F-P0 (Pvalb, T3b 0) | above | 13.7 | 8.38 | 2 | 1.22 |
| F-PT1 (Pvalb, no ctx beta) | mid | 24.2 | 24.6 | 5.5 | 9.9 |
| F-PT1 (Pvalb, no ctx beta) | above | 2.52 | 2.59 | 0.269 | 0.307 |

## Placements and the shell (placement 2, extended contacts -0.2 ... 1.2)

| condition | state | seeds | row | spike PD - healthy max | monopolar max (core) | bipolar where (core; seeds) | dorsal end / interior (core) | extended: bipolar max by seed | pair 0.95 / inner max | pair 0.05 / inner max |
|---|---|---|---|---|---|---|---|---|---|---|
| F-P placement 2 | reduced | 3 | mid | 0.95 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 1.48 | 0.95, 0.95, 0.95 | 1.48 | 0.06 |
| F-P placement 2 | reduced | 3 | above | 0.95 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 1.99 | 0.95, 0.95, 0.95 | 1.99 | 0.15 |
| F-P placement 2 | full PD | 3 | mid | 0.95 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 1.27 | 0.95, 0.95, 0.95 | 1.27 | 0.15 |
| F-P placement 2 | full PD | 3 | above | 0.95 | 0.70 | dorsal end (dorsal end, dorsal end, dorsal end) | 1.82 | 0.95, 0.95, 0.95 | 1.82 | 0.28 |
| F-P placement 3 | reduced | 3 | mid | 0.90 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 1.57 | 0.95, 0.95, 0.95 | 1.57 | 0.22 |
| F-P placement 3 | reduced | 3 | above | 0.90 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 2.16 | 0.95, 0.95, 0.95 | 2.16 | 0.13 |
| F-P placement 3 | full PD | 1 | mid | 0.85 | 0.80 | dorsal end (dorsal end) | 1.24 | 0.95 | 1.24 | 0.54 |
| F-P placement 3 | full PD | 1 | above | 0.85 | 0.70 | dorsal end (dorsal end) | 1.59 | 0.95 | 1.59 | 0.17 |
| F-P placement 2 + shell | reduced | 3 | mid | 0.95 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 1.67 | 0.95, 0.95, 0.95 | 1.67 | 0.06 |
| F-P placement 2 + shell | reduced | 3 | above | 0.95 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 2.01 | 0.95, 0.95, 0.95 | 2.01 | 0.14 |
|  | reduced shell cells | | | PD 10.1 Hz, healthy 9.2 Hz | | | | | | |
| F-P placement 2 + shell | full PD | 3 | mid | 0.95 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 1.35 | 0.95, 0.95, 0.95 | 1.35 | 0.15 |
| F-P placement 2 + shell | full PD | 3 | above | 0.95 | 0.70 | dorsal end (dorsal end, dorsal end, dorsal end) | 1.84 | 0.95, 0.95, 0.95 | 1.84 | 0.28 |
|  | full PD shell cells | | | PD 9.7 Hz, healthy 9.2 Hz | | | | | | |
