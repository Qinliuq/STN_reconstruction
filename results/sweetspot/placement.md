# Placement seeds and soft boundary (results/sweetspot/lfp_placement.py)

Measured Pvalb, 603 cells, 3 input seeds; PD - healthy. Placement p: seeds loc = p, conn = 3 + p (p = 1: the earlier runs). LFP PROXY (line-source, 2-D model). "core" = contacts 0 ... 1 (comparable with every earlier run); "extended" = -0.2 ... 1.2 (no STN cells beyond 0 and 1; with the shell, shell cells there).

## Maxima (model x)

| condition | total density peak | PV+ density peak | spike raw beta max (seeds) | min/max | monopolar max mid / above (seeds) | bipolar core: where (per seed), mid / above | bipolar core interior max mid / above | n_eff < 8 |
|---|---|---|---|---|---|---|---|---|
| S2, placement 1 | 0.40 | 0.70 | 0.50 (0.50, 0.55, 0.50) | 0.78 | 0.70 (0.60, 0.30, 0.70) / 0.70 (0.70, 0.70, 0.70) | dorsal end (interior, dorsal end, dorsal end) / dorsal end (interior, dorsal end, dorsal end) | 0.15 / 0.15 | - |
| T3b-180, placement 1 | 0.40 | 0.70 | 0.95 (0.95, 0.95, 0.95) | 0.17 | 0.70 (0.70, 0.70, 0.70) / 0.80 (0.80, 0.80, 0.80) | dorsal end (dorsal end, dorsal end, dorsal end) / dorsal end (dorsal end, dorsal end, dorsal end) | 0.65 / 0.85 | - |
| S2, placement 2 | 0.55 | 0.70 | 0.50 (0.50, 0.55, 0.50) | 0.76 | 0.70 (0.70, 0.70, 0.70) / 0.70 (0.70, 0.70, 0.70) | dorsal end (dorsal end, dorsal end, dorsal end) / both ends (dorsal end, both ends, both ends) | 0.85 / 0.15 | - |
| T3b-180, placement 2 | 0.55 | 0.70 | 0.95 (0.95, 0.95, 0.95) | 0.16 | 0.80 (0.80, 0.80, 0.80) / 0.80 (0.80, 0.80, 0.80) | dorsal end (dorsal end, dorsal end, dorsal end) / dorsal end (dorsal end, dorsal end, dorsal end) | 0.85 / 0.85 | - |
| S2, placement 3 | 0.45 | 0.70 | 0.55 (0.50, 0.60, 0.50) | 0.79 | 0.40 (0.70, 0.40, 0.30) / 0.70 (0.70, 0.70, 0.70) | both ends (both ends, ventral end, ventral end) / dorsal end (dorsal end, both ends, dorsal end) | 0.85 / 0.15 | - |
| T3b-180, placement 3 | 0.45 | 0.70 | 0.90 (0.90, 0.90, 0.95) | 0.17 | 0.80 (0.80, 0.80, 0.80) / 0.80 (0.80, 0.80, 0.80) | dorsal end (dorsal end, dorsal end, dorsal end) / dorsal end (dorsal end, dorsal end, dorsal end) | 0.85 / 0.85 | - |
| S2, placement 2 + shell | 0.55 | 0.70 | 0.50 (0.50, 0.55, 0.50) | 0.76 | 0.70 (0.70, 0.70, 0.70) / 0.70 (0.70, 0.70, 0.70) | dorsal end (dorsal end, dorsal end, dorsal end) / both ends (dorsal end, both ends, both ends) | 0.85 / 0.15 | - |
| T3b-180, placement 2 + shell | 0.55 | 0.70 | 0.95 (0.95, 0.95, 0.95) | 0.16 | 0.80 (0.80, 0.80, 0.80) / 0.80 (0.80, 0.80, 0.80) | dorsal end (dorsal end, dorsal end, dorsal end) / dorsal end (dorsal end, dorsal end, dorsal end) | 0.85 / 0.85 | - |

## Bipolar end pair / interior max, core contacts (ventral, dorsal)

| condition | mid | above |
|---|---|---|
| S2, placement 1 | ventral 0.79, dorsal 1.10 | ventral 0.85, dorsal 1.09 |
| T3b-180, placement 1 | ventral 0.20, dorsal 2.96 | ventral 0.11, dorsal 2.02 |
| S2, placement 2 | ventral 0.70, dorsal 1.45 | ventral 1.04, dorsal 1.21 |
| T3b-180, placement 2 | ventral 0.06, dorsal 1.48 | ventral 0.15, dorsal 1.99 |
| S2, placement 3 | ventral 2.10, dorsal 1.13 | ventral 0.91, dorsal 1.32 |
| T3b-180, placement 3 | ventral 0.22, dorsal 1.57 | ventral 0.13, dorsal 2.16 |
| S2, placement 2 + shell | ventral 0.72, dorsal 1.53 | ventral 1.05, dorsal 1.21 |
| T3b-180, placement 2 + shell | ventral 0.06, dorsal 1.67 | ventral 0.14, dorsal 2.01 |

## Extended row (-0.2 ... 1.2): does the dorsal-end bipolar peak survive, and where does it move?

| condition | row | bipolar max (seeds) | pair 0.95 / inner max (0.15-0.85) | pairs beyond 1 / pair 0.95 | pair 0.05 / inner max | pairs below 0 / pair 0.05 | monopolar max | monopolar beyond the ends / max |
|---|---|---|---|---|---|---|---|---|
| S2, placement 2 | mid | 0.95 (0.95, 0.95, 0.95) | 1.45 | 1.05: 0.08, 1.15: 0.00 | 0.70 | -0.15: 0.00, -0.05: 0.36 | 0.70 | -0.2: 0.00, -0.1: 0.01, 1.1: 0.00, 1.2: 0.00 |
| S2, placement 2 | above | 0.95 (0.95, 0.95, 0.95) | 1.21 | 1.05: 0.34, 1.15: 0.05 | 1.04 | -0.15: 0.01, -0.05: 0.30 | 0.70 | -0.2: 0.02, -0.1: 0.01, 1.1: 0.02, 1.2: 0.01 |
| T3b-180, placement 2 | mid | 0.95 (0.95, 0.95, 0.95) | 1.48 | 1.05: 0.10, 1.15: 0.00 | 0.06 | -0.15: 0.01, -0.05: 0.36 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.00, 1.2: 0.00 |
| T3b-180, placement 2 | above | 0.95 (0.95, 0.95, 0.95) | 1.99 | 1.05: 0.37, 1.15: 0.05 | 0.15 | -0.15: 0.01, -0.05: 0.24 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.02, 1.2: 0.00 |
| S2, placement 3 | mid | 0.05 (0.05, 0.05, 0.05) | 1.13 | 1.05: 0.20, 1.15: 0.00 | 2.10 | -0.15: 0.00, -0.05: 0.09 | 0.40 | -0.2: 0.01, -0.1: 0.01, 1.1: 0.00, 1.2: 0.00 |
| S2, placement 3 | above | 0.95 (0.95, 0.95, 0.95) | 1.32 | 1.05: 0.38, 1.15: 0.05 | 0.91 | -0.15: 0.00, -0.05: 0.29 | 0.70 | -0.2: 0.02, -0.1: 0.02, 1.1: 0.02, 1.2: 0.01 |
| T3b-180, placement 3 | mid | 0.95 (0.95, 0.95, 0.95) | 1.57 | 1.05: 0.19, 1.15: 0.01 | 0.22 | -0.15: 0.00, -0.05: 0.10 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.00, 1.2: 0.00 |
| T3b-180, placement 3 | above | 0.95 (0.95, 0.95, 0.95) | 2.16 | 1.05: 0.40, 1.15: 0.05 | 0.13 | -0.15: 0.01, -0.05: 0.27 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.02, 1.2: 0.00 |
| S2, placement 2 + shell | mid | 0.95 (0.95, 0.95, 0.95) | 1.53 | 1.05: 0.09, 1.15: 0.00 | 0.72 | -0.15: 0.01, -0.05: 0.35 | 0.70 | -0.2: 0.00, -0.1: 0.01, 1.1: 0.00, 1.2: 0.00 |
| S2, placement 2 + shell | above | 0.95 (0.95, 0.95, 0.95) | 1.21 | 1.05: 0.34, 1.15: 0.05 | 1.05 | -0.15: 0.01, -0.05: 0.30 | 0.70 | -0.2: 0.02, -0.1: 0.01, 1.1: 0.02, 1.2: 0.01 |
| T3b-180, placement 2 + shell | mid | 0.95 (0.95, 0.95, 0.95) | 1.67 | 1.05: 0.06, 1.15: 0.00 | 0.06 | -0.15: 0.01, -0.05: 0.35 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.00, 1.2: 0.00 |
| T3b-180, placement 2 + shell | above | 0.95 (0.95, 0.95, 0.95) | 2.01 | 1.05: 0.35, 1.15: 0.04 | 0.14 | -0.15: 0.02, -0.05: 0.24 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.02, 1.2: 0.00 |

## Extended bipolar profile (PD - healthy, mean over seeds, / its maximum)

| condition | row | -0.15 | -0.05 | 0.05 | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 | 0.75 | 0.85 | 0.95 | 1.05 | 1.15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S2, placement 2 | mid | 0.00 | 0.17 | 0.48 | 0.52 | 0.12 | 0.06 | 0.14 | 0.08 | 0.21 | 0.24 | 0.69 | 1.00 | 0.08 | 0.00 |
| S2, placement 2 | above | 0.01 | 0.26 | 0.86 | 0.83 | 0.17 | 0.06 | 0.07 | 0.08 | 0.06 | 0.09 | 0.62 | 1.00 | 0.34 | 0.05 |
| T3b-180, placement 2 | mid | 0.00 | 0.01 | 0.04 | 0.07 | 0.01 | 0.11 | 0.28 | 0.19 | 0.41 | 0.04 | 0.68 | 1.00 | 0.10 | 0.00 |
| T3b-180, placement 2 | above | 0.00 | 0.02 | 0.07 | 0.09 | 0.05 | 0.17 | 0.37 | 0.50 | 0.39 | 0.01 | 0.50 | 1.00 | 0.37 | 0.05 |
| S2, placement 3 | mid | 0.00 | 0.09 | 1.00 | 0.33 | 0.27 | 0.15 | 0.15 | 0.15 | 0.16 | 0.04 | 0.48 | 0.54 | 0.11 | 0.00 |
| S2, placement 3 | above | 0.00 | 0.20 | 0.69 | 0.76 | 0.46 | 0.13 | 0.05 | 0.04 | 0.07 | 0.05 | 0.63 | 1.00 | 0.38 | 0.05 |
| T3b-180, placement 3 | mid | 0.00 | 0.01 | 0.14 | 0.07 | 0.06 | 0.12 | 0.25 | 0.18 | 0.53 | 0.03 | 0.64 | 1.00 | 0.19 | 0.01 |
| T3b-180, placement 3 | above | 0.00 | 0.02 | 0.06 | 0.08 | 0.08 | 0.18 | 0.30 | 0.43 | 0.46 | 0.02 | 0.46 | 1.00 | 0.40 | 0.05 |
| S2, placement 2 + shell | mid | 0.00 | 0.16 | 0.47 | 0.49 | 0.11 | 0.05 | 0.13 | 0.07 | 0.20 | 0.23 | 0.65 | 1.00 | 0.09 | 0.00 |
| S2, placement 2 + shell | above | 0.01 | 0.26 | 0.87 | 0.83 | 0.17 | 0.06 | 0.07 | 0.08 | 0.06 | 0.10 | 0.62 | 1.00 | 0.34 | 0.05 |
| T3b-180, placement 2 + shell | mid | 0.00 | 0.01 | 0.04 | 0.06 | 0.01 | 0.10 | 0.25 | 0.17 | 0.36 | 0.03 | 0.60 | 1.00 | 0.06 | 0.00 |
| T3b-180, placement 2 + shell | above | 0.00 | 0.02 | 0.07 | 0.08 | 0.05 | 0.16 | 0.36 | 0.48 | 0.38 | 0.01 | 0.50 | 1.00 | 0.35 | 0.04 |

## Cancelled fraction per pair, extended row, PD (mean over seeds)

| condition | row | -0.15 | -0.05 | 0.05 | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 | 0.75 | 0.85 | 0.95 | 1.05 | 1.15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S2, placement 2 | mid | 0.77 | -0.27 | 0.42 | 0.81 | 0.95 | 0.96 | 0.95 | 0.96 | 0.95 | 0.94 | 0.87 | 0.49 | 0.45 | 0.68 |
| S2, placement 2 | above | 0.95 | 0.10 | 0.37 | 0.83 | 0.97 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.95 | 0.81 | 0.74 | 0.84 |
| T3b-180, placement 2 | mid | 0.83 | -0.13 | 0.35 | 0.75 | 0.95 | 0.84 | 0.81 | 0.93 | 0.93 | 0.99 | 0.90 | 0.50 | 0.35 | 0.69 |
| T3b-180, placement 2 | above | 0.98 | 0.61 | 0.30 | 0.78 | 0.93 | 0.87 | 0.86 | 0.92 | 0.96 | 1.00 | 0.95 | 0.79 | 0.66 | 0.73 |
| S2, placement 3 | mid | 0.84 | -0.16 | 0.15 | 0.81 | 0.91 | 0.94 | 0.95 | 0.95 | 0.95 | 0.97 | 0.87 | 0.61 | 0.38 | 0.63 |
| S2, placement 3 | above | 0.97 | 0.22 | 0.29 | 0.81 | 0.94 | 0.98 | 0.99 | 0.99 | 0.99 | 0.99 | 0.94 | 0.82 | 0.73 | 0.83 |
| T3b-180, placement 3 | mid | 0.88 | 0.13 | 0.14 | 0.77 | 0.89 | 0.88 | 0.87 | 0.94 | 0.92 | 0.99 | 0.91 | 0.60 | 0.31 | 0.64 |
| T3b-180, placement 3 | above | 0.98 | 0.67 | 0.36 | 0.76 | 0.88 | 0.87 | 0.89 | 0.92 | 0.96 | 1.00 | 0.96 | 0.80 | 0.66 | 0.73 |
| S2, placement 2 + shell | mid | 0.69 | -0.03 | 0.41 | 0.81 | 0.95 | 0.96 | 0.95 | 0.96 | 0.95 | 0.94 | 0.86 | 0.45 | 0.43 | 0.47 |
| S2, placement 2 + shell | above | 0.94 | 0.26 | 0.38 | 0.84 | 0.97 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.94 | 0.81 | 0.75 | 0.84 |
| T3b-180, placement 2 + shell | mid | 0.76 | 0.09 | 0.34 | 0.75 | 0.95 | 0.84 | 0.81 | 0.93 | 0.93 | 0.99 | 0.89 | 0.41 | 0.33 | 0.66 |
| T3b-180, placement 2 + shell | above | 0.96 | 0.66 | 0.32 | 0.79 | 0.93 | 0.87 | 0.86 | 0.92 | 0.96 | 1.00 | 0.95 | 0.78 | 0.64 | 0.75 |

## Shell cells (firing rate, Hz, t >= 500 ms)

| condition | state | per seed: mean (min-max), silent |
|---|---|---|
| S2, placement 2 + shell | PD | 9.9 (4.8-13.6), 0; 9.6 (6.0-14.4), 0; 10.1 (4.8-16.0), 0 |
| S2, placement 2 + shell | healthy | 9.3 (4.8-13.2), 0; 9.0 (5.2-12.8), 0; 9.5 (4.4-15.2), 0 |
| T3b-180, placement 2 + shell | PD | 10.1 (4.8-15.6), 0; 9.9 (6.0-15.6), 0; 10.2 (4.8-15.2), 0 |
| T3b-180, placement 2 + shell | healthy | 9.3 (4.8-13.2), 0; 9.0 (5.2-12.8), 0; 9.5 (4.4-15.2), 0 |
