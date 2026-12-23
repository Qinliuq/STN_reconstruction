# Placement seeds and soft boundary (results/sweetspot/lfp_placement.py)

Measured Pvalb, 603 cells, 3 input seeds; PD - healthy. Placement p: seeds loc = p, conn = 3 + p (p = 1: the earlier runs). LFP PROXY (line-source, 2-D model). "core" = contacts 0 ... 1 (comparable with every earlier run); "extended" = -0.2 ... 1.2 (no STN cells beyond 0 and 1; with the shell, shell cells there).

## Maxima (model x)

| condition | total density peak | PV+ density peak | spike raw beta max (seeds) | min/max | monopolar max mid / above (seeds) | bipolar core: where (per seed), mid / above | bipolar core interior max mid / above | n_eff < 8 |
|---|---|---|---|---|---|---|---|---|
| F-P placement 2 [reduced] | 0.55 | 0.70 | 0.95 (0.95, 0.95, 0.95) | 0.16 | 0.80 (0.80, 0.80, 0.80) / 0.80 (0.80, 0.80, 0.80) | dorsal end (dorsal end, dorsal end, dorsal end) / dorsal end (dorsal end, dorsal end, dorsal end) | 0.85 / 0.85 | - |
| F-P placement 2 [full PD] | 0.55 | 0.70 | 0.95 (0.95, 0.95, 0.95) | 0.20 | 0.80 (0.80, 0.80, 0.70) / 0.70 (0.70, 0.80, 0.70) | dorsal end (dorsal end, dorsal end, dorsal end) / dorsal end (dorsal end, dorsal end, dorsal end) | 0.85 / 0.55 | - |
| F-P placement 3 [reduced] | 0.45 | 0.70 | 0.90 (0.90, 0.90, 0.95) | 0.17 | 0.80 (0.80, 0.80, 0.80) / 0.80 (0.80, 0.80, 0.80) | dorsal end (dorsal end, dorsal end, dorsal end) / dorsal end (dorsal end, dorsal end, dorsal end) | 0.85 / 0.85 | - |
| F-P placement 3 [full PD] | 0.45 | 0.70 | 0.85 (0.85) | 0.22 | 0.80 (0.80) / 0.70 (0.70) | dorsal end (dorsal end) / dorsal end (dorsal end) | 0.85 / 0.85 | - |
| F-P placement 2 + shell [reduced] | 0.55 | 0.70 | 0.95 (0.95, 0.95, 0.95) | 0.16 | 0.80 (0.80, 0.80, 0.80) / 0.80 (0.80, 0.80, 0.80) | dorsal end (dorsal end, dorsal end, dorsal end) / dorsal end (dorsal end, dorsal end, dorsal end) | 0.85 / 0.85 | - |
| F-P placement 2 + shell [full PD] | 0.55 | 0.70 | 0.95 (0.95, 0.95, 0.95) | 0.20 | 0.80 (0.80, 0.80, 0.70) / 0.70 (0.70, 0.80, 0.70) | dorsal end (dorsal end, dorsal end, dorsal end) / dorsal end (dorsal end, dorsal end, dorsal end) | 0.85 / 0.85 | - |

## Bipolar end pair / interior max, core contacts (ventral, dorsal)

| condition | mid | above |
|---|---|---|
| F-P placement 2 [reduced] | ventral 0.06, dorsal 1.48 | ventral 0.15, dorsal 1.99 |
| F-P placement 2 [full PD] | ventral 0.15, dorsal 1.27 | ventral 0.28, dorsal 1.82 |
| F-P placement 3 [reduced] | ventral 0.22, dorsal 1.57 | ventral 0.13, dorsal 2.16 |
| F-P placement 3 [full PD] | ventral 0.54, dorsal 1.24 | ventral 0.17, dorsal 1.59 |
| F-P placement 2 + shell [reduced] | ventral 0.06, dorsal 1.67 | ventral 0.14, dorsal 2.01 |
| F-P placement 2 + shell [full PD] | ventral 0.15, dorsal 1.35 | ventral 0.28, dorsal 1.84 |

## Extended row (-0.2 ... 1.2): does the dorsal-end bipolar peak survive, and where does it move?

| condition | row | bipolar max (seeds) | pair 0.95 / inner max (0.15-0.85) | pairs beyond 1 / pair 0.95 | pair 0.05 / inner max | pairs below 0 / pair 0.05 | monopolar max | monopolar beyond the ends / max |
|---|---|---|---|---|---|---|---|---|
| F-P placement 2 [reduced] | mid | 0.95 (0.95, 0.95, 0.95) | 1.48 | 1.05: 0.10, 1.15: 0.00 | 0.06 | -0.15: 0.01, -0.05: 0.36 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.00, 1.2: 0.00 |
| F-P placement 2 [reduced] | above | 0.95 (0.95, 0.95, 0.95) | 1.99 | 1.05: 0.37, 1.15: 0.05 | 0.15 | -0.15: 0.01, -0.05: 0.24 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.02, 1.2: 0.00 |
| F-P placement 2 [full PD] | mid | 0.95 (0.95, 0.95, 0.95) | 1.27 | 1.05: 0.10, 1.15: 0.00 | 0.15 | -0.15: 0.02, -0.05: 0.48 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.00, 1.2: 0.00 |
| F-P placement 2 [full PD] | above | 0.95 (0.95, 0.95, 0.95) | 1.82 | 1.05: 0.37, 1.15: 0.05 | 0.28 | -0.15: 0.04, -0.05: 0.38 | 0.70 | -0.2: 0.01, -0.1: 0.01, 1.1: 0.03, 1.2: 0.01 |
| F-P placement 3 [reduced] | mid | 0.95 (0.95, 0.95, 0.95) | 1.57 | 1.05: 0.19, 1.15: 0.01 | 0.22 | -0.15: 0.00, -0.05: 0.10 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.00, 1.2: 0.00 |
| F-P placement 3 [reduced] | above | 0.95 (0.95, 0.95, 0.95) | 2.16 | 1.05: 0.40, 1.15: 0.05 | 0.13 | -0.15: 0.01, -0.05: 0.27 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.02, 1.2: 0.00 |
| F-P placement 3 [full PD] | mid | 0.95 (0.95) | 1.24 | 1.05: 0.20, 1.15: 0.01 | 0.54 | -0.15: 0.01, -0.05: 0.09 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.00, 1.2: 0.00 |
| F-P placement 3 [full PD] | above | 0.95 (0.95) | 1.59 | 1.05: 0.40, 1.15: 0.06 | 0.17 | -0.15: 0.05, -0.05: 0.38 | 0.70 | -0.2: 0.01, -0.1: 0.01, 1.1: 0.02, 1.2: 0.01 |
| F-P placement 2 + shell [reduced] | mid | 0.95 (0.95, 0.95, 0.95) | 1.67 | 1.05: 0.06, 1.15: 0.00 | 0.06 | -0.15: 0.01, -0.05: 0.35 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.00, 1.2: 0.00 |
| F-P placement 2 + shell [reduced] | above | 0.95 (0.95, 0.95, 0.95) | 2.01 | 1.05: 0.35, 1.15: 0.04 | 0.14 | -0.15: 0.02, -0.05: 0.24 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.02, 1.2: 0.00 |
| F-P placement 2 + shell [full PD] | mid | 0.95 (0.95, 0.95, 0.95) | 1.35 | 1.05: 0.08, 1.15: 0.00 | 0.15 | -0.15: 0.01, -0.05: 0.49 | 0.80 | -0.2: 0.00, -0.1: 0.00, 1.1: 0.00, 1.2: 0.00 |
| F-P placement 2 + shell [full PD] | above | 0.95 (0.95, 0.95, 0.95) | 1.84 | 1.05: 0.36, 1.15: 0.05 | 0.28 | -0.15: 0.04, -0.05: 0.39 | 0.70 | -0.2: 0.01, -0.1: 0.01, 1.1: 0.02, 1.2: 0.01 |

## Extended bipolar profile (PD - healthy, mean over seeds, / its maximum)

| condition | row | -0.15 | -0.05 | 0.05 | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 | 0.75 | 0.85 | 0.95 | 1.05 | 1.15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| F-P placement 2 [reduced] | mid | 0.00 | 0.01 | 0.04 | 0.07 | 0.01 | 0.11 | 0.28 | 0.19 | 0.41 | 0.04 | 0.68 | 1.00 | 0.10 | 0.00 |
| F-P placement 2 [reduced] | above | 0.00 | 0.02 | 0.07 | 0.09 | 0.05 | 0.17 | 0.37 | 0.50 | 0.39 | 0.01 | 0.50 | 1.00 | 0.37 | 0.05 |
| F-P placement 2 [full PD] | mid | 0.00 | 0.05 | 0.11 | 0.17 | 0.12 | 0.17 | 0.41 | 0.36 | 0.53 | 0.29 | 0.78 | 1.00 | 0.10 | 0.00 |
| F-P placement 2 [full PD] | above | 0.01 | 0.06 | 0.15 | 0.15 | 0.10 | 0.19 | 0.41 | 0.55 | 0.39 | 0.07 | 0.54 | 1.00 | 0.37 | 0.05 |
| F-P placement 3 [reduced] | mid | 0.00 | 0.01 | 0.14 | 0.07 | 0.06 | 0.12 | 0.25 | 0.18 | 0.53 | 0.03 | 0.64 | 1.00 | 0.19 | 0.01 |
| F-P placement 3 [reduced] | above | 0.00 | 0.02 | 0.06 | 0.08 | 0.08 | 0.18 | 0.30 | 0.43 | 0.46 | 0.02 | 0.46 | 1.00 | 0.40 | 0.05 |
| F-P placement 3 [full PD] | mid | 0.00 | 0.04 | 0.44 | 0.37 | 0.48 | 0.41 | 0.32 | 0.45 | 0.55 | 0.24 | 0.81 | 1.00 | 0.20 | 0.01 |
| F-P placement 3 [full PD] | above | 0.01 | 0.04 | 0.11 | 0.17 | 0.22 | 0.24 | 0.35 | 0.55 | 0.42 | 0.06 | 0.63 | 1.00 | 0.40 | 0.06 |
| F-P placement 2 + shell [reduced] | mid | 0.00 | 0.01 | 0.04 | 0.06 | 0.01 | 0.10 | 0.25 | 0.17 | 0.36 | 0.03 | 0.60 | 1.00 | 0.06 | 0.00 |
| F-P placement 2 + shell [reduced] | above | 0.00 | 0.02 | 0.07 | 0.08 | 0.05 | 0.16 | 0.36 | 0.48 | 0.38 | 0.01 | 0.50 | 1.00 | 0.35 | 0.04 |
| F-P placement 2 + shell [full PD] | mid | 0.00 | 0.05 | 0.11 | 0.16 | 0.11 | 0.16 | 0.38 | 0.33 | 0.50 | 0.27 | 0.74 | 1.00 | 0.08 | 0.00 |
| F-P placement 2 + shell [full PD] | above | 0.01 | 0.06 | 0.15 | 0.15 | 0.10 | 0.19 | 0.40 | 0.54 | 0.39 | 0.07 | 0.54 | 1.00 | 0.36 | 0.05 |

## Cancelled fraction per pair, extended row, PD (mean over seeds)

| condition | row | -0.15 | -0.05 | 0.05 | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 | 0.75 | 0.85 | 0.95 | 1.05 | 1.15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| F-P placement 2 [reduced] | mid | 0.83 | -0.13 | 0.35 | 0.75 | 0.95 | 0.84 | 0.81 | 0.93 | 0.93 | 0.99 | 0.90 | 0.50 | 0.35 | 0.69 |
| F-P placement 2 [reduced] | above | 0.98 | 0.61 | 0.30 | 0.78 | 0.93 | 0.87 | 0.86 | 0.92 | 0.96 | 1.00 | 0.95 | 0.79 | 0.66 | 0.73 |
| F-P placement 2 [full PD] | mid | 0.74 | -0.01 | 0.46 | 0.71 | 0.85 | 0.83 | 0.80 | 0.90 | 0.92 | 0.96 | 0.88 | 0.52 | 0.43 | 0.69 |
| F-P placement 2 [full PD] | above | 0.92 | 0.45 | 0.47 | 0.81 | 0.92 | 0.90 | 0.89 | 0.92 | 0.97 | 0.99 | 0.95 | 0.80 | 0.70 | 0.78 |
| F-P placement 3 [reduced] | mid | 0.88 | 0.13 | 0.14 | 0.77 | 0.89 | 0.88 | 0.87 | 0.94 | 0.92 | 0.99 | 0.91 | 0.60 | 0.31 | 0.64 |
| F-P placement 3 [reduced] | above | 0.98 | 0.67 | 0.36 | 0.76 | 0.88 | 0.87 | 0.89 | 0.92 | 0.96 | 1.00 | 0.96 | 0.80 | 0.66 | 0.73 |
| F-P placement 3 [full PD] | mid | 0.82 | 0.15 | 0.10 | 0.59 | 0.70 | 0.82 | 0.90 | 0.91 | 0.93 | 0.97 | 0.89 | 0.62 | 0.39 | 0.59 |
| F-P placement 3 [full PD] | above | 0.94 | 0.66 | 0.51 | 0.71 | 0.85 | 0.91 | 0.93 | 0.93 | 0.97 | 1.00 | 0.95 | 0.81 | 0.70 | 0.76 |
| F-P placement 2 + shell [reduced] | mid | 0.76 | 0.09 | 0.34 | 0.75 | 0.95 | 0.84 | 0.81 | 0.93 | 0.93 | 0.99 | 0.89 | 0.41 | 0.33 | 0.66 |
| F-P placement 2 + shell [reduced] | above | 0.96 | 0.66 | 0.32 | 0.79 | 0.93 | 0.87 | 0.86 | 0.92 | 0.96 | 1.00 | 0.95 | 0.78 | 0.64 | 0.75 |
| F-P placement 2 + shell [full PD] | mid | 0.72 | -0.02 | 0.44 | 0.71 | 0.85 | 0.83 | 0.80 | 0.90 | 0.92 | 0.96 | 0.88 | 0.47 | 0.42 | 0.60 |
| F-P placement 2 + shell [full PD] | above | 0.92 | 0.42 | 0.46 | 0.81 | 0.92 | 0.91 | 0.89 | 0.92 | 0.97 | 0.99 | 0.95 | 0.80 | 0.70 | 0.78 |

## Shell cells (firing rate, Hz, t >= 500 ms)

| condition | state | per seed: mean (min-max), silent |
|---|---|---|
| F-P placement 2 + shell [reduced] | PD | 10.1 (4.8-15.6), 0; 9.9 (6.0-15.6), 0; 10.2 (4.8-15.2), 0 |
| F-P placement 2 + shell [reduced] | healthy | 9.3 (4.8-13.2), 0; 9.0 (5.2-12.8), 0; 9.5 (4.4-15.2), 0 |
| F-P placement 2 + shell [full PD] | PD | 9.7 (4.8-14.0), 0; 9.5 (5.6-14.8), 0; 9.9 (4.8-15.2), 0 |
| F-P placement 2 + shell [full PD] | healthy | 9.3 (4.8-13.2), 0; 9.0 (5.2-12.8), 0; 9.5 (4.4-15.2), 0 |
