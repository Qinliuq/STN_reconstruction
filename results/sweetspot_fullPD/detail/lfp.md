# LFP proxy: beta (15-30 Hz) along the model axis (results/sweetspot/lfp_analysis.py)

LFP PROXY: NetPyNE line-source LFP of a 2-D model; dendrites not anatomically oriented. Contacts at 0.1 spacing; bipolar = adjacent difference at the midpoint. Spike raw beta = 13-30 Hz pairwise cross-power, kernel sigma 0.12, same runs. T3b 180 deg = main (cortex in phase with STN); 0 deg = anti-physiological control. Healthy runs: T3b PD - healthy uses the healthy T1 run of the same placement and seed (healthy cortex unchanged). Edge pairs = a contact outside the 1st-99th percentile of cell positions: the two outer pairs (0.05, 0.95).

## Maxima (PD - healthy, mean over seeds)

| condition | signal | row | max (model x) | rel. PV+ peak | seed maxima | max/mean | dorsal/ventral | max excl. end positions (seeds) | its height / overall max |
|---|---|---|---|---|---|---|---|---|---|
| F-P (Pvalb, T3b 180) [reduced] | spike raw beta | - | 0.95 (edge) (min 0.05, 0.17 of max) | +0.25 | 0.95, 0.95, 0.95 | 1.72 | 5.84 | 0.90 (0.90, 0.90, 0.90) | 0.99 |
| F-P (Pvalb, T3b 180) [reduced] | monopolar LFP beta | mid | 0.70 (interior) | +0.00 | 0.70, 0.70, 0.70 | 3.10 | 50.05 | 0.70 (0.70, 0.70, 0.70) | 1.00 |
| F-P (Pvalb, T3b 180) [reduced] | bipolar LFP beta | mid | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 3.95 | 14.91 | 0.65 (0.65, 0.65, 0.55) | 0.34 |
| F-P (Pvalb, T3b 180) [reduced] | monopolar LFP beta | above | 0.80 (interior) | +0.10 | 0.80, 0.80, 0.80 | 2.94 | 53.55 | 0.80 (0.80, 0.80, 0.80) | 1.00 |
| F-P (Pvalb, T3b 180) [reduced] | bipolar LFP beta | above | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 3.17 | 18.07 | 0.85 (0.85, 0.55, 0.85) | 0.50 |
| F-P (Pvalb, T3b 180) [full PD] | spike raw beta | - | 0.95 (edge) (min 0.05, 0.21 of max) | +0.25 | 0.95, 0.95, 0.95 | 1.78 | 4.86 | 0.90 (0.90, 0.90, 0.90) | 0.98 |
| F-P (Pvalb, T3b 180) [full PD] | monopolar LFP beta | mid | 0.70 (interior) | +0.00 | 0.70, 0.70, 0.70 | 2.75 | 9.04 | 0.70 (0.70, 0.70, 0.70) | 1.00 |
| F-P (Pvalb, T3b 180) [full PD] | bipolar LFP beta | mid | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 2.85 | 6.57 | 0.65 (0.65, 0.55, 0.65) | 0.40 |
| F-P (Pvalb, T3b 180) [full PD] | monopolar LFP beta | above | 0.80 (interior) | +0.10 | 0.80, 0.80, 0.70 | 2.61 | 28.38 | 0.80 (0.80, 0.80, 0.70) | 1.00 |
| F-P (Pvalb, T3b 180) [full PD] | bipolar LFP beta | above | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 2.82 | 7.80 | 0.85 (0.85, 0.85, 0.85) | 0.51 |
| F-U (uniform, T3b 180) [reduced] | spike raw beta | - | 0.95 (edge) (min 0.05, 0.19 of max) | +0.50 | 0.95, 0.95, 0.95 | 1.68 | 5.25 | 0.90 (0.90, 0.90, 0.90) | 0.99 |
| F-U (uniform, T3b 180) [reduced] | monopolar LFP beta | mid | 0.70 (interior) | +0.25 | 0.70, 0.70, 0.70 | 3.33 | 26.50 | 0.70 (0.70, 0.70, 0.70) | 1.00 |
| F-U (uniform, T3b 180) [reduced] | bipolar LFP beta | mid | 0.95 (edge) | +0.50 | 0.95, 0.95, 0.95 | 3.90 | 10.73 | 0.65 (0.65, 0.65, 0.65) | 0.46 |
| F-U (uniform, T3b 180) [reduced] | monopolar LFP beta | above | 0.80 (interior) | +0.35 | 0.80, 0.80, 0.70 | 2.81 | 66.83 | 0.80 (0.80, 0.80, 0.70) | 1.00 |
| F-U (uniform, T3b 180) [reduced] | bipolar LFP beta | above | 0.95 (edge) | +0.50 | 0.95, 0.95, 0.95 | 3.34 | 14.53 | 0.55 (0.55, 0.55, 0.55) | 0.48 |
| F-U (uniform, T3b 180) [full PD] | spike raw beta | - | 0.95 (edge) (min 0.05, 0.22 of max) | +0.50 | 0.95, 0.95, 0.95 | 1.75 | 4.48 | 0.90 (0.90, 0.90, 0.90) | 0.99 |
| F-U (uniform, T3b 180) [full PD] | monopolar LFP beta | mid | 0.70 (interior) | +0.25 | 0.70, 0.70, 0.70 | 3.02 | 3.98 | 0.70 (0.70, 0.70, 0.70) | 1.00 |
| F-U (uniform, T3b 180) [full PD] | bipolar LFP beta | mid | 0.95 (edge) | +0.50 | 0.95, 0.95, 0.95 | 2.49 | 4.61 | 0.65 (0.65, 0.65, 0.65) | 0.57 |
| F-U (uniform, T3b 180) [full PD] | monopolar LFP beta | above | 0.80 (interior) | +0.35 | 0.80, 0.70, 0.80 | 2.64 | 22.66 | 0.80 (0.80, 0.70, 0.80) | 1.00 |
| F-U (uniform, T3b 180) [full PD] | bipolar LFP beta | above | 0.95 (edge) | +0.50 | 0.95, 0.95, 0.95 | 2.88 | 6.91 | 0.55 (0.55, 0.55, 0.55) | 0.52 |
| F-P0 (Pvalb, T3b 0) [reduced] | spike raw beta | - | 0.95 (edge) (min 0.55, 0.11 of max) | +0.25 | 0.95, 0.95, 0.05 | 1.64 | 1.05 | 0.10 (0.90, 0.90, 0.10) | 0.95 |
| F-P0 (Pvalb, T3b 0) [reduced] | monopolar LFP beta | mid | 0.70 (interior) | +0.00 | 0.80, 0.70, 0.70 | 2.91 | 13.02 | 0.70 (0.80, 0.70, 0.70) | 1.00 |
| F-P0 (Pvalb, T3b 0) [reduced] | bipolar LFP beta | mid | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 3.16 | 6.53 | 0.65 (0.85, 0.65, 0.65) | 0.46 |
| F-P0 (Pvalb, T3b 0) [reduced] | monopolar LFP beta | above | 0.80 (interior) | +0.10 | 0.80, 0.80, 0.80 | 2.89 | 15.13 | 0.80 (0.80, 0.80, 0.80) | 1.00 |
| F-P0 (Pvalb, T3b 0) [reduced] | bipolar LFP beta | above | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 2.70 | 8.19 | 0.55 (0.55, 0.55, 0.55) | 0.62 |
| F-P0 (Pvalb, T3b 0) [full PD] | spike raw beta | - | 0.05 (edge) (min 0.65, 0.09 of max) | -0.65 | 0.05, 0.05, 0.05 | 2.31 | 0.20 | 0.10 (0.10, 0.10, 0.10) | 0.97 |
| F-P0 (Pvalb, T3b 0) [full PD] | monopolar LFP beta | mid | 0.80 (interior) | +0.10 | 0.80, 0.70, 0.80 | 2.45 | 2.50 | 0.80 (0.80, 0.70, 0.80) | 1.00 |
| F-P0 (Pvalb, T3b 0) [full PD] | bipolar LFP beta | mid | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 1.96 | 3.35 | 0.55 (0.55, 0.65, 0.55) | 0.62 |
| F-P0 (Pvalb, T3b 0) [full PD] | monopolar LFP beta | above | 0.80 (interior) | +0.10 | 0.80, 0.80, 0.80 | 2.51 | 4.86 | 0.80 (0.80, 0.80, 0.80) | 1.00 |
| F-P0 (Pvalb, T3b 0) [full PD] | bipolar LFP beta | above | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 2.18 | 3.90 | 0.55 (0.55, 0.55, 0.55) | 0.72 |
| F-PT1 (Pvalb, no ctx beta) [reduced] | spike raw beta | - | 0.50 (interior) (min 0.05, 0.78 of max) | -0.20 | 0.50, 0.55, 0.50 | 1.09 | 1.11 | 0.50 (0.50, 0.55, 0.50) | 1.00 |
| F-PT1 (Pvalb, no ctx beta) [reduced] | monopolar LFP beta | mid | 0.70 (interior) | +0.00 | 0.60, 0.30, 0.70 | 1.60 | 4.29 | 0.70 (0.60, 0.30, 0.70) | 1.00 |
| F-PT1 (Pvalb, no ctx beta) [reduced] | bipolar LFP beta | mid | 0.95 (edge) | +0.25 | 0.15, 0.95, 0.95 | 2.47 | 1.38 | 0.15 (0.15, 0.15, 0.15) | 0.91 |
| F-PT1 (Pvalb, no ctx beta) [reduced] | monopolar LFP beta | above | 0.70 (interior) | +0.00 | 0.70, 0.70, 0.70 | 1.75 | 32.18 | 0.70 (0.70, 0.70, 0.70) | 1.00 |
| F-PT1 (Pvalb, no ctx beta) [reduced] | bipolar LFP beta | above | 0.95 (edge) | +0.25 | 0.15, 0.95, 0.95 | 2.49 | 1.29 | 0.15 (0.15, 0.15, 0.15) | 0.92 |
| F-PT1 (Pvalb, no ctx beta) [full PD] | spike raw beta | - | 0.50 (interior) (min 0.95, 0.79 of max) | -0.20 | 0.50, 0.60, 0.50 | 1.08 | 0.86 | 0.50 (0.50, 0.60, 0.50) | 1.00 |
| F-PT1 (Pvalb, no ctx beta) [full PD] | monopolar LFP beta | mid | 0.30 (interior) | -0.40 | 0.30, 0.60, 0.30 | 1.54 | 1.20 | 0.30 (0.30, 0.60, 0.30) | 1.00 |
| F-PT1 (Pvalb, no ctx beta) [full PD] | bipolar LFP beta | mid | 0.25 (interior) | -0.45 | 0.25, 0.15, 0.25 | 1.56 | 1.23 | 0.25 (0.25, 0.15, 0.25) | 1.00 |
| F-PT1 (Pvalb, no ctx beta) [full PD] | monopolar LFP beta | above | 0.70 (interior) | +0.00 | 0.70, 0.70, 0.70 | 1.66 | 3.53 | 0.70 (0.70, 0.70, 0.70) | 1.00 |
| F-PT1 (Pvalb, no ctx beta) [full PD] | bipolar LFP beta | above | 0.15 (interior) | -0.55 | 0.15, 0.15, 0.05 | 1.61 | 1.01 | 0.15 (0.15, 0.15, 0.15) | 1.00 |

## Bipolar maximum: end pairs or interior (PD - healthy)

"ventral end" / "dorsal end" / "both ends" = that end pair (those end pairs) exceed every interior pair; "interior" = no end pair does. Interior pairs = 0.15 ... 0.85.

| condition | row | mean profile | per seed | end pair / interior max (ventral, dorsal) | interior max (mean; seeds) |
|---|---|---|---|---|---|
| F-P (Pvalb, T3b 180) [reduced] | mid | dorsal end | dorsal end, dorsal end, dorsal end | 0.20, 2.96 | 0.65; 0.65, 0.65, 0.55 |
| F-P (Pvalb, T3b 180) [reduced] | above | dorsal end | dorsal end, dorsal end, dorsal end | 0.11, 2.02 | 0.85; 0.85, 0.55, 0.85 |
| F-P (Pvalb, T3b 180) [full PD] | mid | dorsal end | dorsal end, dorsal end, dorsal end | 0.38, 2.51 | 0.65; 0.65, 0.55, 0.65 |
| F-P (Pvalb, T3b 180) [full PD] | above | dorsal end | dorsal end, dorsal end, dorsal end | 0.25, 1.95 | 0.85; 0.85, 0.85, 0.85 |
| F-U (uniform, T3b 180) [reduced] | mid | dorsal end | dorsal end, dorsal end, dorsal end | 0.20, 2.16 | 0.65; 0.65, 0.65, 0.65 |
| F-U (uniform, T3b 180) [reduced] | above | dorsal end | dorsal end, dorsal end, dorsal end | 0.14, 2.10 | 0.55; 0.55, 0.55, 0.55 |
| F-U (uniform, T3b 180) [full PD] | mid | dorsal end | dorsal end, dorsal end, dorsal end | 0.38, 1.75 | 0.65; 0.65, 0.65, 0.65 |
| F-U (uniform, T3b 180) [full PD] | above | dorsal end | dorsal end, dorsal end, dorsal end | 0.28, 1.93 | 0.55; 0.55, 0.55, 0.55 |
| F-P0 (Pvalb, T3b 0) [reduced] | mid | dorsal end | dorsal end, dorsal end, dorsal end | 0.34, 2.19 | 0.65; 0.85, 0.65, 0.65 |
| F-P0 (Pvalb, T3b 0) [reduced] | above | dorsal end | dorsal end, dorsal end, dorsal end | 0.20, 1.62 | 0.55; 0.55, 0.55, 0.55 |
| F-P0 (Pvalb, T3b 0) [full PD] | mid | dorsal end | dorsal end, dorsal end, dorsal end | 0.48, 1.61 | 0.55; 0.55, 0.65, 0.55 |
| F-P0 (Pvalb, T3b 0) [full PD] | above | dorsal end | dorsal end, dorsal end, dorsal end | 0.36, 1.40 | 0.55; 0.55, 0.55, 0.55 |
| F-PT1 (Pvalb, no ctx beta) [reduced] | mid | dorsal end | interior, dorsal end, dorsal end | 0.79, 1.10 | 0.15; 0.15, 0.15, 0.15 |
| F-PT1 (Pvalb, no ctx beta) [reduced] | above | dorsal end | interior, dorsal end, dorsal end | 0.85, 1.09 | 0.15; 0.15, 0.15, 0.15 |
| F-PT1 (Pvalb, no ctx beta) [full PD] | mid | interior | interior, interior, interior | 0.51, 0.63 | 0.25; 0.25, 0.15, 0.25 |
| F-PT1 (Pvalb, no ctx beta) [full PD] | above | interior | interior, interior, ventral end | 0.84, 0.85 | 0.15; 0.15, 0.15, 0.15 |

## Bipolar profile over interior pairs only (PD - healthy, mean over seeds, each row / its own interior max)

| condition | row | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 | 0.75 | 0.85 |
|---|---|---|---|---|---|---|---|---|---|
| F-P (Pvalb, T3b 180) [reduced] | mid | 0.29 | 0.12 | 0.29 | 0.61 | 0.95 | 1.00 | 0.07 | 1.00 |
| F-P (Pvalb, T3b 180) [reduced] | above | 0.17 | 0.17 | 0.39 | 0.71 | 0.98 | 0.79 | 0.03 | 1.00 |
| F-P (Pvalb, T3b 180) [full PD] | mid | 0.59 | 0.55 | 0.68 | 0.87 | 0.98 | 1.00 | 0.44 | 0.81 |
| F-P (Pvalb, T3b 180) [full PD] | above | 0.31 | 0.32 | 0.56 | 0.82 | 0.91 | 0.67 | 0.13 | 1.00 |
| F-U (uniform, T3b 180) [reduced] | mid | 0.06 | 0.16 | 0.21 | 0.37 | 0.60 | 1.00 | 0.18 | 0.60 |
| F-U (uniform, T3b 180) [reduced] | above | 0.16 | 0.17 | 0.39 | 0.73 | 1.00 | 0.68 | 0.03 | 0.89 |
| F-U (uniform, T3b 180) [full PD] | mid | 0.31 | 0.52 | 0.63 | 0.62 | 0.75 | 1.00 | 0.36 | 0.70 |
| F-U (uniform, T3b 180) [full PD] | above | 0.31 | 0.27 | 0.44 | 0.75 | 1.00 | 0.70 | 0.13 | 0.90 |
| F-P0 (Pvalb, T3b 0) [reduced] | mid | 0.36 | 0.15 | 0.50 | 0.53 | 0.86 | 1.00 | 0.06 | 0.94 |
| F-P0 (Pvalb, T3b 0) [reduced] | above | 0.20 | 0.14 | 0.39 | 0.74 | 1.00 | 0.83 | 0.05 | 0.83 |
| F-P0 (Pvalb, T3b 0) [full PD] | mid | 0.67 | 0.65 | 0.86 | 0.75 | 1.00 | 0.93 | 0.38 | 0.91 |
| F-P0 (Pvalb, T3b 0) [full PD] | above | 0.33 | 0.24 | 0.49 | 0.79 | 1.00 | 0.79 | 0.20 | 0.81 |
| F-PT1 (Pvalb, no ctx beta) [reduced] | mid | 1.00 | 0.32 | 0.20 | 0.15 | 0.23 | 0.07 | 0.20 | 0.39 |
| F-PT1 (Pvalb, no ctx beta) [reduced] | above | 1.00 | 0.46 | 0.07 | 0.03 | 0.05 | 0.05 | 0.10 | 0.68 |
| F-PT1 (Pvalb, no ctx beta) [full PD] | mid | 0.84 | 1.00 | 0.72 | 0.64 | 0.68 | 0.49 | 0.49 | 0.39 |
| F-PT1 (Pvalb, no ctx beta) [full PD] | above | 1.00 | 0.78 | 0.50 | 0.44 | 0.42 | 0.34 | 0.39 | 0.64 |

## Cancelled fraction per pair, 1 - P_bip / (P_k + P_k+1), PD, mean over seeds (edge pairs in italics)

| condition | row | 0.05 | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 | 0.75 | 0.85 | 0.95 | mean | interior mean | bip/mono |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| F-P (Pvalb, T3b 180) [reduced] | mid | *0.21* | 0.71 | 0.91 | 0.88 | 0.86 | 0.90 | 0.94 | 0.99 | 0.94 | *0.53* | 0.79 | 0.89 | 0.20 |
| F-P (Pvalb, T3b 180) [reduced] | above | *0.40* | 0.75 | 0.89 | 0.87 | 0.88 | 0.92 | 0.96 | 1.00 | 0.96 | *0.80* | 0.84 | 0.90 | 0.13 |
| F-P (Pvalb, T3b 180) [full PD] | mid | *0.28* | 0.66 | 0.78 | 0.79 | 0.83 | 0.90 | 0.93 | 0.97 | 0.94 | *0.54* | 0.76 | 0.85 | 0.26 |
| F-P (Pvalb, T3b 180) [full PD] | above | *0.47* | 0.78 | 0.89 | 0.89 | 0.91 | 0.94 | 0.97 | 0.99 | 0.96 | *0.82* | 0.86 | 0.92 | 0.12 |
| F-U (uniform, T3b 180) [reduced] | mid | *0.28* | 0.88 | 0.86 | 0.88 | 0.89 | 0.91 | 0.93 | 0.99 | 0.95 | *0.51* | 0.81 | 0.91 | 0.20 |
| F-U (uniform, T3b 180) [reduced] | above | *0.37* | 0.80 | 0.90 | 0.88 | 0.89 | 0.93 | 0.97 | 1.00 | 0.96 | *0.80* | 0.85 | 0.92 | 0.12 |
| F-U (uniform, T3b 180) [full PD] | mid | *0.28* | 0.73 | 0.76 | 0.78 | 0.84 | 0.89 | 0.92 | 0.97 | 0.93 | *0.54* | 0.76 | 0.85 | 0.28 |
| F-U (uniform, T3b 180) [full PD] | above | *0.48* | 0.79 | 0.91 | 0.90 | 0.90 | 0.93 | 0.97 | 0.99 | 0.96 | *0.82* | 0.87 | 0.92 | 0.13 |
| F-P0 (Pvalb, T3b 0) [reduced] | mid | *0.37* | 0.79 | 0.92 | 0.82 | 0.83 | 0.86 | 0.92 | 0.99 | 0.93 | *0.53* | 0.80 | 0.88 | 0.24 |
| F-P0 (Pvalb, T3b 0) [reduced] | above | *0.66* | 0.88 | 0.94 | 0.87 | 0.83 | 0.88 | 0.95 | 1.00 | 0.95 | *0.78* | 0.87 | 0.91 | 0.16 |
| F-P0 (Pvalb, T3b 0) [full PD] | mid | *0.45* | 0.73 | 0.80 | 0.74 | 0.78 | 0.82 | 0.90 | 0.96 | 0.90 | *0.50* | 0.76 | 0.83 | 0.35 |
| F-P0 (Pvalb, T3b 0) [full PD] | above | *0.70* | 0.89 | 0.94 | 0.90 | 0.86 | 0.89 | 0.95 | 0.99 | 0.94 | *0.77* | 0.88 | 0.92 | 0.17 |
| F-PT1 (Pvalb, no ctx beta) [reduced] | mid | *0.28* | 0.75 | 0.92 | 0.94 | 0.95 | 0.94 | 0.96 | 0.95 | 0.91 | *0.49* | 0.81 | 0.92 | 0.22 |
| F-PT1 (Pvalb, no ctx beta) [reduced] | above | *0.35* | 0.81 | 0.95 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.95 | *0.82* | 0.88 | 0.96 | 0.09 |
| F-PT1 (Pvalb, no ctx beta) [full PD] | mid | *0.41* | 0.65 | 0.74 | 0.82 | 0.84 | 0.83 | 0.87 | 0.86 | 0.85 | *0.51* | 0.74 | 0.81 | 0.45 |
| F-PT1 (Pvalb, no ctx beta) [full PD] | above | *0.59* | 0.82 | 0.92 | 0.96 | 0.96 | 0.97 | 0.98 | 0.97 | 0.94 | *0.84* | 0.89 | 0.94 | 0.13 |

## Every run

| run | row | bipolar max | where | interior max | cancellation per pair (0.05 ... 0.95) |
|---|---|---|---|---|---|
| N600_pvalb_T3b_p180_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | mid | 0.95 | dorsal end | 0.65 | 0.20 0.72 0.89 0.87 0.87 0.91 0.94 1.00 0.94 0.52 |
| N600_pvalb_T3b_p180_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | mid | 0.95 | dorsal end | 0.65 | 0.26 0.70 0.92 0.88 0.83 0.90 0.94 0.99 0.94 0.54 |
| N600_pvalb_T3b_p180_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | mid | 0.95 | dorsal end | 0.55 | 0.16 0.73 0.92 0.88 0.87 0.89 0.96 0.99 0.94 0.51 |
| N600_pvalb_T3b_p180_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | above | 0.95 | dorsal end | 0.85 | 0.48 0.76 0.89 0.86 0.88 0.92 0.96 1.00 0.95 0.80 |
| N600_pvalb_T3b_p180_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | above | 0.95 | dorsal end | 0.55 | 0.47 0.76 0.89 0.86 0.87 0.92 0.96 1.00 0.96 0.80 |
| N600_pvalb_T3b_p180_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | above | 0.95 | dorsal end | 0.85 | 0.26 0.73 0.89 0.87 0.88 0.92 0.97 1.00 0.95 0.79 |
| N600_pvalb_T3b_p180_full_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | mid | 0.95 | dorsal end | 0.65 | 0.36 0.75 0.73 0.73 0.84 0.90 0.93 0.97 0.94 0.51 |
| N600_pvalb_T3b_p180_full_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | mid | 0.95 | dorsal end | 0.55 | 0.25 0.66 0.82 0.88 0.84 0.89 0.94 0.98 0.94 0.56 |
| N600_pvalb_T3b_p180_full_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | mid | 0.95 | dorsal end | 0.65 | 0.23 0.55 0.80 0.75 0.82 0.89 0.93 0.96 0.93 0.55 |
| N600_pvalb_T3b_p180_full_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | above | 0.95 | dorsal end | 0.85 | 0.53 0.82 0.88 0.88 0.91 0.95 0.97 0.99 0.96 0.82 |
| N600_pvalb_T3b_p180_full_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | above | 0.95 | dorsal end | 0.85 | 0.44 0.76 0.88 0.91 0.92 0.95 0.97 1.00 0.96 0.83 |
| N600_pvalb_T3b_p180_full_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | above | 0.95 | dorsal end | 0.85 | 0.44 0.76 0.90 0.86 0.89 0.94 0.97 0.99 0.95 0.82 |
| N600_uniform_T3b_p180_lfp_s1 (healthy N600_uniform_T1_lfp_s1) | mid | 0.95 | dorsal end | 0.65 | 0.21 0.90 0.86 0.86 0.90 0.91 0.93 0.99 0.95 0.50 |
| N600_uniform_T3b_p180_lfp_s2 (healthy N600_uniform_T1_lfp_s2) | mid | 0.95 | dorsal end | 0.65 | 0.38 0.83 0.88 0.88 0.89 0.91 0.92 0.99 0.95 0.53 |
| N600_uniform_T3b_p180_lfp_s3 (healthy N600_uniform_T1_lfp_s3) | mid | 0.95 | dorsal end | 0.65 | 0.24 0.90 0.84 0.91 0.90 0.91 0.93 0.98 0.94 0.51 |
| N600_uniform_T3b_p180_lfp_s1 (healthy N600_uniform_T1_lfp_s1) | above | 0.95 | dorsal end | 0.55 | 0.35 0.79 0.90 0.87 0.90 0.93 0.97 1.00 0.96 0.80 |
| N600_uniform_T3b_p180_lfp_s2 (healthy N600_uniform_T1_lfp_s2) | above | 0.95 | dorsal end | 0.55 | 0.52 0.82 0.90 0.87 0.89 0.92 0.97 1.00 0.96 0.81 |
| N600_uniform_T3b_p180_lfp_s3 (healthy N600_uniform_T1_lfp_s3) | above | 0.95 | dorsal end | 0.55 | 0.24 0.77 0.89 0.90 0.90 0.93 0.97 1.00 0.96 0.80 |
| N600_uniform_T3b_p180_full_lfp_s1 (healthy N600_uniform_T1_lfp_s1) | mid | 0.95 | dorsal end | 0.65 | 0.14 0.73 0.71 0.78 0.84 0.88 0.93 0.97 0.94 0.49 |
| N600_uniform_T3b_p180_full_lfp_s2 (healthy N600_uniform_T1_lfp_s2) | mid | 0.95 | dorsal end | 0.65 | 0.45 0.69 0.78 0.75 0.81 0.90 0.91 0.97 0.92 0.57 |
| N600_uniform_T3b_p180_full_lfp_s3 (healthy N600_uniform_T1_lfp_s3) | mid | 0.95 | dorsal end | 0.65 | 0.26 0.77 0.78 0.80 0.86 0.87 0.90 0.98 0.92 0.55 |
| N600_uniform_T3b_p180_full_lfp_s1 (healthy N600_uniform_T1_lfp_s1) | above | 0.95 | dorsal end | 0.55 | 0.44 0.75 0.90 0.90 0.90 0.93 0.97 0.99 0.96 0.81 |
| N600_uniform_T3b_p180_full_lfp_s2 (healthy N600_uniform_T1_lfp_s2) | above | 0.95 | dorsal end | 0.55 | 0.52 0.83 0.91 0.90 0.90 0.93 0.97 0.99 0.96 0.82 |
| N600_uniform_T3b_p180_full_lfp_s3 (healthy N600_uniform_T1_lfp_s3) | above | 0.95 | dorsal end | 0.55 | 0.46 0.80 0.91 0.91 0.91 0.93 0.97 1.00 0.96 0.82 |
| N600_pvalb_T3b_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | mid | 0.95 | dorsal end | 0.85 | 0.38 0.80 0.91 0.81 0.82 0.85 0.93 0.99 0.93 0.56 |
| N600_pvalb_T3b_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | mid | 0.95 | dorsal end | 0.65 | 0.39 0.77 0.92 0.84 0.83 0.87 0.92 0.99 0.92 0.52 |
| N600_pvalb_T3b_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | mid | 0.95 | dorsal end | 0.65 | 0.33 0.81 0.92 0.81 0.84 0.87 0.91 0.99 0.94 0.50 |
| N600_pvalb_T3b_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | above | 0.95 | dorsal end | 0.55 | 0.67 0.88 0.95 0.88 0.83 0.88 0.95 1.00 0.95 0.79 |
| N600_pvalb_T3b_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | above | 0.95 | dorsal end | 0.55 | 0.65 0.86 0.94 0.89 0.84 0.88 0.95 1.00 0.95 0.78 |
| N600_pvalb_T3b_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | above | 0.95 | dorsal end | 0.55 | 0.67 0.89 0.94 0.86 0.83 0.88 0.95 1.00 0.95 0.77 |
| N600_pvalb_T3b_full_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | mid | 0.95 | dorsal end | 0.55 | 0.51 0.77 0.77 0.76 0.72 0.81 0.91 0.96 0.89 0.55 |
| N600_pvalb_T3b_full_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | mid | 0.95 | dorsal end | 0.65 | 0.40 0.74 0.82 0.72 0.82 0.85 0.87 0.97 0.90 0.49 |
| N600_pvalb_T3b_full_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | mid | 0.95 | dorsal end | 0.55 | 0.45 0.67 0.81 0.75 0.81 0.81 0.92 0.96 0.90 0.46 |
| N600_pvalb_T3b_full_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | above | 0.95 | dorsal end | 0.55 | 0.77 0.91 0.94 0.90 0.82 0.87 0.94 0.99 0.94 0.78 |
| N600_pvalb_T3b_full_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | above | 0.95 | dorsal end | 0.55 | 0.65 0.86 0.93 0.90 0.89 0.89 0.94 0.99 0.94 0.77 |
| N600_pvalb_T3b_full_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | above | 0.95 | dorsal end | 0.55 | 0.69 0.89 0.95 0.89 0.86 0.89 0.96 0.99 0.94 0.77 |
| N600_pvalb_T1_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | mid | 0.15 | interior | 0.15 | 0.24 0.72 0.91 0.94 0.96 0.94 0.96 0.94 0.88 0.49 |
| N600_pvalb_T1_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | mid | 0.95 | dorsal end | 0.15 | 0.31 0.77 0.93 0.94 0.93 0.96 0.96 0.96 0.92 0.49 |
| N600_pvalb_T1_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | mid | 0.95 | dorsal end | 0.15 | 0.27 0.77 0.93 0.95 0.95 0.93 0.96 0.95 0.93 0.50 |
| N600_pvalb_T1_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | above | 0.15 | interior | 0.15 | 0.27 0.78 0.95 0.99 0.99 0.99 0.99 0.99 0.94 0.82 |
| N600_pvalb_T1_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | above | 0.95 | dorsal end | 0.15 | 0.39 0.82 0.96 0.99 0.99 0.99 0.99 0.99 0.95 0.81 |
| N600_pvalb_T1_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | above | 0.95 | dorsal end | 0.15 | 0.39 0.82 0.95 0.99 0.99 0.99 0.99 0.99 0.95 0.81 |
| N600_pvalb_T1_full_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | mid | 0.25 | interior | 0.25 | 0.43 0.64 0.77 0.83 0.84 0.84 0.89 0.81 0.83 0.50 |
| N600_pvalb_T1_full_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | mid | 0.15 | interior | 0.15 | 0.48 0.63 0.79 0.84 0.83 0.86 0.87 0.90 0.87 0.56 |
| N600_pvalb_T1_full_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | mid | 0.25 | interior | 0.25 | 0.30 0.69 0.67 0.78 0.84 0.81 0.84 0.87 0.84 0.47 |
| N600_pvalb_T1_full_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | above | 0.15 | interior | 0.15 | 0.58 0.81 0.92 0.97 0.98 0.96 0.98 0.97 0.94 0.85 |
| N600_pvalb_T1_full_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | above | 0.15 | interior | 0.15 | 0.61 0.80 0.92 0.95 0.96 0.97 0.97 0.98 0.95 0.84 |
| N600_pvalb_T1_full_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | above | 0.05 | ventral end | 0.15 | 0.58 0.85 0.92 0.95 0.96 0.97 0.98 0.97 0.92 0.82 |
