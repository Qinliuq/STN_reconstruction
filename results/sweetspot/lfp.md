# LFP proxy: beta (15-30 Hz) along the model axis (results/sweetspot/lfp_analysis.py)

LFP PROXY: NetPyNE line-source LFP of a 2-D model; dendrites not anatomically oriented. Contacts at 0.1 spacing; bipolar = adjacent difference at the midpoint. Spike raw beta = 13-30 Hz pairwise cross-power, kernel sigma 0.12, same runs. T3b 180 deg = main (cortex in phase with STN); 0 deg = anti-physiological control. Healthy runs: T3b PD - healthy uses the healthy T1 run of the same placement and seed (healthy cortex unchanged). Edge pairs = a contact outside the 1st-99th percentile of cell positions: the two outer pairs (0.05, 0.95).

## Maxima (PD - healthy, mean over seeds)

| condition | signal | row | max (model x) | rel. PV+ peak | seed maxima | max/mean | dorsal/ventral | max excl. end positions (seeds) | its height / overall max |
|---|---|---|---|---|---|---|---|---|---|
| S2-LFP (Pvalb, T1) | spike raw beta | - | 0.50 (interior) (min 0.05, 0.78 of max) | -0.20 | 0.50, 0.55, 0.50 | 1.09 | 1.11 | 0.50 (0.50, 0.55, 0.50) | 1.00 |
| S2-LFP (Pvalb, T1) | monopolar LFP beta | mid | 0.70 (interior) | +0.00 | 0.60, 0.30, 0.70 | 1.60 | 4.29 | 0.70 (0.60, 0.30, 0.70) | 1.00 |
| S2-LFP (Pvalb, T1) | bipolar LFP beta | mid | 0.95 (edge) | +0.25 | 0.15, 0.95, 0.95 | 2.47 | 1.38 | 0.15 (0.15, 0.15, 0.15) | 0.91 |
| S2-LFP (Pvalb, T1) | monopolar LFP beta | above | 0.70 (interior) | +0.00 | 0.70, 0.70, 0.70 | 1.75 | 32.18 | 0.70 (0.70, 0.70, 0.70) | 1.00 |
| S2-LFP (Pvalb, T1) | bipolar LFP beta | above | 0.95 (edge) | +0.25 | 0.15, 0.95, 0.95 | 2.49 | 1.29 | 0.15 (0.15, 0.15, 0.15) | 0.92 |
| T3b 180 deg (Pvalb) | spike raw beta | - | 0.95 (edge) (min 0.05, 0.17 of max) | +0.25 | 0.95, 0.95, 0.95 | 1.72 | 5.84 | 0.90 (0.90, 0.90, 0.90) | 0.99 |
| T3b 180 deg (Pvalb) | monopolar LFP beta | mid | 0.70 (interior) | +0.00 | 0.70, 0.70, 0.70 | 3.10 | 50.05 | 0.70 (0.70, 0.70, 0.70) | 1.00 |
| T3b 180 deg (Pvalb) | bipolar LFP beta | mid | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 3.95 | 14.91 | 0.65 (0.65, 0.65, 0.55) | 0.34 |
| T3b 180 deg (Pvalb) | monopolar LFP beta | above | 0.80 (interior) | +0.10 | 0.80, 0.80, 0.80 | 2.94 | 53.55 | 0.80 (0.80, 0.80, 0.80) | 1.00 |
| T3b 180 deg (Pvalb) | bipolar LFP beta | above | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 3.17 | 18.07 | 0.85 (0.85, 0.55, 0.85) | 0.50 |
| T3b 0 deg control (Pvalb) | spike raw beta | - | 0.95 (edge) (min 0.55, 0.11 of max) | +0.25 | 0.95, 0.95, 0.05 | 1.64 | 1.05 | 0.10 (0.90, 0.90, 0.10) | 0.95 |
| T3b 0 deg control (Pvalb) | monopolar LFP beta | mid | 0.70 (interior) | +0.00 | 0.80, 0.70, 0.70 | 2.91 | 13.02 | 0.70 (0.80, 0.70, 0.70) | 1.00 |
| T3b 0 deg control (Pvalb) | bipolar LFP beta | mid | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 3.16 | 6.53 | 0.65 (0.85, 0.65, 0.65) | 0.46 |
| T3b 0 deg control (Pvalb) | monopolar LFP beta | above | 0.80 (interior) | +0.10 | 0.80, 0.80, 0.80 | 2.89 | 15.13 | 0.80 (0.80, 0.80, 0.80) | 1.00 |
| T3b 0 deg control (Pvalb) | bipolar LFP beta | above | 0.95 (edge) | +0.25 | 0.95, 0.95, 0.95 | 2.70 | 8.19 | 0.55 (0.55, 0.55, 0.55) | 0.62 |
| S3-LFP (uniform PV+, T1) | spike raw beta | - | 0.50 (interior) (min 0.95, 0.83 of max) | +0.05 | 0.45, 0.50, 0.45 | 1.08 | 0.97 | 0.50 (0.45, 0.50, 0.45) | 1.00 |
| S3-LFP (uniform PV+, T1) | monopolar LFP beta | mid | 0.70 (interior) | +0.25 | 0.70, 0.70, 0.70 | 1.84 | 2.30 | 0.70 (0.70, 0.70, 0.70) | 1.00 |
| S3-LFP (uniform PV+, T1) | bipolar LFP beta | mid | 0.05 (edge) | -0.40 | 0.05, 0.05, 0.05 | 2.70 | 0.78 | 0.25 (0.25, 0.85, 0.25) | 0.46 |
| S3-LFP (uniform PV+, T1) | monopolar LFP beta | above | 0.70 (interior) | +0.25 | 0.60, 0.70, 0.70 | 1.72 | 16.92 | 0.70 (0.60, 0.70, 0.70) | 1.00 |
| S3-LFP (uniform PV+, T1) | bipolar LFP beta | above | 0.95 (edge) | +0.50 | 0.95, 0.95, 0.95 | 2.54 | 1.12 | 0.15 (0.15, 0.15, 0.15) | 0.80 |
| T3b 180 deg (uniform PV+) | spike raw beta | - | 0.95 (edge) (min 0.05, 0.19 of max) | +0.50 | 0.95, 0.95, 0.95 | 1.68 | 5.25 | 0.90 (0.90, 0.90, 0.90) | 0.99 |
| T3b 180 deg (uniform PV+) | monopolar LFP beta | mid | 0.70 (interior) | +0.25 | 0.70, 0.70, 0.70 | 3.33 | 26.50 | 0.70 (0.70, 0.70, 0.70) | 1.00 |
| T3b 180 deg (uniform PV+) | bipolar LFP beta | mid | 0.95 (edge) | +0.50 | 0.95, 0.95, 0.95 | 3.90 | 10.73 | 0.65 (0.65, 0.65, 0.65) | 0.46 |
| T3b 180 deg (uniform PV+) | monopolar LFP beta | above | 0.80 (interior) | +0.35 | 0.80, 0.80, 0.70 | 2.81 | 66.83 | 0.80 (0.80, 0.80, 0.70) | 1.00 |
| T3b 180 deg (uniform PV+) | bipolar LFP beta | above | 0.95 (edge) | +0.50 | 0.95, 0.95, 0.95 | 3.34 | 14.53 | 0.55 (0.55, 0.55, 0.55) | 0.48 |

## Bipolar maximum: end pairs or interior (PD - healthy)

"ventral end" / "dorsal end" / "both ends" = that end pair (those end pairs) exceed every interior pair; "interior" = no end pair does. Interior pairs = 0.15 ... 0.85.

| condition | row | mean profile | per seed | end pair / interior max (ventral, dorsal) | interior max (mean; seeds) |
|---|---|---|---|---|---|
| S2-LFP (Pvalb, T1) | mid | dorsal end | interior, dorsal end, dorsal end | 0.79, 1.10 | 0.15; 0.15, 0.15, 0.15 |
| S2-LFP (Pvalb, T1) | above | dorsal end | interior, dorsal end, dorsal end | 0.85, 1.09 | 0.15; 0.15, 0.15, 0.15 |
| T3b 180 deg (Pvalb) | mid | dorsal end | dorsal end, dorsal end, dorsal end | 0.20, 2.96 | 0.65; 0.65, 0.65, 0.55 |
| T3b 180 deg (Pvalb) | above | dorsal end | dorsal end, dorsal end, dorsal end | 0.11, 2.02 | 0.85; 0.85, 0.55, 0.85 |
| T3b 0 deg control (Pvalb) | mid | dorsal end | dorsal end, dorsal end, dorsal end | 0.34, 2.19 | 0.65; 0.85, 0.65, 0.65 |
| T3b 0 deg control (Pvalb) | above | dorsal end | dorsal end, dorsal end, dorsal end | 0.20, 1.62 | 0.55; 0.55, 0.55, 0.55 |
| S3-LFP (uniform PV+, T1) | mid | both ends | both ends, both ends, both ends | 2.16, 1.68 | 0.25; 0.25, 0.85, 0.25 |
| S3-LFP (uniform PV+, T1) | above | both ends | both ends, both ends, both ends | 1.12, 1.25 | 0.15; 0.15, 0.15, 0.15 |
| T3b 180 deg (uniform PV+) | mid | dorsal end | dorsal end, dorsal end, dorsal end | 0.20, 2.16 | 0.65; 0.65, 0.65, 0.65 |
| T3b 180 deg (uniform PV+) | above | dorsal end | dorsal end, dorsal end, dorsal end | 0.14, 2.10 | 0.55; 0.55, 0.55, 0.55 |

## Bipolar profile over interior pairs only (PD - healthy, mean over seeds, each row / its own interior max)

| condition | row | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 | 0.75 | 0.85 |
|---|---|---|---|---|---|---|---|---|---|
| S2-LFP (Pvalb, T1) | mid | 1.00 | 0.32 | 0.20 | 0.15 | 0.23 | 0.07 | 0.20 | 0.39 |
| S2-LFP (Pvalb, T1) | above | 1.00 | 0.46 | 0.07 | 0.03 | 0.05 | 0.05 | 0.10 | 0.68 |
| T3b 180 deg (Pvalb) | mid | 0.29 | 0.12 | 0.29 | 0.61 | 0.95 | 1.00 | 0.07 | 1.00 |
| T3b 180 deg (Pvalb) | above | 0.17 | 0.17 | 0.39 | 0.71 | 0.98 | 0.79 | 0.03 | 1.00 |
| T3b 0 deg control (Pvalb) | mid | 0.36 | 0.15 | 0.50 | 0.53 | 0.86 | 1.00 | 0.06 | 0.94 |
| T3b 0 deg control (Pvalb) | above | 0.20 | 0.14 | 0.39 | 0.74 | 1.00 | 0.83 | 0.05 | 0.83 |
| S3-LFP (uniform PV+, T1) | mid | 0.48 | 1.00 | 0.15 | 0.23 | 0.30 | 0.63 | 0.63 | 0.75 |
| S3-LFP (uniform PV+, T1) | above | 1.00 | 0.44 | 0.10 | 0.05 | 0.06 | 0.06 | 0.11 | 0.72 |
| T3b 180 deg (uniform PV+) | mid | 0.06 | 0.16 | 0.21 | 0.37 | 0.60 | 1.00 | 0.18 | 0.60 |
| T3b 180 deg (uniform PV+) | above | 0.16 | 0.17 | 0.39 | 0.73 | 1.00 | 0.68 | 0.03 | 0.89 |

## Cancelled fraction per pair, 1 - P_bip / (P_k + P_k+1), PD, mean over seeds (edge pairs in italics)

| condition | row | 0.05 | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 | 0.75 | 0.85 | 0.95 | mean | interior mean | bip/mono |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S2-LFP (Pvalb, T1) | mid | *0.28* | 0.75 | 0.92 | 0.94 | 0.95 | 0.94 | 0.96 | 0.95 | 0.91 | *0.49* | 0.81 | 0.92 | 0.22 |
| S2-LFP (Pvalb, T1) | above | *0.35* | 0.81 | 0.95 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.95 | *0.82* | 0.88 | 0.96 | 0.09 |
| T3b 180 deg (Pvalb) | mid | *0.21* | 0.71 | 0.91 | 0.88 | 0.86 | 0.90 | 0.94 | 0.99 | 0.94 | *0.53* | 0.79 | 0.89 | 0.20 |
| T3b 180 deg (Pvalb) | above | *0.40* | 0.75 | 0.89 | 0.87 | 0.88 | 0.92 | 0.96 | 1.00 | 0.96 | *0.80* | 0.84 | 0.90 | 0.13 |
| T3b 0 deg control (Pvalb) | mid | *0.37* | 0.79 | 0.92 | 0.82 | 0.83 | 0.86 | 0.92 | 0.99 | 0.93 | *0.53* | 0.80 | 0.88 | 0.24 |
| T3b 0 deg control (Pvalb) | above | *0.66* | 0.88 | 0.94 | 0.87 | 0.83 | 0.88 | 0.95 | 1.00 | 0.95 | *0.78* | 0.87 | 0.91 | 0.16 |
| S3-LFP (uniform PV+, T1) | mid | *0.31* | 0.90 | 0.90 | 0.96 | 0.95 | 0.95 | 0.94 | 0.94 | 0.90 | *0.52* | 0.83 | 0.93 | 0.21 |
| S3-LFP (uniform PV+, T1) | above | *0.41* | 0.85 | 0.96 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.95 | *0.82* | 0.89 | 0.96 | 0.08 |
| T3b 180 deg (uniform PV+) | mid | *0.28* | 0.88 | 0.86 | 0.88 | 0.89 | 0.91 | 0.93 | 0.99 | 0.95 | *0.51* | 0.81 | 0.91 | 0.20 |
| T3b 180 deg (uniform PV+) | above | *0.37* | 0.80 | 0.90 | 0.88 | 0.89 | 0.93 | 0.97 | 1.00 | 0.96 | *0.80* | 0.85 | 0.92 | 0.12 |

## Every run

| run | row | bipolar max | where | interior max | cancellation per pair (0.05 ... 0.95) |
|---|---|---|---|---|---|
| N600_pvalb_T1_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | mid | 0.15 | interior | 0.15 | 0.24 0.72 0.91 0.94 0.96 0.94 0.96 0.94 0.88 0.49 |
| N600_pvalb_T1_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | mid | 0.95 | dorsal end | 0.15 | 0.31 0.77 0.93 0.94 0.93 0.96 0.96 0.96 0.92 0.49 |
| N600_pvalb_T1_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | mid | 0.95 | dorsal end | 0.15 | 0.27 0.77 0.93 0.95 0.95 0.93 0.96 0.95 0.93 0.50 |
| N600_pvalb_T1_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | above | 0.15 | interior | 0.15 | 0.27 0.78 0.95 0.99 0.99 0.99 0.99 0.99 0.94 0.82 |
| N600_pvalb_T1_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | above | 0.95 | dorsal end | 0.15 | 0.39 0.82 0.96 0.99 0.99 0.99 0.99 0.99 0.95 0.81 |
| N600_pvalb_T1_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | above | 0.95 | dorsal end | 0.15 | 0.39 0.82 0.95 0.99 0.99 0.99 0.99 0.99 0.95 0.81 |
| N600_pvalb_T3b_p180_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | mid | 0.95 | dorsal end | 0.65 | 0.20 0.72 0.89 0.87 0.87 0.91 0.94 1.00 0.94 0.52 |
| N600_pvalb_T3b_p180_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | mid | 0.95 | dorsal end | 0.65 | 0.26 0.70 0.92 0.88 0.83 0.90 0.94 0.99 0.94 0.54 |
| N600_pvalb_T3b_p180_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | mid | 0.95 | dorsal end | 0.55 | 0.16 0.73 0.92 0.88 0.87 0.89 0.96 0.99 0.94 0.51 |
| N600_pvalb_T3b_p180_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | above | 0.95 | dorsal end | 0.85 | 0.48 0.76 0.89 0.86 0.88 0.92 0.96 1.00 0.95 0.80 |
| N600_pvalb_T3b_p180_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | above | 0.95 | dorsal end | 0.55 | 0.47 0.76 0.89 0.86 0.87 0.92 0.96 1.00 0.96 0.80 |
| N600_pvalb_T3b_p180_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | above | 0.95 | dorsal end | 0.85 | 0.26 0.73 0.89 0.87 0.88 0.92 0.97 1.00 0.95 0.79 |
| N600_pvalb_T3b_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | mid | 0.95 | dorsal end | 0.85 | 0.38 0.80 0.91 0.81 0.82 0.85 0.93 0.99 0.93 0.56 |
| N600_pvalb_T3b_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | mid | 0.95 | dorsal end | 0.65 | 0.39 0.77 0.92 0.84 0.83 0.87 0.92 0.99 0.92 0.52 |
| N600_pvalb_T3b_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | mid | 0.95 | dorsal end | 0.65 | 0.33 0.81 0.92 0.81 0.84 0.87 0.91 0.99 0.94 0.50 |
| N600_pvalb_T3b_lfp_s1 (healthy N600_pvalb_T1_lfp_s1) | above | 0.95 | dorsal end | 0.55 | 0.67 0.88 0.95 0.88 0.83 0.88 0.95 1.00 0.95 0.79 |
| N600_pvalb_T3b_lfp_s2 (healthy N600_pvalb_T1_lfp_s2) | above | 0.95 | dorsal end | 0.55 | 0.65 0.86 0.94 0.89 0.84 0.88 0.95 1.00 0.95 0.78 |
| N600_pvalb_T3b_lfp_s3 (healthy N600_pvalb_T1_lfp_s3) | above | 0.95 | dorsal end | 0.55 | 0.67 0.89 0.94 0.86 0.83 0.88 0.95 1.00 0.95 0.77 |
| N600_uniform_T1_lfp_s1 (healthy N600_uniform_T1_lfp_s1) | mid | 0.05 | both ends | 0.25 | 0.27 0.89 0.90 0.96 0.95 0.96 0.93 0.93 0.91 0.51 |
| N600_uniform_T1_lfp_s2 (healthy N600_uniform_T1_lfp_s2) | mid | 0.05 | both ends | 0.85 | 0.38 0.89 0.91 0.96 0.96 0.95 0.95 0.95 0.89 0.52 |
| N600_uniform_T1_lfp_s3 (healthy N600_uniform_T1_lfp_s3) | mid | 0.05 | both ends | 0.25 | 0.29 0.93 0.88 0.95 0.95 0.94 0.94 0.93 0.90 0.53 |
| N600_uniform_T1_lfp_s1 (healthy N600_uniform_T1_lfp_s1) | above | 0.95 | both ends | 0.15 | 0.36 0.84 0.95 0.99 0.99 0.99 0.99 0.99 0.95 0.82 |
| N600_uniform_T1_lfp_s2 (healthy N600_uniform_T1_lfp_s2) | above | 0.95 | both ends | 0.15 | 0.47 0.85 0.97 0.99 0.99 0.99 0.99 0.99 0.95 0.82 |
| N600_uniform_T1_lfp_s3 (healthy N600_uniform_T1_lfp_s3) | above | 0.95 | both ends | 0.15 | 0.41 0.85 0.97 0.99 0.99 0.99 0.99 0.99 0.95 0.82 |
| N600_uniform_T3b_p180_lfp_s1 (healthy N600_uniform_T1_lfp_s1) | mid | 0.95 | dorsal end | 0.65 | 0.21 0.90 0.86 0.86 0.90 0.91 0.93 0.99 0.95 0.50 |
| N600_uniform_T3b_p180_lfp_s2 (healthy N600_uniform_T1_lfp_s2) | mid | 0.95 | dorsal end | 0.65 | 0.38 0.83 0.88 0.88 0.89 0.91 0.92 0.99 0.95 0.53 |
| N600_uniform_T3b_p180_lfp_s3 (healthy N600_uniform_T1_lfp_s3) | mid | 0.95 | dorsal end | 0.65 | 0.24 0.90 0.84 0.91 0.90 0.91 0.93 0.98 0.94 0.51 |
| N600_uniform_T3b_p180_lfp_s1 (healthy N600_uniform_T1_lfp_s1) | above | 0.95 | dorsal end | 0.55 | 0.35 0.79 0.90 0.87 0.90 0.93 0.97 1.00 0.96 0.80 |
| N600_uniform_T3b_p180_lfp_s2 (healthy N600_uniform_T1_lfp_s2) | above | 0.95 | dorsal end | 0.55 | 0.52 0.82 0.90 0.87 0.89 0.92 0.97 1.00 0.96 0.81 |
| N600_uniform_T3b_p180_lfp_s3 (healthy N600_uniform_T1_lfp_s3) | above | 0.95 | dorsal end | 0.55 | 0.24 0.77 0.89 0.90 0.90 0.93 0.97 1.00 0.96 0.80 |
