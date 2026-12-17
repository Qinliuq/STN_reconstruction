# LFP proxy in the full PD state vs the reduced state (results/sweetspot_fullPD/analyze_fullPD.py)

Same analysis as results/sweetspot/lfp_analysis.py and lfp_placement.py (their unmodified outputs for both states are in detail/). LFP PROXY: NetPyNE line-source LFP of a 2-D model; beta 15-30 Hz; contacts at 0.1; bipolar = adjacent difference at the midpoint; PD - healthy uses the healthy T1 run of the same placement, contacts and seed. Edge pairs = 0.05 and 0.95.

## Main conditions (placement 1, core contacts)

| condition | row | monopolar max: reduced | full PD (seeds) | bipolar max: reduced | full PD (seeds) | bipolar max where: reduced (seeds) | full PD (seeds) | dorsal end / interior max: reduced | full PD | interior max: reduced | full PD | cancellation (interior): reduced | full PD |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|

## Absolute size (PD - healthy, seed mean, uV^2): maximum of each profile

| condition | row | monopolar: reduced | full PD | bipolar: reduced | full PD |
|---|---|---|---|---|---|

## Placements and the shell (placement 2, extended contacts -0.2 ... 1.2)

| condition | state | seeds | row | spike PD - healthy max | monopolar max (core) | bipolar where (core; seeds) | dorsal end / interior (core) | extended: bipolar max by seed | pair 0.95 / inner max | pair 0.05 / inner max |
|---|---|---|---|---|---|---|---|---|---|---|
| F-P placement 2 | reduced | 3 | mid | 0.95 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 1.48 | 0.95, 0.95, 0.95 | 1.48 | 0.06 |
| F-P placement 2 | reduced | 3 | above | 0.95 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 1.99 | 0.95, 0.95, 0.95 | 1.99 | 0.15 |
| F-P placement 3 | reduced | 3 | mid | 0.90 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 1.57 | 0.95, 0.95, 0.95 | 1.57 | 0.22 |
| F-P placement 3 | reduced | 3 | above | 0.90 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 2.16 | 0.95, 0.95, 0.95 | 2.16 | 0.13 |
| F-P placement 2 + shell | reduced | 3 | mid | 0.95 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 1.67 | 0.95, 0.95, 0.95 | 1.67 | 0.06 |
| F-P placement 2 + shell | reduced | 3 | above | 0.95 | 0.80 | dorsal end (dorsal end, dorsal end, dorsal end) | 2.01 | 0.95, 0.95, 0.95 | 2.01 | 0.14 |
|  | reduced shell cells | | | PD 10.1 Hz, healthy 9.2 Hz | | | | | | |
