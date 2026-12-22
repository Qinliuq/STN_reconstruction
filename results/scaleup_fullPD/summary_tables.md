# Scale-up, full PD state: tables (analyze_scaleup_fullPD.py)

## Healthy reproduction check (1206)

| seed | keys_compared | keys_different | different | rate_old | rate_new | status |
|---|---|---|---|---|---|---|
| 1 | 33 | 0 |  | 12.57 | 12.57 | identical |
| 2 | 33 | 0 |  | 12.65 | 12.65 | identical |
| 3 | 33 | 0 |  | 12.47 | 12.47 | identical |

## 1206 runs with a silent cell or a cell < 1 Hz

none

## Full PD vs healthy across N (seeds up; healthy -> PD, seed means)

| readout | reduced expected | N = 58 | N = 603 | N = 1206 |
|---|---|---|---|---|
| rate (Hz) | up | 5/5 up (13.1 -> 20.9) | 3/3 up (12.6 -> 21.1) | 1/1 up (12.6 -> 20.7) |
| normalised beta | up | 5/5 up (0.0202 -> 0.117) | 3/3 up (0.00364 -> 0.116) | 1/1 up (0.000862 -> 0.123) |
| synchrony | up | 5/5 up (0.0109 -> 0.047) | 3/3 up (0.00146 -> 0.0458) | 1/1 up (0.000699 -> 0.0451) |
| CV | down | 5/5 up (0.786 -> 1.08) | 3/3 up (0.783 -> 1.08) | 1/1 up (0.783 -> 1.07) |
| burst fraction | up | 5/5 up (0.0541 -> 0.371) | 3/3 up (0.0558 -> 0.38) | 1/1 up (0.0614 -> 0.371) |
| burst rate (/s/cell) | n/a | 5/5 up (0.214 -> 2.37) | 3/3 up (0.214 -> 2.44) | 1/1 up (0.235 -> 2.35) |
| beta fraction | up | 5/5 up (0.229 -> 0.705) | 3/3 up (0.275 -> 0.902) | 1/1 up (0.219 -> 0.946) |
| PPC | n/a | 5/5 up (-0.00144 -> 0.121) | 3/3 up (-0.000667 -> 0.118) | 1/1 up (-0.00195 -> 0.112) |

