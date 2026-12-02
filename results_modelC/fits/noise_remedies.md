# Chain-noise remedies for model C: band errors and fitted rate / signal

Gates to 3 mm, theta_c 20, plain-EHF start, 3 outer iterations. Error v_est - v_true in % of v_max, median (rms). chi2/n with the data noise only (the objective of the unweighted fits; true profile with the separate run in brackets). Rate and signal: fitted model / data, band means (geometric for the rate) over gates 0-1 / 1-2 / 2-3 mm.


## exact-model test (synthetic data)

| variant | chi2/n data noise (true) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | rate 0-1 / 1-2 / 2-3 mm | signal 0-1 / 1-2 / 2-3 mm (v-independent) |
|---|---|---|---|---|---|---|---|
| 2^22 as run | 3.17 (3.73) | -0.0 (0.1) | +0.4 (6.8) | -29.5 (30.8) | -10.1 (11.0) | 0.995 / 1.005 / 1.014 | 1.052 / 1.024 / 0.956 |
| 2^24 library | dropped by Gijs (2 Dec) | | | | | | |
| 2^22 smoothed | 1.03 (0.98) | -0.0 (0.1) | +0.5 (10.0) | -24.7 (30.1) | +1.2 (4.8) | 0.996 / 1.005 / 1.004 | 1.052 / 1.024 / 0.956 |
| 2^22 model-noise weights | 3.15 (3.73) | -0.0 (0.0) | +0.7 (7.3) | -32.4 (32.6) | -10.0 (10.9) | 0.997 / 1.005 / 1.014 | 1.052 / 1.024 / 0.956 |
| 2^24 smoothed | 0.96 (0.98) | -0.0 (0.1) | +1.0 (5.5) | -29.9 (29.4) | -7.3 (13.4) | 0.999 / 1.000 / 1.002 | 1.052 / 1.024 / 0.956 |

## MC data

| variant | chi2/n data noise (true) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | rate 0-1 / 1-2 / 2-3 mm | signal 0-1 / 1-2 / 2-3 mm (v-independent) |
|---|---|---|---|---|---|---|---|
| 2^22 as run | 3.34 (5.09) | +0.2 (0.3) | +2.1 (2.8) | -10.5 (11.8) | +38.8 (46.8) | 0.993 / 0.997 / 1.000 | 1.052 / 1.024 / 0.956 |
| 2^24 library | dropped by Gijs (2 Dec) | | | | | | |
| 2^22 smoothed | 1.54 (3.52) | +0.3 (0.6) | +1.8 (2.9) | -13.6 (13.8) | +28.9 (49.0) | 0.993 / 1.002 / 1.000 | 1.052 / 1.024 / 0.956 |
| 2^22 model-noise weights | 3.28 (5.09) | +0.3 (0.5) | +2.2 (3.1) | -12.3 (12.6) | +44.9 (59.0) | 0.995 / 0.992 / 0.994 | 1.052 / 1.024 / 0.956 |
| 2^24 smoothed | 1.63 (3.52) | +0.3 (0.5) | +2.1 (3.8) | -20.9 (20.3) | +14.2 (16.0) | 0.993 / 0.997 / 1.005 | 1.052 / 1.024 / 0.956 |
