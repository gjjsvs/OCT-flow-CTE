# Inversions: plain EHF vs model C

Error v_est - v_true in % of v_max, median (rms) per depth band; chi2/n of the fit (true profile in brackets: same data, the model evaluated at the true profile).

| case | model | chi2/n (true) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm |
|---|---|---|---|---|---|---|
| matched | plain EHF | 29.13 (203.12) | -3.4 (5.0) | -18.2 (17.5) | -13.6 (14.0) | +30.6 (36.9) |
| matched | model C, theta_c 20 deg, gates to 3 mm | 3.34 (5.09) | +0.2 (0.3) | +2.1 (2.8) | -10.5 (11.8) | +38.8 (46.8) |
| matched | model C, theta_c 20 deg (generic start), gates to 3 mm | 3.24 (5.09) | +0.3 (0.5) | +1.1 (2.6) | -10.9 (13.6) | +32.1 (50.3) |
| static | plain EHF | 31.33 (576.93) | -56.2 (54.3) | -68.5 (67.1) | -63.6 (62.0) | -36.1 (31.4) |
| static | model C, theta_c 20 deg, gates to 3 mm | 19.57 (7.22) | -35.3 (35.1) | -35.6 (35.4) | -41.7 (38.7) | -20.1 (20.9) |
| static | model C, theta_c 20 deg (generic start), gates to 3 mm | 6.79 (7.22) | +0.0 (0.7) | -1.2 (2.2) | -10.1 (11.4) | +2.3 (15.8) |
| skew | plain EHF | 55.16 (363.36) | -6.7 (7.4) | -11.2 (9.9) | +22.0 (22.4) | +44.8 (52.9) |
| skew | model C, theta_c 20 deg, gates to 3 mm | 3.54 (6.58) | +0.4 (0.7) | +3.6 (5.4) | +22.8 (24.0) | +30.0 (29.6) |
| skew | model C, theta_c 20 deg (generic start), gates to 3 mm | 3.11 (6.58) | +0.3 (0.8) | +2.0 (4.9) | +27.9 (40.3) | +46.3 (46.3) |
