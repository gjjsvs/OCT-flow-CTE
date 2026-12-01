# Inversions: plain EHF vs model C

Error v_est - v_true in % of v_max, median (rms) per depth band; chi2/n of the fit (true profile in brackets: same data, the model evaluated at the true profile).

| case | model | chi2/n (true) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm |
|---|---|---|---|---|---|---|
| blood | plain EHF | 29.13 (203.12) | -3.4 (5.0) | -18.2 (17.5) | -13.6 (14.0) | +30.6 (36.9) |
| blood | model C, theta_c 20 deg, gates to 2 mm | 2.01 (2.23) | +0.2 (0.6) | +1.5 (1.5) | -5.3 (12.1) | +50.9 (59.1) |
| blood | model C, theta_c 20 deg, gates to 3 mm | 3.34 (5.09) | +0.2 (0.3) | +2.1 (2.8) | -10.5 (11.8) | +38.8 (46.8) |
| blood | model C, theta_c 20 deg, gates to 6 mm | 7.13 (7.06) | +0.5 (0.8) | +0.4 (3.7) | -1.3 (3.7) | +46.9 (51.7) |
| synthetic | plain EHF | 28.35 (212.09) | -3.5 (5.2) | -17.0 (20.7) | -52.8 (54.7) | -12.3 (22.1) |
| synthetic | model C, theta_c 20 deg, gates to 3 mm | 3.17 (3.73) | -0.0 (0.1) | +0.4 (6.8) | -29.5 (30.8) | -10.1 (11.0) |
| synthetic | model C, theta_c 20 deg, gates to 6 mm | 10.87 (8.00) | +0.4 (0.9) | -0.1 (4.8) | -32.0 (33.9) | +8.1 (21.3) |
