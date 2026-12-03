# Seed ensemble of the smoothed model-C fits (seed_ensemble.py)

Each seed: its own 2^22-chain library and 2^25-chain control-variate runs; data, start and settings as the seed-2 fits (gates to 3 mm, wide part smoothed over gates, w1 = 200 um from 1 mm, 3 outer iterations). Errors: median (rms) of v_est - v_true per band, % of v_max.


## exact-model test (synthetic data, seed 3)

| seed | chi2/n | true profile chi2/n | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm |
|---|---|---|---|---|---|---|
| 2 | 1.03 | 0.98 | -0.0 (0.1) | +0.5 (10.0) | -24.7 (30.1) | +1.2 (4.8) |
| 4 | 0.92 | 0.89 | +0.0 (0.2) | +0.3 (6.2) | -28.1 (28.0) | +19.1 (19.0) |
| 5 | 1.34 | 1.14 | -0.0 (0.1) | +0.2 (7.9) | -32.5 (31.5) | +27.2 (33.9) |
| 6 | 0.88 | 0.99 | +0.0 (0.1) | +0.1 (12.3) | -23.5 (31.0) | -6.0 (5.8) |
| 7 | 1.01 | 0.99 | -0.1 (0.4) | -0.5 (5.0) | +0.6 (20.8) | +38.5 (38.0) |

Across 5 seeds: band medians mean -0.0 / +0.1 / -21.6 / +16.0, standard deviation 0.0 / 0.4 / 12.9 / 18.3 % of v_max; rms over the band of the seed-to-seed standard deviation of v_est(z): 0.2 / 3.6 / 13.7 / 21.5 %; ensemble-mean profile: -0.0 (0.1), +0.3 (8.1), -20.0 (25.8), +14.6 (15.3) %.

## gated-MC data

| seed | chi2/n | true profile chi2/n | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm |
|---|---|---|---|---|---|---|
| 2 | 1.54 | 3.52 | +0.3 (0.6) | +1.8 (2.9) | -13.6 (13.8) | +28.9 (49.0) |
| 4 | 1.96 | 3.97 | +0.2 (0.4) | +0.7 (3.9) | +2.4 (8.9) | +57.3 (61.6) |
| 5 | 2.17 | 4.68 | +0.2 (0.4) | +0.7 (1.5) | +3.2 (10.2) | +53.1 (53.5) |
| 6 | 1.36 | 3.85 | +0.3 (0.5) | +1.2 (1.7) | -10.0 (9.7) | +46.0 (49.7) |
| 7 | 1.43 | 4.14 | +0.2 (0.7) | +0.9 (2.2) | +2.2 (7.3) | +27.7 (36.2) |

Across 5 seeds: band medians mean +0.2 / +1.1 / -3.2 / +42.6, standard deviation 0.1 / 0.4 / 8.0 / 13.7 % of v_max; rms over the band of the seed-to-seed standard deviation of v_est(z): 0.2 / 2.0 / 9.5 / 15.0 %; ensemble-mean profile: +0.3 (0.5), +1.3 (1.9), -4.2 (5.6), +42.3 (48.9) %.
