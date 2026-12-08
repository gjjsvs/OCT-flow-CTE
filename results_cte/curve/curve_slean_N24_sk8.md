# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set slean, N = 24)

Slab 900 um, w = 31.5 um, k to 0.161 /um, 17 lags to 7.26e-04 s, 2 directions of k, Krylov spaces to 48 vectors (tol 1e-08).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## skewexp, matched backdrop

Residual of the Krylov solution: largest 2.2e-06, median 1.9e-13; vectors: 34..48, 5.1 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 100 | 0.0238 (0.0003) | 7.3e-04 | +3.07 / +4.42 / +nan / +nan / +nan | 0.07 | 0.581 |
| 150 | 0.0106 (0.0003) | 7.3e-04 | -0.83 / -1.03 / -1.47 / +nan / +nan | 0.06 | 0.343 |
| 200 | 0.0207 (0.0003) | 7.3e-04 | -1.00 / -1.27 / -1.87 / -3.41 / +nan | 0.05 | 0.204 |
| 250 | 0.0207 (0.0002) | 7.3e-04 | -0.74 / -0.88 / -1.24 / -2.64 / +nan | 0.04 | 0.123 |
| 300 | 0.0167 (0.0002) | 7.3e-04 | -0.53 / -0.65 / -0.95 / -2.15 / -5.61 | 0.04 | 0.077 |
| 350 | 0.0122 (0.0003) | 5.0e-04 | -0.43 / -0.51 / -0.68 / -1.45 / -4.55 | 0.04 | 0.052 |
| 400 | 0.0104 (0.0004) | 5.0e-04 | -0.35 / -0.38 / -0.47 / -0.92 / -3.77 | 0.05 | 0.037 |
| 450 | 0.0083 (0.0003) | 5.0e-04 | -0.32 / -0.32 / -0.36 / -0.70 / -3.06 | 0.06 | 0.030 |
| 500 | 0.0065 (0.0003) | 5.0e-04 | -0.33 / -0.38 / -0.46 / -0.74 / -2.19 | 0.05 | 0.026 |
| 550 | 0.0052 (0.0004) | 5.0e-04 | -0.40 / -0.44 / -0.49 / -0.71 / -1.83 | 0.09 | 0.024 |
| 600 | 0.0044 (0.0005) | 5.0e-04 | -0.23 / -0.27 / -0.36 / -0.66 / -1.62 | 0.07 | 0.023 |
| 650 | 0.0037 (0.0005) | 2.4e-04 | -0.57 / -0.62 / -0.66 / -0.76 / -1.28 | 0.08 | 0.022 |
| 700 | 0.0029 (0.0006) | 1.7e-04 | -0.63 / -0.60 / -0.53 / -0.50 / -0.90 | 0.12 | 0.021 |
| 750 | 0.0021 (0.0005) | 7.3e-04 | -0.20 / -0.18 / -0.18 / -0.27 / -0.70 | 0.11 | 0.018 |

