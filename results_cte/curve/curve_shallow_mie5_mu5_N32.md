# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set shallow, mie:5, mu_s 5 /mm, N = 32)

Slab 900 um, w = 31.5 um, 30 wavenumbers to 0.161 /um, 21 lags to 3.17e-03 s, 2 directions of k, Krylov spaces to 36 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 4.9e-01, median 3.1e-01; vectors: 36..36, 100.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 100 | 0.0123 (0.0006) | 3.2e-03 | +1.07 / +4.34 / +nan / +nan / +nan | 0.30 | 0.675 |
| 150 | 0.0319 (0.0006) | 3.2e-03 | +0.42 / +3.31 / +nan / +nan / +nan | 0.25 | 0.544 |
| 200 | 0.0366 (0.0007) | 3.2e-03 | +0.07 / +0.18 / +8.17 / +nan / +nan | 0.23 | 0.444 |
| 250 | 0.0315 (0.0006) | 3.2e-03 | -0.27 / -0.87 / +1.50 / +nan / +nan | 0.18 | 0.366 |
| 300 | 0.0283 (0.0004) | 3.2e-03 | -0.52 / -1.58 / -1.19 / +nan / +nan | 0.16 | 0.311 |
| 350 | 0.0350 (0.0004) | 3.2e-03 | -0.79 / -2.18 / -2.52 / +10.32 / +nan | 0.13 | 0.280 |
| 400 | 0.0457 (0.0005) | 3.2e-03 | -0.86 / -2.58 / -2.56 / +12.10 / +nan | 0.11 | 0.261 |
| 450 | 0.0786 (0.0004) | 3.2e-03 | -0.98 / -2.89 / -2.98 / +25.00 / +nan | 0.12 | 0.270 |
| 500 | 0.1838 (0.0003) | 3.2e-03 | -1.10 / -3.13 / -2.82 / +nan / +nan | 0.15 | 0.356 |
| 550 | 0.2983 (0.0003) | 3.2e-03 | -1.01 / -2.98 / -5.74 / +nan / +nan | 0.15 | 0.455 |
| 600 | 0.3398 (0.0005) | 3.2e-03 | -1.00 / -2.55 / -6.29 / +nan / +nan | 0.15 | 0.483 |
| 650 | 0.1947 (0.0004) | 2.2e-03 | -1.03 / -2.50 / -7.76 / -22.47 / -52.37 | 0.14 | -0.055 |
| 700 | 0.6030 (0.0005) | 2.2e-03 | -0.81 / -1.95 / -7.42 / +nan / +nan | 0.17 | -0.429 |
| 750 | 0.6848 (0.0005) | 2.2e-03 | -0.71 / -1.37 / -6.34 / +nan / +nan | 0.13 | -0.457 |

