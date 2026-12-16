# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set mid, mie:5, mu_s 10 /mm, N = 32)

Slab 2000 um, w = 31.5 um, 27 wavenumbers to 0.081 /um, 15 lags to 3.48e-04 s, 4 directions of k, Krylov spaces to 48 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 1.0e-05, median 3.4e-06; vectors: 10..20, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 900 | 0.0066 (0.0004) | 3.5e-04 | -0.29 / -0.34 / -0.44 / -0.72 / +nan | 0.05 | 0.119 |
| 1100 | 0.0048 (0.0005) | 3.5e-04 | -0.14 / -0.16 / -0.21 / -0.34 / -1.54 | 0.07 | 0.047 |
| 1300 | 0.0026 (0.0009) | 3.5e-04 | -0.15 / -0.18 / -0.24 / -0.33 / -0.66 | 0.07 | 0.030 |
| 1500 | 0.0044 (0.0004) | 3.5e-04 | -0.07 / -0.10 / -0.15 / -0.25 / -0.48 | 0.06 | 0.019 |
| 1700 | 0.0013 (0.0009) | 3.5e-04 | +0.06 / +0.06 / +0.05 / +0.01 / -0.14 | 0.07 | 0.012 |
| 1900 | 0.0020 (0.0009) | 3.5e-04 | -0.06 / -0.06 / -0.05 / -0.05 / -0.16 | 0.07 | 0.003 |
| 2100 | 0.0022 (0.0009) | 3.5e-04 | +0.08 / +0.09 / +0.11 / +0.13 / +0.08 | 0.17 | 0.000 |
| 2300 | 0.0531 (0.0013) | 3.5e-04 | -0.09 / -0.11 / -0.14 / -0.20 / -0.23 | 0.21 | 0.055 |

