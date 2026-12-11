# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set mid, mie:5, mu_s 10 /mm, N = 32)

Slab 2000 um, w = 31.5 um, 27 wavenumbers to 0.081 /um, 15 lags to 3.48e-04 s, 2 directions of k, Krylov spaces to 36 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 1.0e-05, median 3.3e-06; vectors: 10..20, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 900 | 0.0079 (0.0004) | 3.5e-04 | -0.29 / -0.34 / -0.44 / -0.74 / +nan | 0.05 | 0.117 |
| 1100 | 0.0060 (0.0005) | 3.5e-04 | -0.14 / -0.16 / -0.21 / -0.34 / -1.81 | 0.07 | 0.046 |
| 1300 | 0.0038 (0.0009) | 3.5e-04 | -0.15 / -0.18 / -0.24 / -0.33 / -0.69 | 0.07 | 0.029 |
| 1500 | 0.0059 (0.0004) | 3.5e-04 | -0.07 / -0.10 / -0.16 / -0.25 / -0.50 | 0.06 | 0.018 |
| 1700 | 0.0025 (0.0009) | 3.5e-04 | +0.06 / +0.06 / +0.05 / +0.01 / -0.16 | 0.07 | 0.011 |
| 1900 | 0.0006 (0.0007) | 2.4e-04 | -0.06 / -0.06 / -0.05 / -0.05 / -0.16 | 0.07 | 0.005 |
| 2100 | 0.0029 (0.0009) | 3.5e-04 | +0.08 / +0.09 / +0.11 / +0.13 / +0.08 | 0.17 | 0.005 |
| 2300 | 0.0448 (0.0013) | 3.5e-04 | -0.09 / -0.11 / -0.14 / -0.20 / -0.24 | 0.21 | 0.046 |

