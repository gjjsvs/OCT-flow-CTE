# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set mid, mie:5, mu_s 10 /mm, N = 32)

Slab 2000 um, w = 31.5 um, 27 wavenumbers to 0.081 /um, 15 lags to 3.48e-04 s, 2 directions of k, Krylov spaces to 48 vectors (tol 1e-08).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 1.0e-08, median 2.6e-09; vectors: 16..30, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 900 | 0.0068 (0.0004) | 3.5e-04 | -0.29 / -0.34 / -0.44 / -0.74 / +nan | 0.05 | 0.118 |
| 1100 | 0.0043 (0.0005) | 3.5e-04 | -0.14 / -0.16 / -0.21 / -0.34 / -1.48 | 0.07 | 0.048 |
| 1300 | 0.0027 (0.0009) | 3.5e-04 | -0.15 / -0.18 / -0.24 / -0.33 / -0.69 | 0.07 | 0.030 |
| 1500 | 0.0018 (0.0003) | 1.7e-04 | -0.07 / -0.10 / -0.16 / -0.25 / -0.49 | 0.06 | 0.022 |
| 1700 | 0.0006 (0.0008) | 2.4e-04 | +0.06 / +0.06 / +0.05 / +0.01 / -0.15 | 0.07 | 0.013 |
| 1900 | 0.0006 (0.0007) | 2.4e-04 | -0.06 / -0.06 / -0.05 / -0.05 / -0.16 | 0.07 | 0.005 |
| 2100 | 0.0009 (0.0013) | 1.7e-04 | +0.08 / +0.09 / +0.11 / +0.13 / +0.08 | 0.17 | 0.002 |
| 2300 | 0.0015 (0.0016) | 1.7e-04 | -0.09 / -0.11 / -0.14 / -0.20 / -0.29 | 0.21 | 0.002 |

