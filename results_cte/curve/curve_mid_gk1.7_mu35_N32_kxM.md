# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set mid, gk:1.7, mu_s 35 /mm, N = 32)

Slab 2000 um, w = 31.5 um, 42 wavenumbers to 0.081 /um, 15 lags to 3.48e-04 s, 2 directions of k, Krylov spaces to 36 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 1.0e-05, median 2.8e-06; vectors: 8..18, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 900 | 0.0037 (0.0015) | 1.7e-04 | +0.32 / +0.33 / +0.37 / +0.45 / +nan | 0.13 | -0.011 |
| 1100 | 0.0025 (0.0014) | 1.2e-04 | +0.32 / +0.33 / +0.33 / +0.32 / +nan | 0.17 | -0.000 |
| 1300 | 0.0015 (0.0015) | 1.2e-04 | +0.20 / +0.20 / +0.19 / +0.19 / +nan | 0.18 | 0.001 |
| 1500 | 0.0042 (0.0023) | 3.5e-04 | +0.25 / +0.25 / +0.26 / +0.25 / +nan | 0.27 | -0.003 |
| 1700 | 0.0138 (0.0025) | 3.5e-04 | +0.11 / +0.09 / +0.06 / +0.01 / +nan | 0.22 | 0.012 |
| 1900 | 0.0092 (0.0021) | 3.5e-04 | +0.06 / +0.09 / +0.14 / +0.26 / +nan | 0.29 | 0.004 |
| 2100 | 0.0034 (0.0023) | 3.5e-04 | +0.14 / +0.16 / +0.19 / +0.26 / +nan | 0.17 | 0.005 |
| 2300 | 0.0301 (0.0016) | 3.5e-04 | -0.26 / -0.26 / -0.27 / -0.26 / +nan | 0.33 | 0.036 |

