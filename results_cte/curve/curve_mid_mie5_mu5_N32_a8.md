# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set mid, mie:5, mu_s 5 /mm, N = 32)

Slab 2000 um, w = 31.5 um, 27 wavenumbers to 0.081 /um, 17 lags to 7.26e-04 s, 8 directions of k, Krylov spaces to 48 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 5.0e-05, median 7.4e-06; vectors: 28..48, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 900 | 0.0018 (0.0003) | 3.5e-04 | -0.43 / -0.61 / -0.42 / +nan / +nan | 0.15 | 0.431 |
| 1100 | 0.0041 (0.0004) | 3.5e-04 | -0.58 / -0.85 / -1.16 / -1.08 / +nan | 0.12 | 0.288 |
| 1300 | 0.0066 (0.0004) | 3.5e-04 | -0.74 / -0.96 / -1.63 / -2.17 / +nan | 0.10 | 0.185 |
| 1500 | 0.0031 (0.0004) | 2.4e-04 | -0.40 / -0.50 / -0.61 / -0.75 / -0.72 | 0.08 | 0.098 |
| 1700 | 0.0026 (0.0002) | 7.3e-04 | -0.29 / -0.34 / -0.41 / -0.46 / -0.41 | 0.04 | 0.027 |
| 1900 | 0.0036 (0.0005) | 7.3e-04 | -0.16 / -0.15 / -0.14 / -0.11 / -0.03 | 0.05 | 0.000 |
| 2100 | 0.0045 (0.0007) | 7.3e-04 | +0.02 / +0.02 / +0.02 / +0.02 / -0.00 | 0.06 | -0.003 |
| 2300 | 0.0168 (0.0007) | 7.3e-04 | -0.09 / -0.10 / -0.12 / -0.16 / -0.33 | 0.09 | 0.017 |

