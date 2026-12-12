# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set mid, gk:1.7, mu_s 35 /mm, N = 32)

Slab 2000 um, w = 31.5 um, 27 wavenumbers to 0.081 /um, 15 lags to 3.48e-04 s, 2 directions of k, Krylov spaces to 36 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 1.0e-05, median 2.6e-06; vectors: 8..18, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 900 | 0.0022 (0.0015) | 1.7e-04 | +0.21 / +0.22 / +0.24 / +0.27 / +nan | 0.13 | -0.011 |
| 1100 | 0.0038 (0.0014) | 3.5e-04 | +0.43 / +0.45 / +0.47 / +0.50 / +nan | 0.17 | 0.003 |
| 1300 | 0.0012 (0.0016) | 2.4e-04 | +0.01 / -0.00 / -0.03 / -0.09 / +nan | 0.18 | -0.000 |
| 1500 | 0.0089 (0.0023) | 3.5e-04 | +0.35 / +0.36 / +0.37 / +0.37 / +nan | 0.27 | -0.007 |
| 1700 | 0.0161 (0.0025) | 3.5e-04 | +0.04 / +0.02 / -0.01 / -0.05 / +nan | 0.22 | 0.014 |
| 1900 | 0.0058 (0.0021) | 3.5e-04 | +0.18 / +0.21 / +0.27 / +0.39 / +nan | 0.29 | 0.000 |
| 2100 | 0.0163 (0.0023) | 3.5e-04 | -0.01 / -0.01 / +0.01 / +0.05 / +nan | 0.17 | -0.015 |
| 2300 | 0.0020 (0.0016) | 3.5e-04 | -0.14 / -0.13 / -0.12 / -0.07 / +nan | 0.33 | 0.003 |

