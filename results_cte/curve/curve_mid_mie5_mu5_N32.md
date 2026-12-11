# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set mid, mie:5, mu_s 5 /mm, N = 32)

Slab 2000 um, w = 31.5 um, 27 wavenumbers to 0.081 /um, 17 lags to 7.26e-04 s, 2 directions of k, Krylov spaces to 48 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 5.0e-05, median 5.6e-06; vectors: 26..48, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 900 | 0.0206 (0.0004) | 7.3e-04 | -0.43 / -0.88 / -4.77 / +nan / +nan | 0.15 | 0.411 |
| 1100 | 0.0186 (0.0005) | 7.3e-04 | -0.58 / -0.88 / -1.95 / -6.80 / +nan | 0.12 | 0.272 |
| 1300 | 0.0174 (0.0004) | 5.0e-04 | -0.74 / -0.97 / -1.88 / -4.95 / +nan | 0.10 | 0.176 |
| 1500 | 0.0097 (0.0003) | 5.0e-04 | -0.40 / -0.51 / -0.68 / -1.45 / -3.27 | 0.08 | 0.093 |
| 1700 | 0.0052 (0.0005) | 5.0e-04 | -0.29 / -0.34 / -0.43 / -0.63 / -1.93 | 0.04 | 0.024 |
| 1900 | 0.0060 (0.0005) | 7.3e-04 | -0.16 / -0.15 / -0.14 / -0.13 / -0.42 | 0.05 | -0.002 |
| 2100 | 0.0035 (0.0007) | 7.3e-04 | +0.02 / +0.02 / +0.02 / +0.02 / -0.06 | 0.06 | -0.002 |
| 2300 | 0.0205 (0.0007) | 7.3e-04 | -0.09 / -0.10 / -0.12 / -0.16 / -0.36 | 0.09 | 0.021 |

