# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set mid, mie:5, mu_s 5 /mm, N = 32)

Slab 2000 um, w = 31.5 um, 42 wavenumbers to 0.081 /um, 17 lags to 7.26e-04 s, 2 directions of k, Krylov spaces to 48 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 5.0e-05, median 5.5e-06; vectors: 26..48, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 900 | 0.0205 (0.0004) | 7.3e-04 | -0.44 / -0.90 / -4.79 / +nan / +nan | 0.15 | 0.411 |
| 1100 | 0.0185 (0.0005) | 7.3e-04 | -0.58 / -0.89 / -1.95 / -6.77 / +nan | 0.12 | 0.272 |
| 1300 | 0.0172 (0.0004) | 5.0e-04 | -0.73 / -0.95 / -1.84 / -4.89 / +nan | 0.10 | 0.176 |
| 1500 | 0.0099 (0.0003) | 5.0e-04 | -0.41 / -0.53 / -0.72 / -1.50 / -3.58 | 0.08 | 0.093 |
| 1700 | 0.0050 (0.0005) | 5.0e-04 | -0.26 / -0.30 / -0.37 / -0.53 / -1.82 | 0.04 | 0.024 |
| 1900 | 0.0042 (0.0005) | 7.3e-04 | -0.15 / -0.15 / -0.15 / -0.16 / -0.48 | 0.05 | -0.000 |
| 2100 | 0.0024 (0.0007) | 7.3e-04 | -0.03 / -0.02 / -0.02 / -0.01 / +0.02 | 0.06 | -0.001 |
| 2300 | 0.0135 (0.0007) | 7.3e-04 | +0.02 / +0.02 / +0.02 / -0.00 / -0.21 | 0.09 | 0.014 |

