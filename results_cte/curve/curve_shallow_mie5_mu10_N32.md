# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set shallow, mie:5, mu_s 10 /mm, N = 32)

Slab 900 um, w = 31.5 um, 30 wavenumbers to 0.161 /um, 18 lags to 1.05e-03 s, 2 directions of k, Krylov spaces to 36 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 4.2e-03, median 6.3e-06; vectors: 22..36, 9.3 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 100 | 0.0008 (0.0003) | 1.0e-03 | +0.30 / +nan / +nan / +nan / +nan | 0.15 | 0.852 |
| 150 | 0.0002 (0.0004) | 1.0e-03 | -0.08 / +nan / +nan / +nan / +nan | 0.14 | 0.735 |
| 200 | 0.0024 (0.0005) | 1.0e-03 | -0.31 / -0.47 / +nan / +nan / +nan | 0.12 | 0.623 |
| 250 | 0.0068 (0.0005) | 1.0e-03 | -0.46 / -0.66 / +nan / +nan / +nan | 0.11 | 0.519 |
| 300 | 0.0134 (0.0005) | 1.0e-03 | -0.51 / -0.82 / -2.22 / +nan / +nan | 0.12 | 0.420 |
| 350 | 0.0209 (0.0005) | 1.0e-03 | -0.52 / -0.76 / -1.80 / +nan / +nan | 0.13 | 0.327 |
| 400 | 0.0267 (0.0005) | 1.0e-03 | -0.43 / -0.58 / -1.49 / -6.01 / +nan | 0.12 | 0.243 |
| 450 | 0.0294 (0.0004) | 1.0e-03 | -0.32 / -0.46 / -0.94 / -4.86 / +nan | 0.12 | 0.174 |
| 500 | 0.0280 (0.0003) | 1.0e-03 | -0.18 / -0.24 / -0.40 / -3.33 / +nan | 0.09 | 0.120 |
| 550 | 0.0250 (0.0004) | 1.0e-03 | -0.24 / -0.32 / -0.53 / -1.94 / -13.91 | 0.08 | 0.079 |
| 600 | 0.0258 (0.0004) | 7.3e-04 | -0.23 / -0.27 / -0.36 / -1.13 / -14.97 | 0.06 | 0.048 |
| 650 | 0.0267 (0.0004) | 7.3e-04 | -0.18 / -0.22 / -0.32 / -0.85 / -11.74 | 0.06 | 0.028 |
| 700 | 0.0237 (0.0005) | 7.3e-04 | -0.25 / -0.31 / -0.45 / -0.98 / -7.74 | 0.06 | 0.021 |
| 750 | 0.0202 (0.0006) | 7.3e-04 | -0.21 / -0.24 / -0.30 / -0.49 / -5.02 | 0.04 | 0.023 |

