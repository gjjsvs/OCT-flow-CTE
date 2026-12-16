# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set shallow, mie:5, mu_s 10 /mm, N = 32)

Slab 900 um, w = 31.5 um, 30 wavenumbers to 0.161 /um, 18 lags to 1.05e-03 s, 4 directions of k, Krylov spaces to 56 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 1.8e-04, median 5.2e-06; vectors: 24..56, 1.1 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 100 | 0.0008 (0.0003) | 1.0e-03 | +0.30 / +nan / +nan / +nan / +nan | 0.15 | 0.852 |
| 150 | 0.0001 (0.0002) | 7.3e-04 | -0.08 / +nan / +nan / +nan / +nan | 0.14 | 0.735 |
| 200 | 0.0010 (0.0003) | 7.3e-04 | -0.31 / -0.29 / +nan / +nan / +nan | 0.12 | 0.624 |
| 250 | 0.0020 (0.0004) | 7.3e-04 | -0.46 / -0.53 / +nan / +nan / +nan | 0.11 | 0.524 |
| 300 | 0.0027 (0.0004) | 7.3e-04 | -0.51 / -0.75 / -0.65 / +nan / +nan | 0.12 | 0.431 |
| 350 | 0.0029 (0.0005) | 7.3e-04 | -0.52 / -0.71 / -0.78 / +nan / +nan | 0.13 | 0.345 |
| 400 | 0.0029 (0.0005) | 7.3e-04 | -0.43 / -0.56 / -0.87 / -0.69 / +nan | 0.12 | 0.268 |
| 450 | 0.0026 (0.0005) | 5.0e-04 | -0.32 / -0.45 / -0.66 / -0.81 / +nan | 0.12 | 0.201 |
| 500 | 0.0020 (0.0003) | 1.0e-03 | -0.18 / -0.23 / -0.34 / -0.64 / +nan | 0.09 | 0.146 |
| 550 | 0.0037 (0.0004) | 1.0e-03 | -0.24 / -0.32 / -0.49 / -0.88 / +nan | 0.08 | 0.100 |
| 600 | 0.0074 (0.0005) | 1.0e-03 | -0.23 / -0.27 / -0.35 / -0.87 / -3.66 | 0.06 | 0.064 |
| 650 | 0.0105 (0.0004) | 1.0e-03 | -0.18 / -0.22 / -0.31 / -0.70 / -3.65 | 0.06 | 0.037 |
| 700 | 0.0109 (0.0003) | 1.0e-03 | -0.25 / -0.31 / -0.44 / -0.91 / -3.37 | 0.06 | 0.020 |
| 750 | 0.0097 (0.0003) | 1.0e-03 | -0.21 / -0.24 / -0.30 / -0.47 / -1.81 | 0.04 | 0.011 |

