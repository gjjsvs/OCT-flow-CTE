# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set shallow, mie:5, mu_s 5 /mm, N = 32)

Slab 900 um, w = 31.5 um, 30 wavenumbers to 0.161 /um, 18 lags to 1.05e-03 s, 4 directions of k, Krylov spaces to 64 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 3.6e-04, median 6.0e-06; vectors: 30..64, 2.1 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 100 | 0.0012 (0.0002) | 1.0e-03 | +nan / +nan / +nan / +nan / +nan | 0.30 | 0.916 |
| 150 | 0.0012 (0.0003) | 1.0e-03 | +0.45 / +nan / +nan / +nan / +nan | 0.25 | 0.851 |
| 200 | 0.0010 (0.0004) | 1.0e-03 | +0.11 / +nan / +nan / +nan / +nan | 0.23 | 0.792 |
| 250 | 0.0004 (0.0005) | 1.0e-03 | -0.23 / +nan / +nan / +nan / +nan | 0.18 | 0.740 |
| 300 | 0.0008 (0.0002) | 5.0e-04 | -0.48 / -0.04 / +nan / +nan / +nan | 0.16 | 0.695 |
| 350 | 0.0014 (0.0003) | 7.3e-04 | -0.74 / -0.30 / +nan / +nan / +nan | 0.13 | 0.654 |
| 400 | 0.0018 (0.0003) | 7.3e-04 | -0.84 / -0.52 / +nan / +nan / +nan | 0.11 | 0.615 |
| 450 | 0.0022 (0.0003) | 5.0e-04 | -0.96 / -0.72 / +nan / +nan / +nan | 0.12 | 0.578 |
| 500 | 0.0025 (0.0003) | 5.0e-04 | -1.09 / -0.86 / +nan / +nan / +nan | 0.15 | 0.542 |
| 550 | 0.0028 (0.0003) | 5.0e-04 | -1.00 / -1.04 / +nan / +nan / +nan | 0.15 | 0.507 |
| 600 | 0.0039 (0.0005) | 1.0e-03 | -1.00 / -1.20 / -1.13 / +nan / +nan | 0.15 | 0.471 |
| 650 | 0.0050 (0.0005) | 1.0e-03 | -1.03 / -1.34 / -1.32 / +nan / +nan | 0.14 | 0.434 |
| 700 | 0.0056 (0.0006) | 1.0e-03 | -0.81 / -1.29 / -1.21 / +nan / +nan | 0.17 | 0.398 |
| 750 | 0.0058 (0.0005) | 1.0e-03 | -0.71 / -1.03 / -1.10 / +nan / +nan | 0.13 | 0.363 |

