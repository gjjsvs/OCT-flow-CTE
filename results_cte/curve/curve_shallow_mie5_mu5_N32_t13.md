# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set shallow, mie:5, mu_s 5 /mm, N = 32)

Slab 900 um, w = 31.5 um, 30 wavenumbers to 0.161 /um, 18 lags to 1.05e-03 s, 2 directions of k, Krylov spaces to 64 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 3.6e-04, median 5.5e-06; vectors: 30..64, 2.1 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 100 | 0.0011 (0.0002) | 1.0e-03 | +nan / +nan / +nan / +nan / +nan | 0.30 | 0.916 |
| 150 | 0.0011 (0.0003) | 1.0e-03 | +0.42 / +nan / +nan / +nan / +nan | 0.25 | 0.851 |
| 200 | 0.0002 (0.0002) | 7.3e-04 | +0.07 / +nan / +nan / +nan / +nan | 0.23 | 0.791 |
| 250 | 0.0023 (0.0005) | 1.0e-03 | -0.27 / +nan / +nan / +nan / +nan | 0.18 | 0.738 |
| 300 | 0.0059 (0.0005) | 1.0e-03 | -0.52 / -1.57 / +nan / +nan / +nan | 0.16 | 0.689 |
| 350 | 0.0105 (0.0004) | 1.0e-03 | -0.79 / -2.19 / +nan / +nan / +nan | 0.13 | 0.644 |
| 400 | 0.0148 (0.0004) | 1.0e-03 | -0.86 / -2.59 / +nan / +nan / +nan | 0.11 | 0.601 |
| 450 | 0.0185 (0.0005) | 1.0e-03 | -0.98 / -2.89 / +nan / +nan / +nan | 0.12 | 0.561 |
| 500 | 0.0212 (0.0005) | 1.0e-03 | -1.10 / -3.13 / +nan / +nan / +nan | 0.15 | 0.523 |
| 550 | 0.0234 (0.0005) | 1.0e-03 | -1.01 / -2.98 / -6.33 / +nan / +nan | 0.15 | 0.486 |
| 600 | 0.0253 (0.0005) | 1.0e-03 | -1.00 / -2.55 / -6.82 / +nan / +nan | 0.15 | 0.449 |
| 650 | 0.0260 (0.0005) | 1.0e-03 | -1.03 / -2.50 / -7.40 / +nan / +nan | 0.14 | 0.413 |
| 700 | 0.0256 (0.0006) | 1.0e-03 | -0.81 / -1.95 / -7.41 / +nan / +nan | 0.17 | 0.378 |
| 750 | 0.0247 (0.0004) | 7.3e-04 | -0.71 / -1.37 / -6.32 / +nan / +nan | 0.13 | 0.344 |

