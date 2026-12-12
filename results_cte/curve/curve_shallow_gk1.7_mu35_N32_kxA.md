# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set shallow, gk:1.7, mu_s 35 /mm, N = 32)

Slab 900 um, w = 31.5 um, 43 wavenumbers to 0.161 /um, 17 lags to 7.26e-04 s, 2 directions of k, Krylov spaces to 36 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 1.0e-05, median 2.8e-06; vectors: 10..32, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 100 | 0.0001 (0.0001) | 7.3e-04 | -0.01 / +nan / +nan / +nan / +nan | 0.05 | 0.772 |
| 150 | 0.0012 (0.0002) | 7.3e-04 | -0.14 / -0.16 / +nan / +nan / +nan | 0.04 | 0.504 |
| 200 | 0.0012 (0.0002) | 7.3e-04 | -0.08 / -0.10 / -0.13 / -0.19 / +nan | 0.03 | 0.225 |
| 250 | 0.0028 (0.0006) | 7.3e-04 | -0.21 / -0.23 / -0.27 / -0.38 / -0.87 | 0.06 | 0.060 |
| 300 | 0.0010 (0.0005) | 3.5e-04 | -0.10 / -0.11 / -0.12 / -0.14 / -0.18 | 0.06 | 0.014 |
| 350 | 0.0036 (0.0005) | 3.5e-04 | +0.34 / +0.36 / +0.40 / +0.46 / +nan | 0.05 | 0.003 |
| 400 | 0.0041 (0.0012) | 7.3e-04 | -0.18 / -0.21 / -0.26 / -0.36 / -0.85 | 0.07 | 0.006 |
| 450 | 0.0023 (0.0018) | 7.3e-04 | +0.12 / +0.11 / +0.09 / +0.02 / +nan | 0.15 | 0.001 |
| 500 | 0.0017 (0.0011) | 7.3e-04 | +0.09 / +0.08 / +0.07 / +0.02 / +nan | 0.15 | 0.001 |
| 550 | 0.0023 (0.0017) | 7.3e-04 | +0.08 / +0.07 / +0.06 / +0.04 / +0.00 | 0.31 | -0.002 |
| 600 | 0.0058 (0.0010) | 7.3e-04 | +0.32 / +0.35 / +0.38 / +0.39 / +0.95 | 0.18 | -0.003 |
| 650 | 0.0044 (0.0018) | 3.5e-04 | +0.23 / +0.22 / +0.19 / +0.16 / -0.26 | 0.20 | -0.001 |
| 700 | 0.0117 (0.0027) | 3.5e-04 | -0.10 / -0.16 / -0.23 / -0.41 / +nan | 0.19 | -0.001 |
| 750 | 0.0079 (0.0038) | 3.5e-04 | -0.19 / -0.24 / -0.30 / -0.50 / +nan | 0.24 | -0.000 |

