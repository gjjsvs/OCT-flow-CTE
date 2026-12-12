# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set shallow, gk:0.49, mu_s 35 /mm, N = 48)

Slab 900 um, w = 31.5 um, 30 wavenumbers to 0.161 /um, 17 lags to 7.26e-04 s, 2 directions of k, Krylov spaces to 36 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## skewexp, matched backdrop

Residual of the Krylov solution: largest 4.2e-04, median 4.2e-06; vectors: 18..36, 2.5 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 100 | 0.0047 (0.0003) | 7.3e-04 | +0.69 / +0.91 / +nan / +nan / +nan | 0.07 | 0.548 |
| 150 | 0.0028 (0.0003) | 7.3e-04 | +0.02 / +0.02 / -0.17 / +nan / +nan | 0.06 | 0.342 |
| 200 | 0.0078 (0.0002) | 7.3e-04 | -0.13 / -0.17 / -0.42 / -1.20 / +nan | 0.05 | 0.211 |
| 250 | 0.0095 (0.0002) | 7.3e-04 | -0.21 / -0.24 / -0.39 / -1.21 / +nan | 0.04 | 0.131 |
| 300 | 0.0085 (0.0003) | 5.0e-04 | -0.25 / -0.29 / -0.44 / -1.25 / -2.91 | 0.04 | 0.084 |
| 350 | 0.0088 (0.0003) | 5.0e-04 | -0.30 / -0.34 / -0.44 / -1.00 / -2.75 | 0.04 | 0.056 |
| 400 | 0.0087 (0.0004) | 5.0e-04 | -0.32 / -0.35 / -0.42 / -0.81 / -2.91 | 0.05 | 0.040 |
| 450 | 0.0073 (0.0003) | 5.0e-04 | -0.29 / -0.30 / -0.32 / -0.64 / -2.68 | 0.06 | 0.031 |
| 500 | 0.0059 (0.0003) | 5.0e-04 | -0.34 / -0.39 / -0.47 / -0.74 / -2.01 | 0.05 | 0.026 |
| 550 | 0.0050 (0.0004) | 5.0e-04 | -0.39 / -0.43 / -0.49 / -0.72 / -1.77 | 0.09 | 0.022 |
| 600 | 0.0054 (0.0005) | 7.3e-04 | -0.23 / -0.27 / -0.35 / -0.63 / -1.50 | 0.07 | 0.020 |
| 650 | 0.0063 (0.0003) | 7.3e-04 | -0.58 / -0.62 / -0.66 / -0.74 / -1.19 | 0.08 | 0.018 |
| 700 | 0.0084 (0.0006) | 7.3e-04 | -0.60 / -0.56 / -0.48 / -0.43 / -0.77 | 0.12 | 0.014 |
| 750 | 0.0110 (0.0005) | 7.3e-04 | -0.18 / -0.16 / -0.17 / -0.25 / -0.64 | 0.11 | 0.009 |

