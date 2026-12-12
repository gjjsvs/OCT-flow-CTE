# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set shallow, gk:1.7, mu_s 35 /mm, N = 32)

Slab 900 um, w = 31.5 um, 30 wavenumbers to 0.161 /um, 17 lags to 7.26e-04 s, 2 directions of k, Krylov spaces to 36 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 1.0e-05, median 2.7e-06; vectors: 10..32, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 100 | 0.0001 (0.0001) | 7.3e-04 | -0.02 / +nan / +nan / +nan / +nan | 0.05 | 0.772 |
| 150 | 0.0012 (0.0002) | 7.3e-04 | -0.15 / -0.17 / +nan / +nan / +nan | 0.04 | 0.504 |
| 200 | 0.0012 (0.0002) | 7.3e-04 | -0.09 / -0.11 / -0.14 / -0.19 / +nan | 0.03 | 0.225 |
| 250 | 0.0023 (0.0006) | 7.3e-04 | -0.16 / -0.18 / -0.21 / -0.29 / -0.70 | 0.06 | 0.061 |
| 300 | 0.0011 (0.0004) | 7.3e-04 | -0.05 / -0.06 / -0.07 / -0.08 / -0.17 | 0.06 | 0.013 |
| 350 | 0.0022 (0.0013) | 7.3e-04 | +0.12 / +0.12 / +0.12 / +0.12 / +nan | 0.05 | 0.003 |
| 400 | 0.0051 (0.0012) | 7.3e-04 | +0.16 / +0.17 / +0.18 / +0.22 / +0.54 | 0.07 | 0.007 |
| 450 | 0.0085 (0.0015) | 5.0e-04 | +0.09 / +0.06 / +0.01 / -0.14 / +nan | 0.15 | -0.003 |
| 500 | 0.0091 (0.0011) | 7.3e-04 | -0.44 / -0.49 / -0.58 / -0.75 / +nan | 0.15 | 0.009 |
| 550 | 0.0144 (0.0038) | 2.4e-04 | +1.00 / +1.11 / +1.27 / +1.54 / +2.69 | 0.31 | -0.011 |
| 600 | 0.0265 (0.0022) | 2.4e-04 | -1.36 / -1.54 / -1.81 / -1.81 / -6.32 | 0.18 | 0.004 |
| 650 | 0.0259 (0.0031) | 5.0e-04 | -0.13 / -0.13 / -0.11 / -0.08 / +0.66 | 0.20 | 0.003 |
| 700 | 0.0260 (0.0027) | 2.4e-04 | +2.10 / +2.28 / +2.51 / +3.19 / +nan | 0.19 | -0.007 |
| 750 | 0.0373 (0.0038) | 3.5e-04 | -0.82 / -0.97 / -1.14 / -1.87 / +nan | 0.24 | 0.003 |

