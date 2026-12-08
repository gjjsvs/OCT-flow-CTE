# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set mid, N = 20)

Slab 2000 um, w = 31.5 um, k to 0.081 /um, 15 lags to 3.48e-04 s, 2 directions of k, Krylov spaces to 36 vectors (tol 1e-05).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## pois, matched backdrop

Residual of the Krylov solution: largest 9.9e-06, median 2.6e-06; vectors: 8..18, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 900 | 0.0026 (0.0004) | 3.5e-04 | -0.04 / -0.05 / -0.07 / -0.10 / -0.19 | 0.05 | 0.009 |
| 1100 | 0.0024 (0.0002) | 3.5e-04 | +0.02 / +0.01 / -0.00 / -0.03 / -0.11 | 0.04 | 0.001 |
| 1300 | 0.0010 (0.0007) | 3.5e-04 | -0.01 / -0.02 / -0.03 / -0.06 / -0.16 | 0.05 | 0.001 |
| 1500 | 0.0013 (0.0006) | 3.5e-04 | -0.03 / -0.04 / -0.06 / -0.11 / -0.22 | 0.04 | -0.000 |
| 1700 | 0.0077 (0.0006) | 3.5e-04 | +0.16 / +0.14 / +0.10 / +0.05 / -0.09 | 0.09 | -0.006 |
| 1900 | 0.0146 (0.0008) | 3.5e-04 | +0.09 / +0.04 / -0.04 / -0.21 / -0.82 | 0.14 | -0.013 |
| 2100 | 0.0131 (0.0011) | 3.5e-04 | +0.13 / +0.11 / +0.08 / +0.01 / -0.28 | 0.06 | -0.012 |
| 2300 | 0.0228 (0.0009) | 3.5e-04 | +0.29 / +0.26 / +0.22 / +0.16 / -0.07 | 0.09 | -0.022 |

## skewexp, matched backdrop

Residual of the Krylov solution: largest 1.0e-05, median 3.0e-06; vectors: 12..22, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 900 | 0.0030 (0.0003) | 1.7e-04 | -0.49 / -0.54 / -0.57 / -0.57 / +nan | 0.06 | 0.163 |
| 1100 | 0.0024 (0.0005) | 1.7e-04 | -0.39 / -0.40 / -0.40 / -0.34 / +nan | 0.09 | 0.118 |
| 1300 | 0.0010 (0.0003) | 1.2e-04 | -0.21 / -0.20 / -0.16 / -0.06 / +0.18 | 0.08 | 0.073 |
| 1500 | 0.0019 (0.0006) | 2.4e-04 | +0.17 / +0.19 / +0.23 / +0.30 / +0.26 | 0.12 | 0.041 |
| 1700 | 0.0024 (0.0008) | 1.7e-04 | +0.21 / +0.25 / +0.30 / +0.39 / +0.53 | 0.11 | 0.025 |
| 1900 | 0.0042 (0.0007) | 1.7e-04 | +0.39 / +0.44 / +0.52 / +0.66 / +1.04 | 0.10 | 0.017 |
| 2100 | 0.0043 (0.0009) | 3.5e-04 | +0.24 / +0.29 / +0.38 / +0.51 / +0.85 | 0.10 | 0.016 |
| 2300 | 0.0036 (0.0010) | 1.7e-04 | +0.48 / +0.46 / +0.46 / +0.53 / +0.86 | 0.14 | 0.008 |

