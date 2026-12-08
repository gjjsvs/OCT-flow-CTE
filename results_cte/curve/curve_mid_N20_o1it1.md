# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set mid, N = 20)

Slab 2000 um, w = 31.5 um, k to 0.081 /um, 15 lags to 3.48e-04 s, 2 directions of k, Krylov spaces to 36 vectors (tol 1e-08).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## est, matched backdrop

Residual of the Krylov solution: largest 9.9e-09, median 1.1e-10; vectors: 16..28, 0.0 % of the points (p, k) above 10 tol.

(no MC run of this case in curve_shape_mc.MCF)

## pois, matched backdrop

Residual of the Krylov solution: largest 1.0e-08, median 4.5e-10; vectors: 12..28, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 900 | 0.0008 (0.0005) | 2.4e-04 | -0.04 / -0.05 / -0.07 / -0.10 / -0.19 | 0.05 | 0.011 |
| 1100 | 0.0004 (0.0003) | 2.4e-04 | +0.02 / +0.01 / -0.00 / -0.03 / -0.11 | 0.04 | 0.003 |
| 1300 | 0.0006 (0.0006) | 2.4e-04 | -0.01 / -0.02 / -0.03 / -0.06 / -0.16 | 0.05 | 0.002 |
| 1500 | 0.0009 (0.0004) | 1.7e-04 | -0.03 / -0.04 / -0.06 / -0.11 / -0.22 | 0.04 | 0.002 |
| 1700 | 0.0007 (0.0005) | 8.0e-05 | +0.16 / +0.14 / +0.10 / +0.05 / -0.08 | 0.09 | 0.001 |
| 1900 | 0.0029 (0.0008) | 2.4e-04 | +0.09 / +0.04 / -0.04 / -0.21 / -0.79 | 0.14 | 0.000 |
| 2100 | 0.0012 (0.0011) | 3.5e-04 | +0.13 / +0.11 / +0.08 / +0.01 / -0.24 | 0.06 | 0.000 |
| 2300 | 0.0015 (0.0007) | 1.2e-04 | +0.29 / +0.26 / +0.22 / +0.16 / -0.00 | 0.09 | 0.000 |

