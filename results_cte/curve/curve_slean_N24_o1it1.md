# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set slean, N = 24)

Slab 900 um, w = 31.5 um, k to 0.161 /um, 15 lags to 3.48e-04 s, 2 directions of k, Krylov spaces to 24 vectors (tol 1e-08).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## est, matched backdrop

Residual of the Krylov solution: largest 9.9e-09, median 2.4e-11; vectors: 12..22, 0.0 % of the points (p, k) above 10 tol.

(no MC run of this case in curve_shape_mc.MCF)

## pois, matched backdrop

Residual of the Krylov solution: largest 1.0e-08, median 3.1e-11; vectors: 10..20, 0.0 % of the points (p, k) above 10 tol.

| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |
|---|---|---|---|---|---|
| 100 | 0.0014 (0.0000) | 3.5e-04 | +nan / +nan / +nan / +nan / +nan | 0.10 | 0.973 |
| 150 | 0.0011 (0.0001) | 3.5e-04 | +nan / +nan / +nan / +nan / +nan | 0.07 | 0.930 |
| 200 | 0.0026 (0.0001) | 3.5e-04 | -1.02 / +nan / +nan / +nan / +nan | 0.04 | 0.859 |
| 250 | 0.0032 (0.0001) | 3.5e-04 | -0.73 / +nan / +nan / +nan / +nan | 0.04 | 0.755 |
| 300 | 0.0032 (0.0002) | 3.5e-04 | -0.48 / -0.57 / +nan / +nan / +nan | 0.04 | 0.625 |
| 350 | 0.0026 (0.0003) | 3.5e-04 | -0.28 / -0.32 / -0.40 / +nan / +nan | 0.04 | 0.484 |
| 400 | 0.0012 (0.0004) | 3.5e-04 | -0.10 / -0.12 / -0.16 / +nan / +nan | 0.05 | 0.352 |
| 450 | 0.0016 (0.0004) | 3.5e-04 | -0.14 / -0.15 / -0.18 / -0.24 / +nan | 0.04 | 0.241 |
| 500 | 0.0011 (0.0004) | 3.5e-04 | -0.08 / -0.10 / -0.11 / -0.16 / +nan | 0.05 | 0.158 |
| 550 | 0.0023 (0.0005) | 3.5e-04 | -0.06 / -0.09 / -0.13 / -0.22 / -0.58 | 0.06 | 0.098 |
| 600 | 0.0010 (0.0004) | 1.7e-04 | +0.13 / +0.14 / +0.14 / +0.13 / -0.06 | 0.06 | 0.061 |
| 650 | 0.0021 (0.0005) | 3.5e-04 | +0.02 / +0.02 / -0.00 / -0.06 / -0.50 | 0.05 | 0.035 |
| 700 | 0.0019 (0.0007) | 3.5e-04 | -0.08 / -0.10 / -0.13 / -0.21 / -0.57 | 0.06 | 0.020 |
| 750 | 0.0012 (0.0008) | 3.5e-04 | +0.04 / +0.05 / +0.05 / +0.07 / +0.21 | 0.05 | 0.015 |

