# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set slean, N = 24)

Slab 900 um, w = 31.5 um, k to 0.161 /um, 15 lags to 3.48e-04 s, 2 directions of k, Krylov spaces to 24 vectors (tol 1e-08).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## est, matched backdrop

Residual of the Krylov solution: largest 1.0e-08, median 2.9e-11; vectors: 12..22, 0.0 % of the points (p, k) above 10 tol.

(no MC run of this case in curve_shape_mc.MCF)

