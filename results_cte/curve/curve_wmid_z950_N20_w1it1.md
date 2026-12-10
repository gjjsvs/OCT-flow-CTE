# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set wmid, N = 20)

Slab 1050 um, w = 31.5 um, k to 0.081 /um, 15 lags to 3.48e-04 s, 2 directions of k, Krylov spaces to 36 vectors (tol 1e-08).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## est, static backdrop

Residual of the Krylov solution: largest 1.6e-04, median 5.4e-11; vectors: 32..36, 17.8 % of the points (p, k) above 10 tol.

(no MC run of this case in curve_shape_mc.MCF)

