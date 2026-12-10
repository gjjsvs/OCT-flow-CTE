# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set slean, N = 24)

Slab 900 um, w = 31.5 um, k to 0.161 /um, 16 lags to 5.02e-04 s, 2 directions of k, Krylov spaces to 24 vectors (tol 1e-08).

Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %
(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.

## est, static backdrop

Residual of the Krylov solution: largest 1.2e-02, median 5.0e-05; vectors: 24..24, 100.0 % of the points (p, k) above 10 tol.

(no MC run of this case in curve_shape_mc.MCF)

