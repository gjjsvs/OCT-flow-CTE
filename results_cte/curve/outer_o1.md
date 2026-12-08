# Outer iteration of the whole-curve fit: skew0.8, matched backdrop, lags n x 67 us (curve_outer.py, tag o1)

Gates 100-2300 um, g >= 0.1, basis spline. Iteration 0: shapes cte:pois; iteration n: shapes of the exact curves at the estimate of iteration n - 1 (sets slean:24:10, mid:20:20 as set:ordinates:cell size, tolerance 1e-08).
chi2 / n of the fit and of the true profile with the iteration's shapes; errors: median (rms) of v_est - v_true in % of v_max per depth band; change: rms over 0-2 mm of v_est against the previous iteration, % of v_max.

| iteration | shapes | chi2 / n | of the true profile | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 | v_max est | change |
|---|---|---|---|---|---|---|---|---|---|
| 0 | cte:pois | 3.44 | 9.43 | -0.3 (0.9) | -4.2 (4.8) | -9.8 (9.6) | -7.0 (7.2) | 4826 |  |
| 1 | cte:est:o1it1 cte:pois | 0.02 | 0.07 | +0.2 (0.2) | +0.1 (0.1) | +0.7 (0.7) | -1.9 (1.8) | 5000 | 6.35 |
| 2 | cte:est:o1it2 cte:pois | 0.05 | 0.20 | +0.1 (0.2) | -0.2 (0.4) | -2.1 (2.0) | -1.2 (1.3) | 4989 | 1.37 |
| 3 | cte:est:o1it3 cte:pois | 0.05 | 0.19 | +0.1 (0.2) | -0.3 (0.4) | -1.4 (1.4) | -1.7 (1.6) | 4986 | 0.36 |
