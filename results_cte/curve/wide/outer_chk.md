# Whole-curve fit with the width-independent kernel: pois_static, D = 2000 um, blood at rest below (curve_wide.py, tag chk)

Gates 100-2300 um, lags of the MC, g in [0.1, 0.995], spline of v' with 10 knot intervals, lam 1.
Iteration 0: shapes of pois_matched from curve_shallow_N32.npz, curve_mid_N20_dz20t8.npz; iteration n: exact curves at the estimate of iteration n - 1 (sets slean:24:10, wmid:20:20 as set:ordinates:cell size, tolerance 1e-08).
chi2 / n of the fit and of the true profile with the iteration's shapes; errors: median (rms) of v_est - v_true in % of v_max per quarter of the channel; change: rms of v_est against the previous iteration, % of v_max.

| iteration | points | chi2 / n | of the true profile | 0-0.25 D | 0.25-0.5 D | 0.5-0.75 D | 0.75-1 D | v_max est / true | change |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 356 | 0.03 | 0.05 | +0.1 (0.1) | +0.2 (0.2) | -1.3 (1.6) | -0.9 (1.5) | 0.998 |  |
