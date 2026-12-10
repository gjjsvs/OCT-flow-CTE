# Whole-curve fit with the width-independent kernel: D1000v10, D = 1000 um, no backdrop (curve_wide.py, tag w1)

Gates 100-950 um, lags of the MC, g in [0.1, 0.995], spline of v' with 10 knot intervals, lam 1.
Iteration 0: shapes of pois_matched from curve_shallow_N32.npz, curve_mid_N20_dz20t8.npz; iteration n: exact curves at the estimate of iteration n - 1 (sets slean:24:10, wmid:20:20 as set:ordinates:cell size, tolerance 1e-08).
chi2 / n of the fit and of the true profile with the iteration's shapes; errors: median (rms) of v_est - v_true in % of v_max per quarter of the channel; change: rms of v_est against the previous iteration, % of v_max.

| iteration | points | chi2 / n | of the true profile | 0-0.25 D | 0.25-0.5 D | 0.5-0.75 D | 0.75-1 D | v_max est / true | change |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 150 | 12.73 | 19.59 | +0.3 (0.3) | -0.8 (1.3) | -3.2 (3.2) | -4.4 (4.2) | 0.974 |  |
| 1 | 157 | 0.15 | 0.24 | +0.5 (0.5) | +0.5 (0.5) | +0.2 (0.4) | +0.5 (0.7) | 1.005 | 3.06 |
| 2 | 160 | 0.15 | 0.29 | +0.5 (0.6) | +0.4 (0.4) | +0.2 (0.3) | -0.3 (0.4) | 1.003 | 0.39 |
