# Whole-curve fits on the width-independent kernel (curve_wide.py; 8-9 Dec 2026)

Model as in results_cte/curve/SUMMARY_curve.md: g(Z, tau) = Phi_Z(y), y = <Omega^2> tau^2 / 2. Here <Omega^2> comes from the
kernel for any channel width (results_cte/wide: sets wshallow N = 48 to 850 um, wide N = 32 below; basis `uni`, the width D an
input, v' = 0 beyond D), and the shapes Phi_Z from exact finite-lag curves: in iteration 0 those of Poiseuille in the 2 mm
channel (curve_shallow_N32, curve_mid_N20_dz20t8, blended linearly in depth at equal y), in iteration n the curves solved at
the estimate of iteration n - 1 (`run_cte_curve.py` sets slean N = 24 and wmid N = 20 with `--zmax`: slab D' + 100 um,
static backdrop, gates to the deepest one fitted; `--prof est=<fit file>` reads the uni-basis coefficients). Fit: spline of v'
with 10 knot intervals, lam 1, relative floor 0.02, lags of the MC with g in [0.1, 0.995].

    python curve_wide.py --case D1000v10 --dtau 0 --iters 2 --procs 11 --tag w1      (outer_w1.md; 2.6 h per round on 11 processes)
    python curve_wide.py --case pois_static --dtau 0 --iters 0 --tag chk             (outer_chk.md)

Errors: median (rms) of v_est - v_true in % of v_max per quarter of the channel.

| case | iteration | chi2 / n (true profile) | 0-0.25 D | 0.25-0.5 D | 0.5-0.75 D | 0.75-1 D | v_max est / true |
|---|---|---|---|---|---|---|---|
| 1 mm channel, 10 mm/s, Poiseuille, no backdrop (gates 100-950 um) | 0 | 12.7 (19.6) | +0.3 (0.3) | -0.8 (1.3) | -3.2 (3.2) | -4.4 (4.2) | 0.974 |
| | 1 | 0.15 (0.24) | +0.5 (0.5) | +0.5 (0.5) | +0.2 (0.4) | +0.5 (0.7) | 1.005 |
| | 2 | 0.15 (0.29) | +0.5 (0.6) | +0.4 (0.4) | +0.2 (0.3) | -0.3 (0.4) | 1.003 |
| 2 mm channel, 5 mm/s, Poiseuille, blood at rest below (gates 100-2300 um) | 0 | 0.03 (0.05) | +0.1 (0.1) | +0.2 (0.2) | -1.3 (1.6) | -0.9 (1.5) | 0.998 |

- The shapes of the 2 mm channel do not transfer to the 1 mm channel (chi2 / n 13, far half 3-4 % low): the shape at a gate
  depends on where the gate lies in the profile. One outer round removes this (0.5 % in every quarter); the second round
  changes the profile by 0.4 % rms, so the iteration has converged in one to two rounds, as in the 2 mm tests of
  curve_outer.py.
- For comparison, the second-moment fit of the same 1 mm MC with this kernel is within 0.3 % (results_cte/wide); the
  whole-curve fit matters when the measured lags do not reach the small-lag limit (fast flow), which this test at the MC's
  own lags does not probe. A test at a long A-line period (`--dtau`) for the 1 mm channel has not been run.
- Caveats: one MC case per width (2 mm and 1 mm, Poiseuille); the lean sets' curves are used for their shapes only; the
  curve solves use the standard wavenumber grid (results_cte/pf/SUMMARY_pf.md: 0.4-0.6 % for blood at alpha 0.49).
