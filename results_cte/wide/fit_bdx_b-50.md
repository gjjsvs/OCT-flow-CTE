# Fits with the one kernel, channel width as an input (invert_cte_wide.py --stage fit)

Spline of v' on [0, D] with 10 knot intervals; gates from 100 um to D + -50 um (blood at rest below) or D - 50 um (no backdrop); eps 0.01.
Errors: median (rms) of v_est - v_true in % of v_max per quarter of the channel.

| case | data | D_fit - D (um) | lam | gates | chi2 / n | of the true profile | 0-0.25 D | 0.25-0.5 D | 0.5-0.75 D | 0.75-1 D | v_max est / true |
|---|---|---|---|---|---|---|---|---|---|---|---|
| pois_static | mc | +0 | 1 | 100-1950 (38) | 0.05 | 0.09 | +0.1 (0.1) | +0.1 (0.1) | +0.3 (0.3) | -0.6 (0.6) | 1.001 |
| pois_static17.5 | mc | +0 | 1 | 100-1950 (38) | 0.04 | 0.10 | +0.1 (0.1) | +0.1 (0.1) | -1.8 (2.0) | -2.5 (2.4) | 0.998 |
| pois_asblood | mc | +0 | 1 | 100-1950 (38) | 0.05 | 0.10 | +0.1 (0.1) | +0.1 (0.1) | +0.9 (0.9) | +0.1 (0.4) | 1.001 |
