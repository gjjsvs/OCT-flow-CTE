# Fits of the flow profile from whole curves g(tau) of the gated MC with the model Phi_Z(<Omega^2> tau^2 / 2) (curve_model.py, tag cte1_g35)

Gates 100-5500 um, backdrop matched; points with g in [0.35, 0.995], first 16 lags n dtau (dtau = 0: the MC lags); weights: MC noise and a model error 0.02 of y.
Errors: median (rms) of v_est - v_true in % of v_max per depth band. chi2 / n of the fit and of the true profile (same model and weights).
g at lag 1: median over the gates of the data at the first lag, 0.1-0.75 mm / 0.9-2 mm / below.

| profile | shape | dtau (us) | basis | points | above the table | g at lag 1 | chi2 / n | of the true profile | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 | v_max est (um/s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| skewexp | cte:own mc:own | 0 | spl200 | 287 | 0 | 1.00 / 1.00 / 1.00 | 0.03 | 0.05 | +0.1 (0.1) | +0.5 (0.6) | -0.7 (0.7) | +1.0 (1.1) | 5003 |
| skewexp | cte:own mc:own | 50 | spl200 | 157 | 0 | 0.96 / 0.91 / 0.82 | 0.05 | 0.08 | -0.2 (0.2) | +0.1 (0.3) | -1.2 (1.2) | +0.8 (1.0) | 4987 |
| skewexp | cte:own mc:own | 100 | spl200 | 76 | 0 | 0.85 / 0.71 / 0.46 | 0.07 | 0.10 | -0.2 (0.2) | -0.1 (0.3) | -1.4 (1.3) | +0.7 (0.9) | 4982 |
| skewexp | mc:own | 0 | spl200 | 287 | 0 | 1.00 / 1.00 / 1.00 | 0.01 | 0.00 | +0.1 (0.1) | +0.1 (0.1) | +0.1 (0.1) | +0.1 (0.1) | 5003 |
| skewexp | mc:own | 50 | spl200 | 157 | 0 | 0.96 / 0.91 / 0.82 | 0.04 | 0.05 | -0.2 (0.2) | -0.3 (0.3) | -0.4 (0.4) | -0.3 (0.2) | 4988 |
| skewexp | mc:own | 100 | spl200 | 76 | 0 | 0.85 / 0.71 / 0.46 | 0.06 | 0.07 | -0.2 (0.2) | -0.4 (0.4) | -0.6 (0.6) | -0.3 (0.3) | 4984 |
