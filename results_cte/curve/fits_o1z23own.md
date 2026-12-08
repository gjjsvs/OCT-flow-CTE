# Fits of the flow profile from whole curves g(tau) of the gated MC with the model Phi_Z(<Omega^2> tau^2 / 2) (curve_model.py, tag o1z23own)

Gates 100-2300 um, backdrop matched; points with g in [0.1, 0.995], first 16 lags n dtau (dtau = 0: the MC lags); weights: MC noise and a model error 0.02 of y.
Errors: median (rms) of v_est - v_true in % of v_max per depth band. chi2 / n of the fit and of the true profile (same model and weights).
g at lag 1: median over the gates of the data at the first lag, 0.1-0.75 mm / 0.9-2 mm / below.

| profile | shape | dtau (us) | basis | points | above the table | g at lag 1 | chi2 / n | of the true profile | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 | v_max est (um/s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| skew0.8 | mc:own | 67 | spl200 | 139 | 0 | 0.92 / 0.80 / 0.73 | 0.03 | 0.08 | -0.1 (0.2) | -0.3 (0.3) | -0.7 (0.7) | -0.2 (0.3) | 4987 |
| skew0.8 | mc:own | 0 | spl200 | 197 | 0 | 1.00 / 1.00 / 1.00 | 0.00 | 0.00 | +0.0 (0.0) | +0.0 (0.0) | +0.0 (0.0) | +0.1 (0.1) | 5001 |
