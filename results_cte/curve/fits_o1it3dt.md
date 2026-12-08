# Fits of the flow profile from whole curves g(tau) of the gated MC with the model Phi_Z(<Omega^2> tau^2 / 2) (curve_model.py, tag o1it3dt)

Gates 100-2300 um, backdrop matched; points with g in [0.1, 0.995], first 16 lags n dtau (dtau = 0: the MC lags); weights: MC noise and a model error 0.02 of y.
Errors: median (rms) of v_est - v_true in % of v_max per depth band. chi2 / n of the fit and of the true profile (same model and weights).
g at lag 1: median over the gates of the data at the first lag, 0.1-0.75 mm / 0.9-2 mm / below.

| profile | shape | dtau (us) | basis | points | above the table | g at lag 1 | chi2 / n | of the true profile | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 | v_max est (um/s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| skew0.8 | cte:est:o1it3 cte:pois | 0 | spl200 | 167 | 0 | 1.00 / 1.00 / 1.00 | 0.01 | 0.05 | +0.2 (0.2) | -0.1 (0.2) | -1.0 (1.0) | -1.5 (1.5) | 4998 |
| skew0.8 | cte:est:o1it3 cte:pois | 25 | spl200 | 227 | 0 | 0.99 / 0.97 / 0.96 | 0.04 | 0.15 | +0.2 (0.2) | -0.2 (0.4) | -1.5 (1.5) | -1.8 (1.7) | 4993 |
| skew0.8 | cte:est:o1it3 cte:pois | 50 | spl200 | 108 | 0 | 0.96 / 0.88 / 0.84 | 0.04 | 0.16 | +0.2 (0.2) | -0.3 (0.5) | -1.6 (1.5) | -1.8 (1.6) | 4989 |
| skew0.8 | cte:est:o1it3 cte:pois | 67 | spl200 | 83 | 0 | 0.92 / 0.80 / 0.73 | 0.05 | 0.19 | +0.1 (0.2) | -0.3 (0.4) | -1.4 (1.4) | -1.7 (1.6) | 4986 |
| skew0.8 | cte:est:o1it3 cte:pois | 100 | spl200 | 51 | 0 | 0.84 / 0.61 / 0.49 | 0.05 | 0.23 | +0.1 (0.2) | -0.4 (0.5) | -1.7 (1.7) | -1.9 (1.8) | 4986 |
| skew0.8 | cte:est:o1it3 cte:pois | 200 | spl200 | 19 | 0 | 0.52 / 0.16 / 0.07 | 0.02 | 0.35 | +0.1 (0.2) | -0.8 (0.9) | -2.1 (2.1) | -0.2 (0.7) | 4968 |
