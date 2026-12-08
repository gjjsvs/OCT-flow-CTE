# Fits of the flow profile from whole curves g(tau) of the gated MC with the model Phi_Z(<Omega^2> tau^2 / 2) (curve_model.py, tag cte2)

Gates 100-5500 um, backdrop matched; points with g in [0.1, 0.995], first 16 lags n dtau (dtau = 0: the MC lags); weights: MC noise and a model error 0.02 of y.
Errors: median (rms) of v_est - v_true in % of v_max per depth band. chi2 / n of the fit and of the true profile (same model and weights).
g at lag 1: median over the gates of the data at the first lag, 0.1-0.75 mm / 0.9-2 mm / below.

| profile | shape | dtau (us) | basis | points | above the table | g at lag 1 | chi2 / n | of the true profile | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 | v_max est (um/s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| pois | cte:own mc:own | 0 | spl200 | 316 | 1 | 1.00 / 1.00 / 1.00 | 0.02 | 0.03 | +0.0 (0.0) | +0.0 (0.0) | -0.3 (0.8) | -0.7 (1.2) | 5007 |
| pois | cte:own mc:own | 25 | spl200 | 333 | 0 | 0.99 / 0.97 / 0.94 | 0.03 | 0.05 | -0.0 (0.1) | +0.0 (0.0) | -0.6 (1.0) | -1.1 (1.4) | 4999 |
| pois | cte:own mc:own | 50 | spl200 | 213 | 0 | 0.97 / 0.87 / 0.79 | 0.03 | 0.06 | -0.1 (0.1) | +0.0 (0.0) | -0.6 (1.0) | -1.0 (1.2) | 5000 |
| pois | cte:own mc:own | 67 | spl200 | 177 | 0 | 0.95 / 0.77 / 0.65 | 0.03 | 0.06 | -0.1 (0.1) | +0.0 (0.1) | -0.6 (0.9) | -1.0 (1.2) | 4999 |
| pois | cte:own mc:own | 100 | spl200 | 128 | 0 | 0.89 / 0.56 / 0.39 | 0.03 | 0.07 | -0.1 (0.1) | +0.0 (0.1) | -0.4 (0.7) | -0.7 (0.9) | 5000 |
| pois | cte:own mc:own | 200 | spl200 | 69 | 0 | 0.64 / 0.09 / 0.03 | 0.04 | 0.11 | -0.2 (0.2) | -0.1 (0.1) | -0.9 (0.9) | +0.2 (0.6) | 4982 |
| skewexp | cte:own mc:own | 0 | spl200 | 330 | 1 | 1.00 / 1.00 / 1.00 | 0.03 | 0.06 | +0.1 (0.1) | +0.5 (0.6) | -0.8 (0.8) | +1.1 (1.2) | 5002 |
| skewexp | cte:own mc:own | 25 | spl200 | 397 | 0 | 0.99 / 0.98 / 0.95 | 0.04 | 0.08 | -0.1 (0.1) | +0.2 (0.4) | -1.2 (1.2) | +1.1 (1.3) | 4991 |
| skewexp | cte:own mc:own | 50 | spl200 | 245 | 0 | 0.96 / 0.91 / 0.82 | 0.05 | 0.08 | -0.2 (0.2) | +0.1 (0.3) | -1.3 (1.3) | +1.1 (1.3) | 4986 |
| skewexp | cte:own mc:own | 67 | spl200 | 190 | 0 | 0.93 / 0.85 / 0.70 | 0.05 | 0.09 | -0.2 (0.2) | +0.0 (0.3) | -1.4 (1.3) | +1.0 (1.2) | 4984 |
| skewexp | cte:own mc:own | 100 | spl200 | 129 | 0 | 0.85 / 0.71 / 0.46 | 0.05 | 0.11 | -0.2 (0.3) | -0.2 (0.3) | -1.5 (1.5) | +0.7 (1.0) | 4980 |
| skewexp | cte:own mc:own | 200 | spl200 | 62 | 0 | 0.57 / 0.30 / 0.06 | 0.06 | 0.13 | -0.3 (0.4) | -0.5 (0.5) | -1.8 (1.7) | +0.5 (0.9) | 4974 |
