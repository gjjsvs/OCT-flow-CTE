# Fits of the flow profile from whole curves g(tau) of the gated MC with the model Phi_Z(<Omega^2> tau^2 / 2) (curve_model.py, tag cte3)

Gates 100-5500 um, backdrop matched; points with g in [0.1, 0.995], first 16 lags n dtau (dtau = 0: the MC lags); weights: MC noise and a model error 0.02 of y.
Errors: median (rms) of v_est - v_true in % of v_max per depth band. chi2 / n of the fit and of the true profile (same model and weights).
g at lag 1: median over the gates of the data at the first lag, 0.1-0.75 mm / 0.9-2 mm / below.

| profile | shape | dtau (us) | basis | points | above the table | g at lag 1 | chi2 / n | of the true profile | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 | v_max est (um/s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| pois | cte:own | 0 | spl200 | 302 | 3 | 1.00 / 1.00 / 1.00 | 0.02 | 0.05 | +0.1 (0.2) | +0.2 (0.2) | -0.1 (0.7) | -0.5 (1.1) | 5015 |
| pois | cte:own | 25 | spl200 | 332 | 0 | 0.99 / 0.97 / 0.94 | 0.04 | 0.09 | +0.1 (0.1) | +0.2 (0.2) | -0.2 (0.7) | -0.7 (1.1) | 5007 |
| pois | cte:own | 50 | spl200 | 201 | 0 | 0.97 / 0.87 / 0.79 | 0.06 | 0.15 | +0.0 (0.1) | +0.1 (0.2) | -0.2 (0.6) | -0.6 (0.9) | 5007 |
| pois | cte:own | 67 | spl200 | 148 | 1 | 0.95 / 0.77 / 0.65 | 0.06 | 0.17 | +0.0 (0.1) | +0.1 (0.2) | -0.3 (0.6) | -0.7 (0.9) | 5005 |
| pois | cte:own | 100 | spl200 | 92 | 0 | 0.89 / 0.56 / 0.39 | 0.06 | 0.18 | +0.0 (0.1) | +0.2 (0.2) | -0.0 (0.4) | -0.3 (0.6) | 5008 |
| pois | cte:own | 200 | spl200 | 31 | 0 | 0.64 / 0.09 / 0.03 | 0.07 | 0.28 | +0.0 (0.1) | +0.1 (0.2) | -1.6 (1.5) | -0.4 (1.0) | 4977 |
| skewexp | cte:own | 0 | spl200 | 325 | 1 | 1.00 / 1.00 / 1.00 | 0.07 | 0.16 | +0.4 (0.5) | +0.4 (0.4) | -0.8 (0.7) | +0.9 (1.2) | 5016 |
| skewexp | cte:own | 25 | spl200 | 397 | 0 | 0.99 / 0.98 / 0.95 | 0.07 | 0.26 | +0.3 (0.4) | +0.2 (0.3) | -1.1 (1.1) | +1.0 (1.3) | 4999 |
| skewexp | cte:own | 50 | spl200 | 238 | 1 | 0.96 / 0.91 / 0.82 | 0.23 | 0.60 | +0.2 (0.5) | +0.3 (0.3) | -1.1 (1.1) | +1.1 (1.2) | 5008 |
| skewexp | cte:own | 67 | spl200 | 173 | 2 | 0.93 / 0.85 / 0.70 | 0.22 | 0.63 | +0.2 (0.5) | +0.3 (0.3) | -1.2 (1.1) | +1.0 (1.2) | 5005 |
| skewexp | cte:own | 100 | spl200 | 109 | 0 | 0.85 / 0.71 / 0.46 | 0.22 | 0.67 | +0.1 (0.5) | +0.2 (0.3) | -1.3 (1.3) | +0.8 (0.9) | 5004 |
| skewexp | cte:own | 200 | spl200 | 44 | 0 | 0.57 / 0.30 / 0.06 | 0.24 | 0.82 | -0.0 (0.4) | +0.0 (0.4) | -1.7 (1.6) | +0.5 (0.7) | 4995 |
