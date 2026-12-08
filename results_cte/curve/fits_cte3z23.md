# Fits of the flow profile from whole curves g(tau) of the gated MC with the model Phi_Z(<Omega^2> tau^2 / 2) (curve_model.py, tag cte3z23)

Gates 100-2300 um, backdrop matched; points with g in [0.1, 0.995], first 16 lags n dtau (dtau = 0: the MC lags); weights: MC noise and a model error 0.02 of y.
Errors: median (rms) of v_est - v_true in % of v_max per depth band. chi2 / n of the fit and of the true profile (same model and weights).
g at lag 1: median over the gates of the data at the first lag, 0.1-0.75 mm / 0.9-2 mm / below.

| profile | shape | dtau (us) | basis | points | above the table | g at lag 1 | chi2 / n | of the true profile | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 | v_max est (um/s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| pois | cte:own | 0 | spl200 | 174 | 2 | 1.00 / 1.00 / 1.00 | 0.01 | 0.04 | +0.1 (0.2) | +0.2 (0.2) | +0.3 (0.3) | -0.8 (0.8) | 5010 |
| pois | cte:own | 50 | spl200 | 159 | 0 | 0.97 / 0.87 / 0.85 | 0.06 | 0.18 | +0.0 (0.1) | +0.1 (0.2) | +0.0 (0.3) | -1.0 (0.9) | 5002 |
| pois | cte:own | 67 | spl200 | 116 | 1 | 0.95 / 0.77 / 0.74 | 0.07 | 0.19 | +0.0 (0.1) | +0.1 (0.2) | -0.2 (0.5) | -1.2 (1.1) | 5000 |
| pois | cte:own | 100 | spl200 | 76 | 0 | 0.89 / 0.56 / 0.51 | 0.06 | 0.20 | +0.0 (0.1) | +0.2 (0.2) | -0.3 (0.6) | -1.3 (1.2) | 5001 |
| pois | cte:own | 200 | spl200 | 31 | 0 | 0.64 / 0.09 / 0.06 | 0.07 | 0.28 | +0.0 (0.1) | +0.1 (0.2) | -1.6 (1.5) | -0.4 (1.0) | 4977 |
| skewexp | cte:own | 0 | spl200 | 190 | 0 | 1.00 / 1.00 / 1.00 | 0.10 | 0.22 | +0.4 (0.5) | +0.5 (0.5) | -0.4 (0.4) | -0.3 (0.3) | 5016 |
| skewexp | cte:own | 50 | spl200 | 188 | 1 | 0.96 / 0.91 / 0.87 | 0.27 | 0.74 | +0.2 (0.5) | +0.3 (0.3) | -0.9 (0.9) | -0.1 (0.3) | 5007 |
| skewexp | cte:own | 67 | spl200 | 139 | 2 | 0.93 / 0.85 / 0.79 | 0.26 | 0.77 | +0.2 (0.5) | +0.3 (0.4) | -1.0 (0.9) | -0.0 (0.3) | 5005 |
| skewexp | cte:own | 100 | spl200 | 91 | 0 | 0.85 / 0.71 / 0.59 | 0.25 | 0.80 | +0.1 (0.5) | +0.2 (0.3) | -1.2 (1.1) | -0.2 (0.4) | 5004 |
| skewexp | cte:own | 200 | spl200 | 42 | 0 | 0.57 / 0.30 / 0.14 | 0.25 | 0.86 | -0.0 (0.4) | -0.0 (0.4) | -1.6 (1.6) | -0.4 (0.7) | 4995 |
