# Global flow inversion from whole g(τ) curves (Claude, 24 Nov 2026)

Data: stage C Monte Carlo (results_mcC*, exact kinematics), every 5th plane, all 26 lags. Model: paraxial 3D EHF, plane velocity v(Z).
v(z): clamped cubic B-spline, 10 inner knots, v = 0 at the wall(s); weak second-difference penalty; Levenberg-Marquardt with depth continuation
(shallow third, two thirds, all planes) from a one-parameter starting shape. Noise: MC scatter from Im g plus a 0.005 floor.

Error = v_est - v_true in % of v_max = 5 mm/s: median (rms) per band in µs z.

| data | model | µs z < 2.5 | 2.5-10 | > 10 | chi2/n fit | chi2/n true v | chi2/n true v - 1 mm/s |
|---|---|---|---|---|---|---|---|
| PS µs=5, EHF-real synthetic + noise 0.01 | EHF real | -0.4 (0.4) | -0.3 (0.4) | - | 0.79 | 0.80 | 5.99 |
| PS µs=1 MC (Mie) | EHF real | -0.0 (0.1) | - | - | 0.01 | 0.02 | 124.34 |
| PS µs=5 MC (Mie) | EHF real | -1.7 (1.8) | -1.0 (1.9) | - | 1.70 | 3.99 | 42.26 |
| PS µs=10 MC (Mie) | EHF real | -6.1 (6.0) | -7.9 (7.6) | +8.1 (30.5) | 26.88 | 26.75 | 68.74 |
| blood MC (GK α=1) | EHF real α=1 | -2.5 (2.5) | -3.0 (3.1) | -8.3 (9.5) | 1.82 | 35.14 | 33.34 |
| blood MC (GK α=0.49) | EHF real α=0.49 | -3.4 (3.5) | -3.7 (3.6) | -5.5 (6.4) | 1.27 | 9.40 | 10.25 |
| PS µs=5 MC paraxial Gaussian | EHF Gaussian | -0.0 (0.0) | -0.1 (0.1) | - | 0.01 | 0.01 | 38.75 |
| PS µs=5 MC (Mie) | EHF Gaussian (old) | -1.8 (2.1) | -30.2 (29.7) | - | 27.04 | 341.87 | 346.89 |
| blood MC (GK α=1) | EHF Gaussian (old) | +0.6 (1.2) | -8.6 (11.2) | -61.9 (65.9) | 3.58 | 358.24 | 331.14 |
| blood MC (GK α=0.49) | EHF real α=1 (mismatch) | +2.9 (3.1) | -6.8 (9.7) | -51.6 (53.6) | 4.84 | 360.79 | 334.40 |
