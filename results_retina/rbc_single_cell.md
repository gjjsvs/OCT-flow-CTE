# Single red cell against the GK kernels (thin-screen / Rytov approximation)

Produced by rbc_single_cell.py (8 Dec 2026). Evans-Fung cell of Karlsson et al. 2005 (94 um^3), n_cell 1.406 in plasma 1.345 unless stated. g = mean cosine of the computed pattern (sin theta < 1); within 5/10/30 deg = share of the scattered power; b_half = distance at which the cell's screen correlation b (normalised autocorrelation of exp(i phi) - 1) falls to 0.5, along the flow (y) and across (x). GK rows: the kernels of the retina runs (g 0.98, cut 30 deg, retina_kernel.gk_screen with the runs' tissue index 1.38).

## Checks

- Cell volume 94.1 um^3 (Karlsson et al.: 94).
- Face-on, 632.8 nm, share of the scattered power per 1-deg bin from 0 to 20 deg: 0.167 0.340 0.213 0.042 0.015 0.072 0.071 0.024 0.002 0.010 0.011 0.003 0.003 0.005 0.003 0.001 0.002 0.003 0.001 0.000. Karlsson et al. Fig. 5 (FDTD and DDA, same cell): main lobe at 1-3 deg, zero near 4.5-5 deg, second lobe at 6-7 deg from the two thick rims, little beyond 10 deg. The thin screen has the same structure; its minimum and second lobe sit up to about 0.5 deg closer in (1-deg bins against samples of a density).

## 840 nm

| case | g | within 5 deg | within 10 deg | within 30 deg | b_half along the flow (um) | b_half across (um) |
|---|---|---|---|---|---|---|
| cell, face-on | 0.9928 | 0.763 | 0.941 | 0.992 | 2.59 | 2.59 |
| cell, edge-on, axis along the flow | 0.9755 | 0.461 | 0.784 | 0.963 | 1.06 | 3.26 |
| cell, edge-on, disc plane along the flow | 0.9755 | 0.461 | 0.784 | 0.963 | 3.26 | 1.06 |
| cell, random orientation, size +-10 % | 0.9874 | 0.665 | 0.876 | 0.984 | 2.00 | 2.00 |
| GK alpha 0.49 (runs) | 0.9800 | 0.788 | 0.895 | 0.971 | 3.64 | 3.64 |
| GK alpha 1.7 (runs) | 0.9800 | 0.322 | 0.699 | 0.980 | 1.04 | 1.04 |

## 1060 nm

| case | g | within 5 deg | within 10 deg | within 30 deg | b_half along the flow (um) | b_half across (um) |
|---|---|---|---|---|---|---|
| cell, face-on | 0.9886 | 0.720 | 0.847 | 0.987 | 2.59 | 2.59 |
| cell, edge-on, axis along the flow | 0.9729 | 0.375 | 0.712 | 0.955 | 1.09 | 3.32 |
| cell, edge-on, disc plane along the flow | 0.9729 | 0.375 | 0.712 | 0.955 | 3.32 | 1.09 |
| cell, random orientation, size +-10 % | 0.9837 | 0.570 | 0.822 | 0.978 | 2.01 | 2.01 |
| GK alpha 0.49 (runs) | 0.9800 | 0.788 | 0.895 | 0.971 | 4.60 | 4.60 |
| GK alpha 1.7 (runs) | 0.9800 | 0.322 | 0.699 | 0.980 | 1.32 | 1.32 |

## GK fits over 0.75-15 deg

Best alpha on the grid 0.49, 0.75, 1, 1.25, 1.5, 1.7, 2, 2.5, 3, 5 (gGK free for each alpha); rms error of the fit (log: of ln p; lin: of p relative to its 0.75 deg value) at selected alpha, and the mean cosine of the best fit. A fit on linear intensity is dominated by the forward core, one on log intensity by the tail. A single face-on cell has diffraction zeros in this range, so its log fits (errors near 1) carry no information on alpha.

| conditions | orientation | weighting | best alpha | its mean cosine | err 0.49 | err 1.0 | err 1.5 | err 1.7 | err 2.5 |
|---|---|---|---|---|---|---|---|---|---|
| 577 nm, buffer 1.33 (Hammer et al. 1998) | face-on | log | 0.75 | 0.9938 | 0.947 | 0.958 | 1.016 | 1.037 | 1.102 |
| 577 nm, buffer 1.33 (Hammer et al. 1998) | face-on | lin | 5 (edge of grid) | 0.9993 | 0.036 | 0.030 | 0.027 | 0.026 | 0.023 |
| 577 nm, buffer 1.33 (Hammer et al. 1998) | random orientation, size +-10 % | log | 0.49 | 0.9720 | 0.210 | 0.338 | 0.444 | 0.475 | 0.561 |
| 577 nm, buffer 1.33 (Hammer et al. 1998) | random orientation, size +-10 % | lin | 5 (edge of grid) | 0.9991 | 0.027 | 0.021 | 0.017 | 0.016 | 0.014 |
| 840 nm, plasma 1.345 | face-on | log | 0.49 | 0.9783 | 1.200 | 1.230 | 1.281 | 1.298 | 1.351 |
| 840 nm, plasma 1.345 | face-on | lin | 5 (edge of grid) | 0.9985 | 0.044 | 0.037 | 0.032 | 0.031 | 0.028 |
| 840 nm, plasma 1.345 | random orientation, size +-10 % | log | 0.75 | 0.9802 | 0.192 | 0.156 | 0.228 | 0.255 | 0.336 |
| 840 nm, plasma 1.345 | random orientation, size +-10 % | lin | 3 | 0.9974 | 0.028 | 0.020 | 0.016 | 0.015 | 0.014 |
| 1060 nm, plasma 1.345 | face-on | log | 1 | 0.9923 | 1.378 | 1.363 | 1.379 | 1.387 | 1.413 |
| 1060 nm, plasma 1.345 | face-on | lin | 5 (edge of grid) | 0.9977 | 0.049 | 0.041 | 0.036 | 0.035 | 0.031 |
| 1060 nm, plasma 1.345 | random orientation, size +-10 % | log | 0.75 | 0.9717 | 0.170 | 0.148 | 0.195 | 0.214 | 0.273 |
| 1060 nm, plasma 1.345 | random orientation, size +-10 % | lin | 3 | 0.9957 | 0.030 | 0.021 | 0.017 | 0.016 | 0.014 |
