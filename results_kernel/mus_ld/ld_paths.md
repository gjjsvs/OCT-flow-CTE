# Path below the 2 mm wall of the scores at 2-3 mm that pass through the backdrop (leg-diffusion libraries)

Produced by `results_kernel/mus_ld/ld_moments.py --paths` (see its docstring). Six libraries (seeds 2, 8-12), scores with n_2 > 0 (a vertex, or a leg's deepest point, below 2 mm), weighted by W. l_2: mid-leg length below 2 mm, straight between vertices (the dressed in / out legs are not counted). k: expected number of kicks below 2 mm, nsub l_2 / l per leg.

| band (mm) | weight share through the backdrop | l_2 (mm), W-quantiles 0.1 / 0.25 / 0.5 / 0.75 / 0.9 | k, W-quantiles | W-mean of l_2 (mm) |
|---|---|---|---|---|
| 2-2.5 | 0.006 | 0.03 / 0.08 / 0.16 / 0.28 / 0.43 | 1.4 / 4.4 / 10.1 / 14.7 / 20.9 | 0.20 |
| 2.5-3 | 0.092 | 0.11 / 0.23 / 0.48 / 0.66 / 0.94 | 5.5 / 10.1 / 16.0 / 25.0 / 33.7 | 0.47 |
| 2-3 | 0.040 | 0.09 / 0.23 / 0.41 / 0.61 / 0.91 | 4.5 / 10.0 / 14.7 / 24.0 / 33.2 | 0.45 |

Variance factor of the band power if the kicks below 2 mm were reweighted from 35/mm to mu_2 = rho 35/mm, Sum W^2 c^k / Sum W^2 over all scores of the band (scores above the wall: factor 1); per score, not per chain, and kicks only (the wide events and X'/X add their own, smaller factors):

| band (mm) | mu_2 = 26.25/mm (c = 1.067) | mu_2 = 17.5/mm (c = 1.333) | mu_2 = 8.75/mm (c = 2.286) |
|---|---|---|---|
| 2-2.5 | 1 | 1.64 | 4.32e+15 |
| 2.5-3 | 1.62 | 2.51e+06 | 2.14e+36 |
| 2-3 | 1.19 | 7.52e+05 | 6.4e+35 |
