# Blood phase function: Gegenbauer kernel alpha = 1.7 against alpha = 0.49 in the correlation transfer (compare_cte_pf.py --stage alpha)

Both with g = 0.96 and mu_s = 35 /mm; 2 mm channel, 5 mm/s, beam weight w = 31.5 um. alpha 0.49: g2 = 0.9220, 4 pi p(180 deg) = 0.0106; alpha 1.7: g2 = 0.8951, 4 pi p(180 deg) = 0.0013.
Diffusive scaling <Omega^2> ~ 1 / (1 - g2) would give a ratio 0.744 at all gates. Backscatter ratio p(180 deg): 0.128.
Gates to 850 um: 900 um slab, N = 48, k to 0.16 /um; from 900 um: 2 mm slab, N = 32, k to 0.08 /um (alpha 0.49: the kernels of results_cte/wide, same settings).
Below the wall (2000 um) the rows are the static backdrop (blood at rest); the matched backdrop is the same above the wall.

| gate (um) | <Omega^2> ratio 1.7 / 0.49, Poiseuille | skewexp | signal G0 ratio | sqrt of the Poiseuille ratio (velocity scale) |
|---|---|---|---|---|
| 100 | 2.156 | 2.232 | 0.120 | 1.468 |
| 150 | 2.382 | 2.520 | 0.100 | 1.543 |
| 200 | 2.543 | 2.763 | 0.089 | 1.595 |
| 250 | 2.507 | 2.812 | 0.089 | 1.583 |
| 300 | 2.331 | 2.707 | 0.097 | 1.527 |
| 350 | 2.123 | 2.558 | 0.110 | 1.457 |
| 400 | 1.936 | 2.402 | 0.126 | 1.391 |
| 450 | 1.778 | 2.291 | 0.146 | 1.333 |
| 500 | 1.664 | 2.179 | 0.164 | 1.290 |
| 550 | 1.503 | 2.074 | 0.195 | 1.226 |
| 600 | 1.491 | 2.051 | 0.211 | 1.221 |
| 650 | 1.389 | 1.927 | 0.240 | 1.178 |
| 700 | 1.276 | 1.882 | 0.283 | 1.130 |
| 750 | 1.315 | 1.898 | 0.297 | 1.147 |
| 800 | 1.303 | 1.799 | 0.317 | 1.142 |
| 850 | 1.182 | 1.704 | 0.374 | 1.087 |
