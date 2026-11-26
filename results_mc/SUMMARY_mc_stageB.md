# Stage B (3D): screens (A), continuous paraxial (P), exact kinematics (X)

Same medium throughout (Gaussian index correlation, g as listed). A = split-step physics (checked against
EHF 3D); P/A = effect of the 10 um layering (plane moving with the last layer velocity); X/P = effect of exact
3D kinematics (rotation at fixed |k|, path-length scattering, upward light, fluence weighting).
Rates: 1/τ at the 1/e crossing of |g|; medians per regime band. Photons deeper than zstop are dropped, so
X lacks light returning from below zstop; this biases the planes just above zstop (use --zstop to test).

## µs = 1/mm, g = 0.98

- P: 1000000 photons per population, 20 s, events/photon 2.0, leaving through top 0.000, bottom (z > 2000 um) 1.000, side 0.0000, capped 0.0e+00
- X: 1000000 photons per population, 18 s, events/photon 2.0, leaving through top 0.000, bottom (z > 2000 um) 1.000, side 0.0000, capped 0.0e+00

| band | µs z | rate A/EHF | rate P/A | rate X/P | rate X/A | power P/A | power X/P |
|---|---|---|---|---|---|---|---|
| single | 0-0.09 | - | - | - | - | 1.001 | 1.000 |
| weak | 0.09-0.3 | 0.998 | 1.030 | 1.000 | 1.030 | 1.000 | 1.000 |
| gap | 0.3-2 | 1.000 | 1.003 | 0.999 | 1.001 | 1.002 | 0.999 |

| z (µm) | µs z | EHF 3D | A | P | X | X/A | rms angle P | rms angle X |
|---|---|---|---|---|---|---|---|---|
| 100 | 0.10 | nan | nan | nan | nan | nan | 0.064 | 0.064 |
| 200 | 0.20 | 68 | 68 | 70 | 70 | 1.030 | 0.090 | 0.091 |
| 500 | 0.50 | 151 | 151 | 153 | 153 | 1.014 | 0.142 | 0.143 |
| 1000 | 1.00 | 181 | 181 | 181 | 181 | 0.999 | 0.200 | 0.203 |
| 1500 | 1.50 | 164 | 165 | 165 | 165 | 1.000 | 0.245 | 0.249 |
| 1900 | 1.90 | 54 | 55 | 52 | 52 | 0.954 | 0.276 | 0.280 |
| 2000 | 2.00 | nan | nan | nan | nan | nan | 0.283 | 0.287 |

## µs = 5/mm, g = 0.98

- P: 1000000 photons per population, 8 s, events/photon 10.0, leaving through top 0.000, bottom (z > 2000 um) 1.000, side 0.0000, capped 0.0e+00
- X: 1000000 photons per population, 11 s, events/photon 11.9, leaving through top 0.009, bottom (z > 2000 um) 0.982, side 0.0090, capped 0.0e+00

| band | µs z | rate A/EHF | rate P/A | rate X/P | rate X/A | power P/A | power X/P |
|---|---|---|---|---|---|---|---|
| weak | 0.09-0.3 | - | - | - | - | 0.998 | 1.006 |
| gap | 0.3-2.5 | 1.002 | 1.048 | 0.995 | 1.042 | 0.999 | 1.010 |
| EHF small-angle | 2.5-10 | 0.998 | 1.011 | 0.991 | 0.999 | 0.999 | 1.041 |
| transport | 10-10 | 1.001 | 1.012 | 0.969 | 0.981 | 1.000 | 1.074 |

| z (µm) | µs z | EHF 3D | A | P | X | X/A | rms angle P | rms angle X |
|---|---|---|---|---|---|---|---|---|
| 100 | 0.50 | 62 | 61 | 69 | 71 | 1.154 | 0.142 | 0.184 |
| 200 | 1.00 | 272 | 273 | 297 | 299 | 1.096 | 0.200 | 0.237 |
| 500 | 2.50 | 730 | 727 | 751 | 743 | 1.022 | 0.316 | 0.352 |
| 1000 | 5.00 | 2527 | 2519 | 2533 | 2498 | 0.992 | 0.447 | 0.491 |
| 1500 | 7.50 | 2656 | 2653 | 2674 | 2663 | 1.004 | 0.548 | 0.583 |
| 1900 | 9.50 | 7304 | 7310 | 7410 | 7234 | 0.990 | 0.617 | 0.622 |
| 2000 | 10.00 | 9518 | 9526 | 9640 | 9341 | 0.981 | 0.633 | 0.617 |

## µs = 10/mm, g = 0.98

- P: 1000000 photons per population, 8 s, events/photon 20.0, leaving through top 0.000, bottom (z > 2000 um) 1.000, side 0.0000, capped 0.0e+00
- X: 1000000 photons per population, 18 s, events/photon 30.5, leaving through top 0.068, bottom (z > 2000 um) 0.905, side 0.0268, capped 0.0e+00

| band | µs z | rate A/EHF | rate P/A | rate X/P | rate X/A | power P/A | power X/P |
|---|---|---|---|---|---|---|---|
| weak | 0.09-0.3 | - | - | - | - | 1.001 | 1.009 |
| gap | 0.3-2.5 | 1.001 | 1.071 | 0.997 | 1.068 | 1.000 | 1.018 |
| EHF small-angle | 2.5-10 | 0.999 | 1.009 | 0.980 | 0.989 | 1.001 | 1.041 |
| transport | 10-20 | 1.000 | 1.002 | 0.960 | 0.962 | 1.000 | 1.129 |

| z (µm) | µs z | EHF 3D | A | P | X | X/A | rms angle P | rms angle X |
|---|---|---|---|---|---|---|---|---|
| 100 | 1.00 | 232 | 232 | 259 | 264 | 1.139 | 0.200 | 0.350 |
| 200 | 2.00 | 637 | 639 | 671 | 663 | 1.039 | 0.283 | 0.409 |
| 500 | 5.00 | 2598 | 2595 | 2632 | 2592 | 0.999 | 0.447 | 0.552 |
| 1000 | 10.00 | 5277 | 5269 | 5279 | 5070 | 0.962 | 0.633 | 0.688 |
| 1500 | 15.00 | 4299 | 4297 | 4306 | 4264 | 0.992 | 0.775 | 0.740 |
| 1900 | 19.00 | 10773 | 10777 | 10925 | 10106 | 0.938 | 0.872 | 0.743 |
| 2000 | 20.00 | 14026 | 14030 | 14211 | 12586 | 0.897 | 0.895 | 0.720 |

## whole blood (µs = 35/mm, g = 0.96)

- P: 1000000 photons per population, 5 s, events/photon 21.0, leaving through top 0.000, bottom (z > 600 um) 1.000, side 0.0000, capped 0.0e+00
- X: 1000000 photons per population, 24 s, events/photon 42.3, leaving through top 0.249, bottom (z > 600 um) 0.751, side 0.0000, capped 0.0e+00

| band | µs z | rate A/EHF | rate P/A | rate X/P | rate X/A | power P/A | power X/P |
|---|---|---|---|---|---|---|---|
| gap | 0.3-2.5 | 0.999 | 1.090 | 1.019 | 1.101 | 1.000 | 1.093 |
| EHF small-angle | 2.5-5 | 1.000 | 1.040 | 0.965 | 1.004 | 1.001 | 1.087 |
| transport | 5-21 | 1.000 | 1.009 | 0.831 | 0.838 | 1.001 | 1.256 |

| z (µm) | µs z | EHF 3D | A | P | X | X/A | rms angle P | rms angle X |
|---|---|---|---|---|---|---|---|---|
| 30 | 1.05 | 123 | 123 | 152 | 159 | 1.287 | 0.290 | 0.542 |
| 60 | 2.10 | 433 | 432 | 468 | 465 | 1.076 | 0.410 | 0.611 |
| 150 | 5.25 | 1688 | 1688 | 1737 | 1666 | 0.987 | 0.648 | 0.731 |
| 300 | 10.50 | 4999 | 4996 | 5057 | 4494 | 0.900 | 0.916 | 0.793 |
| 450 | 15.75 | 8601 | 8600 | 8659 | 6666 | 0.775 | 1.122 | 0.804 |
| 570 | 19.95 | 11221 | 11219 | 11279 | 7643 | 0.681 | 1.263 | 0.788 |
| 600 | 21.00 | 11822 | 11820 | 11877 | 7657 | 0.648 | 1.296 | 0.753 |
