# Layer-peeling flow retrieval with the EHF model (full structure function)

vcap = 20000 um/s, continuity prior sv = 2000 um/s, noise sg = 0.02, grid 17 + 16 golden steps

## Self-test (noise-free model data, first run medium, no prior)

µs = 10/mm, g = 0.98, layers 1-40: max |error| = 3108.9 um/s overall, 3108.9 um/s where the rate is measurable (35 layers)

## µs = 1/mm, g = 0.98

Error = v_est - v_true in % of v_max: median (rms) per regime band in mus z, (n layers)

| run | single | weak | gap | EHF small-angle | transport | first depth with abs error > 10% | time (s) |
|---|---|---|---|---|---|---|---|
| parax, corr | +3.5 (4.0) (8) | +10.9 (12.8) (21) | +15.9 (38.9) (171) | - | - | 0.160 mm | 95 |
| parax, indep | -0.3 (1.1) (8) | -0.1 (0.8) (21) | +0.5 (7.8) (171) | - | - | 0.750 mm | 92 |

## µs = 5/mm, g = 0.98

Error = v_est - v_true in % of v_max: median (rms) per regime band in mus z, (n layers)

| run | single | weak | gap | EHF small-angle | transport | first depth with abs error > 10% | time (s) |
|---|---|---|---|---|---|---|---|
| parax, corr | -1.0 (1.0) (1) | +4.0 (4.4) (4) | +8.2 (25.9) (44) | -74.6 (74.2) (150) | +91.3 (91.3) (1) | 0.090 mm | 106 |
| parax, indep | +0.1 (0.1) (1) | -1.2 (1.8) (4) | -12.0 (33.5) (44) | -42.3 (55.5) (150) | +99.8 (99.8) (1) | 0.110 mm | 104 |

## µs = 10/mm, g = 0.98

Error = v_est - v_true in % of v_max: median (rms) per regime band in mus z, (n layers)

| run | single | weak | gap | EHF small-angle | transport | first depth with abs error > 10% | time (s) |
|---|---|---|---|---|---|---|---|
| parax, corr | - | +1.0 (1.1) (2) | -4.4 (18.4) (22) | -33.3 (58.0) (75) | -52.6 (65.4) (101) | 0.070 mm | 114 |
| parax, indep | - | -1.4 (2.1) (2) | -5.2 (17.2) (22) | -30.8 (57.4) (75) | -56.1 (67.5) (101) | 0.060 mm | 116 |

## whole blood (µs = 35/mm, g = 0.96)

Error = v_est - v_true in % of v_max: median (rms) per regime band in mus z, (n layers)

| run | single | weak | gap | EHF small-angle | transport | first depth with abs error > 10% | time (s) |
|---|---|---|---|---|---|---|---|
| parax, corr | - | -0.5 (0.5) (1) | -1.1 (6.3) (13) | -4.3 (11.1) (14) | -12.5 (34.3) (92) | 0.055 mm | 61 |
| wide, corr | - | -0.5 (0.5) (1) | -1.4 (6.3) (13) | -5.9 (11.1) (14) | -34.7 (46.5) (92) | 0.055 mm | 61 |
| parax, indep | - | -0.5 (0.5) (1) | -2.1 (5.3) (13) | -4.8 (12.3) (14) | -14.1 (34.3) (92) | 0.060 mm | 63 |
| wide, indep | - | -0.5 (0.5) (1) | -1.7 (5.7) (13) | -5.4 (12.7) (14) | -36.7 (43.7) (92) | 0.060 mm | 60 |

