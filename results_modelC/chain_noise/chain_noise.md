# Chain noise of model C: anatomy (blood, theta_c 20 deg, matched backdrop, gates to 3 mm)

Library: results_modelC/deep_blood/paths/paths_blood_th20_n26.npz (2^22 chains, seed 2, pruned to 99.9 % per bin). chi2 per point = noise variance of |g| / data noise variance sigma(Z)^2, mean over lags 1-26 and the gates of the band.

## Predicted from the library vs measured

| band | level, predicted | level, measured (two seeds, fwd_chain_conv) |
|---|---|---|
| 0.3-1 mm | 2.84 | 3.29 |
| 1-1.6 mm | 10.65 | 7.09 |
| 1.6-2 mm | 11.40 | 18.10 |
| 2-2.5 mm | 11.17 | 30.30 |
| 2.5-3 mm | 19.34 | 13.40 |

| band | v-dependence, synthetic step, predicted | measured (two halves, lib_noise_check) | generic-fit step, predicted |
|---|---|---|---|
| 0.5-1 mm | 0.01 | 0.01 | 0.01 |
| 1-1.5 mm | 1.70 | 1.46 | 0.81 |
| 1.5-2 mm | 9.14 | 13.68 | 3.24 |
| 2-2.5 mm | 4.40 | 8.30 | 4.41 |
| 2.5-3 mm | 21.70 | 30.34 | 9.17 |

## Heavy tails per band and order class (chain sums; the v-dependence at the 1/e lag, generic-fit step)

| band | class | scores | chains m | ESS (tau 0) | ESS / m | top 0.1 % / 1 %: share of Sum w | of Sum w^2 | v-dep.: chains m | top 0.1 % / 1 % share of Sum delta^2 | chains with half of Sum delta^2 |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.3-1 mm | all | 4183859 | 1835697 | 12570 | 0.007 | 0.251 / 0.560 | 0.886 / 0.991 | 1835697 | 0.980 / 0.999 | 5 |
| 0.3-1 mm | n=2 | 1561734 | 1561734 | 17704 | 0.011 | 0.231 / 0.445 | 0.887 / 0.984 | 1561734 | 0.909 / 0.986 | 98 |
| 0.3-1 mm | n=3 | 1135952 | 1135952 | 5042 | 0.004 | 0.310 / 0.609 | 0.925 / 0.995 | 1135952 | 0.994 / 1.000 | 1 |
| 0.3-1 mm | n>=4 | 1486173 | 767825 | 3372 | 0.004 | 0.314 / 0.663 | 0.908 / 0.993 | 767825 | 0.969 / 0.999 | 5 |
| 1-1.5 mm | all | 3859135 | 1511400 | 1045 | 0.001 | 0.503 / 0.782 | 0.990 / 0.999 | 1511400 | 0.996 / 1.000 | 4 |
| 1-1.5 mm | n=2 | 469482 | 469482 | 7295 | 0.016 | 0.189 / 0.393 | 0.877 / 0.987 | 469482 | 0.905 / 0.987 | 50 |
| 1-1.5 mm | n=3 | 658907 | 658907 | 1300 | 0.002 | 0.285 / 0.551 | 0.976 / 0.998 | 658907 | 0.981 / 0.998 | 3 |
| 1-1.5 mm | n>=4 | 2730746 | 1146933 | 988 | 0.001 | 0.482 / 0.769 | 0.987 / 0.999 | 1146933 | 0.995 / 1.000 | 4 |
| 1.5-2 mm | all | 3313756 | 1247580 | 510 | 0.000 | 0.580 / 0.841 | 0.995 / 1.000 | 1247580 | 0.999 / 1.000 | 2 |
| 1.5-2 mm | n=2 | 42554 | 42554 | 1309 | 0.031 | 0.136 / 0.346 | 0.761 / 0.958 | 42554 | 0.564 / 0.891 | 29 |
| 1.5-2 mm | n=3 | 156349 | 156349 | 353 | 0.002 | 0.288 / 0.511 | 0.980 / 0.997 | 156349 | 0.989 / 0.999 | 1 |
| 1.5-2 mm | n>=4 | 3114853 | 1180734 | 509 | 0.000 | 0.575 / 0.837 | 0.994 / 1.000 | 1180734 | 0.999 / 1.000 | 2 |
| 2-2.5 mm | all | 2034154 | 776598 | 263 | 0.000 | 0.589 / 0.850 | 0.995 / 1.000 | 776598 | 0.996 / 1.000 | 3 |
| 2-2.5 mm | n=2 | 405 | 405 | 70 | 0.172 | 0.053 / 0.203 | 0.194 / 0.594 | 405 | 0.186 / 0.697 | 3 |
| 2-2.5 mm | n=3 | 5181 | 5181 | 160 | 0.031 | 0.145 / 0.386 | 0.719 / 0.949 | 5181 | 0.839 / 0.974 | 2 |
| 2-2.5 mm | n>=4 | 2028568 | 774605 | 263 | 0.000 | 0.589 / 0.850 | 0.995 / 1.000 | 774605 | 0.996 / 1.000 | 3 |
| 2.5-3 mm | all | 761091 | 302955 | 104 | 0.000 | 0.643 / 0.868 | 0.996 / 1.000 | 302955 | 0.996 / 1.000 | 5 |
| 2.5-3 mm | n=3 | 4 | 4 | 4 | 0.940 | 0.316 / 0.316 | 0.375 / 0.375 | 4 | 0.954 / 0.954 | 1 |
| 2.5-3 mm | n>=4 | 761087 | 302954 | 104 | 0.000 | 0.643 / 0.868 | 0.996 / 1.000 | 302954 | 0.996 / 1.000 | 5 |

Largest single-chain share of the v-dependence variance at one gate (1/e lag), band max / median: 0.3-1 mm 0.82 / 0.36, 1-1.5 mm 0.81 / 0.46, 1.5-2 mm 0.92 / 0.63, 2-2.5 mm 0.66 / 0.43, 2.5-3 mm 0.70 / 0.49

## Fresh CPU chains (262144 chains, seeds 11, 12, 13, 14, last leg resampled M = 8 times)

Gain = variance of the analog scores / variance with the last leg integrated (sum over chains of squared chain-bin sums, deviations from the mean). "ideal": finite-M residual removed (exact integration of the last leg); "M as run": the resampling estimator itself, residual kept. Per-seed range in brackets (4 seeds).

| band | Sum W fresh / library (per chain), per seed | Sum W cond / orig | gain W, ideal | gain W, M as run | v-dep. lag | gain delta, ideal |
|---|---|---|---|---|---|---|
| 0.3-1 mm | 0.85 / 0.96 / 1.06 / 1.00 | 1.066 | 17.0 (12.3-19) | 3.4 (2.6-4) | 190 us | 20.5 (4.9-50) |
| 1-1.5 mm | 1.61 / 0.71 / 0.79 / 0.82 | 0.915 | 132.5 (6.2-670) | 17.3 (0.6-117) | 130 us | 174.0 (1.7-1116) |
| 1.5-2 mm | 0.78 / 1.11 / 2.70 / 0.69 | 0.800 | 116.4 (2.4-200) | 26.5 (1.1-33) | 130 us | 433.7 (1.3-3210) |
| 2-2.5 mm | 1.93 / 1.01 / 1.06 / 0.60 | 0.952 | 15.9 (3.0-32) | 3.2 (0.5-6) | 117 us | 16.0 (1.0-79) |
| 2.5-3 mm | 0.93 / 0.54 / 0.60 / 0.44 | 1.239 | 2.8 (0.5-13) | 0.6 (0.1-8) | 117 us | 4.1 (0.2-123) |

## Factor decomposition of the scores (fresh chains): W = p(cup) X(z1, zn, d) / (f(z1) p(pi))

Spread of each factor in decades (0.1-99.9 percentiles; X over the scores with X > 0). X is the kappa quadrature of the beam overlap; at large d it rounds to tiny values of either sign (share of scores with X <= 0 and their share of Sum |W| listed).

| band | scores | decades W (> 0) | decades 1/f | decades p | decades X (> 0) | X <= 0: share of scores / of Sum abs W | top 1 % of W: share of Sum W | median d all / top 1 % (um) | median z1 all / top | median zn all / top | median p/p(pi) all / top | median X / band median X, top 1 % |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.3-1 mm | 482704 | 9.5 | 0.79 | 2.2 | 8.7 | 0.075 / 6.9e-06 | 0.664 | 300 / 73 | 221 / 328 | 495 / 307 | 1.6 / 25.2 | 154.1 |
| 1-1.5 mm | 475548 | 8.6 | 0.87 | 2.2 | 7.8 | 0.036 / 2.4e-05 | 0.868 | 612 / 201 | 368 / 484 | 919 / 532 | 1.9 / 34.9 | 171.6 |
| 1.5-2 mm | 550131 | 8.3 | 0.89 | 2.2 | 7.8 | 0.021 / 7.5e-05 | 0.948 | 818 / 263 | 511 / 488 | 1224 / 629 | 2.1 / 23.8 | 900.0 |
| 2-2.5 mm | 467117 | 8.6 | 0.89 | 2.2 | 8.1 | 0.019 / 8.5e-04 | 0.942 | 1216 / 289 | 489 / 456 | 1267 / 650 | 2.5 / 18.5 | 3348.1 |
| 2.5-3 mm | 323258 | 8.9 | 0.89 | 2.2 | 8.5 | 0.021 / 6.8e-03 | 0.955 | 1685 / 317 | 435 / 420 | 1168 / 661 | 2.7 / 14.4 | 20307.1 |

## Where Sum W^2 sits (fresh chains): scores whose last vertex is near the beam axis (d) and shallow (zn)

| band | max W / mean W | largest score: share of Sum W^2 | share of scores: d < 100 um / zn < 300 um / both | share of Sum W^2: d < 100 um / zn < 300 um / both | share of Sum W^2 with final turn < 40 deg |
|---|---|---|---|---|---|
| 0.3-1 mm | 2665 | 0.053 | 0.1588 / 0.195 / 0.0068 | 0.976 / 0.917 / 0.898 | 0.891 |
| 1-1.5 mm | 56895 | 0.673 | 0.0631 / 0.093 / 0.0003 | 0.987 / 0.976 / 0.967 | 0.982 |
| 1.5-2 mm | 166662 | 0.901 | 0.0478 / 0.067 / 0.0002 | 0.997 / 0.997 / 0.995 | 0.998 |
| 2-2.5 mm | 32586 | 0.399 | 0.0047 / 0.068 / 0.0001 | 0.920 / 0.898 / 0.855 | 0.966 |
| 2.5-3 mm | 14485 | 0.168 | 0.0020 / 0.079 / 0.0001 | 0.840 / 0.603 / 0.506 | 0.505 |
