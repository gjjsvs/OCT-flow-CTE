# Power G(Z_g, 0) below the channel: model C against the gated MC (Claude, 4 Dec 2026)

Produced by `results_kernel/mus/power_match.py` (see its docstring). Power = Re G(Z_g, 0). The MC's G is a heterodyne efficiency (dimensionless: power returned into the detection mode per unit source power, integrated over the coherence gate). Model C and the EHF give G in EHF units, the MC quantity divided by the single-scattering factor mu_s p(pi) (lambda/n)^2 sigma_gate sqrt(2 pi) = 1.2360e-04 (blood, sigma_gate 1.715 um); model powers below are multiplied by it (as compare_legdiff.py, plot_thc_scan.py), no fitted factor. Bands: Z_g in mm, lower edge excluded; in brackets the relative standard error from the MC's 8 photon groups.

Check: MC G = mean of its groups to 1.5e-05 (relative to the peak).

## 1. MC power: backdrops against the matched run

| ratio | 0.30-1.00 | 1.00-1.50 | 1.50-2.00 | 2.00-2.50 | 2.50-3.00 | 3.00-4.00 | 4.00-5.00 | 5.00-6.00 |
|---|---|---|---|---|---|---|---|---|
| musb17.5 / matched | 1.000 (0.001) | 1.000 (0.003) | 0.999 (0.004) | 1.002 (0.004) | 1.026 (0.004) | 1.131 (0.004) | 1.352 (0.005) | 1.729 (0.006) |
| static / matched | 1.001 (0.001) | 1.000 (0.002) | 0.997 (0.004) | 1.009 (0.004) | 1.074 (0.004) | 1.263 (0.005) | 1.650 (0.006) | 2.256 (0.006) |

Above 2 mm the ratios must be 1 (paths with Z_g < 2 mm cannot reach the backdrop): this checks the normalisation and the error bars.

## 2. Direct model-C runs (theta_c 20 deg, 2^26 chains) against the MC at the true backdrop

| run / MC data | 0.30-1.00 | 1.00-1.50 | 1.50-2.00 | 2.00-2.50 | 2.50-3.00 | 3.00-4.00 | 4.00-5.00 | 5.00-6.00 |
|---|---|---|---|---|---|---|---|---|
| matched s2 / matched | 1.073 (0.001) | 1.036 (0.002) | 1.001 (0.003) | 0.974 (0.003) | 0.899 (0.003) | 0.860 (0.002) | 0.850 (0.004) | 0.785 (0.004) |
| matched s3 / matched | 1.074 (0.001) | 1.037 (0.002) | 0.989 (0.003) | 0.970 (0.003) | 0.937 (0.003) | 0.881 (0.002) | 0.841 (0.004) | 0.871 (0.004) |
| static s2 / static | 1.074 (0.001) | 1.019 (0.001) | 1.009 (0.002) | 1.014 (0.002) | 0.988 (0.001) |  |  |  |
| matched, leg diffusion + end delay (2^25) / matched | 1.136 (0.001) | 1.177 (0.002) | 1.148 (0.003) | 1.178 (0.003) | 1.131 (0.003) | 1.137 (0.002) | 1.154 (0.004) | 1.208 (0.004) |
| matched, leg diffusion only (2^25) / matched | 1.112 (0.001) | 1.131 (0.002) | 1.135 (0.003) | 1.116 (0.003) | 1.080 (0.003) | 1.149 (0.002) | 1.113 (0.004) | 1.147 (0.004) |

The same, normalised to the 1.5-2 mm band (the depth shape a fit with a free scale sees):

| run / MC data | 0.30-1.00 | 1.00-1.50 | 1.50-2.00 | 2.00-2.50 | 2.50-3.00 | 3.00-4.00 | 4.00-5.00 | 5.00-6.00 |
|---|---|---|---|---|---|---|---|---|
| matched s2 | 1.072 | 1.035 | 1.000 | 0.973 | 0.898 | 0.859 | 0.849 | 0.784 |
| matched s3 | 1.086 | 1.049 | 1.000 | 0.981 | 0.947 | 0.892 | 0.850 | 0.881 |
| static s2 | 1.064 | 1.010 | 1.000 | 1.005 | 0.979 |  |  |  |
| matched, leg diffusion + end delay (2^25) | 0.990 | 1.026 | 1.000 | 1.026 | 0.986 | 0.991 | 1.006 | 1.053 |
| matched, leg diffusion only (2^25) | 0.979 | 0.997 | 1.000 | 0.984 | 0.952 | 1.012 | 0.981 | 1.010 |

n = 1 share of the model-C power, G1(0) / G(0):

| run | 0.30-1.00 | 1.00-1.50 | 1.50-2.00 | 2.00-2.50 | 2.50-3.00 | 3.00-4.00 | 4.00-5.00 | 5.00-6.00 |
|---|---|---|---|---|---|---|---|---|
| matched s2 | 0.139 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | -0.000 | 0.000 |
| matched s3 | 0.139 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | -0.000 | 0.000 |
| static s2 | 0.139 | 0.001 | 0.000 | 0.000 | 0.000 |  |  |  |
| matched, leg diffusion + end delay (2^25) | 0.131 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | -0.000 | 0.000 |
| matched, leg diffusion only (2^25) | 0.134 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | -0.000 | 0.000 |

Direct model-C response, static run / matched run (independent chains below 2 mm), against the MC's:

| ratio | 0.30-1.00 | 1.00-1.50 | 1.50-2.00 | 2.00-2.50 | 2.50-3.00 |
|---|---|---|---|---|---|
| model C static s2 / matched s2 | 1.002 | 0.984 | 1.005 | 1.050 | 1.180 |
| model C static s2 / matched s3 | 1.001 | 0.983 | 1.018 | 1.055 | 1.133 |
| MC static / matched | 1.001 | 1.000 | 0.997 | 1.009 | 1.074 |

## 3. Chain noise of the wide power: six static libraries (2^22 chains each)

Wide power per chain at (35, 35)/mm, each library / the 2^26-chain seed-2 run (same normalisation expected):

| library | 1.50-2.00 | 2.00-2.25 | 2.25-2.50 | 2.50-2.75 | 2.75-3.00 |
|---|---|---|---|---|---|
| seed 2 | 1.024 | 1.043 | 0.773 | 0.978 | 1.285 |
| seed 8 | 0.964 | 0.927 | 0.924 | 1.103 | 1.016 |
| seed 9 | 1.023 | 0.860 | 1.206 | 0.927 | 0.932 |
| seed 10 | 0.980 | 1.035 | 0.832 | 0.839 | 0.728 |
| seed 11 | 1.061 | 0.882 | 1.030 | 0.950 | 0.904 |
| seed 12 | 0.995 | 0.912 | 1.076 | 1.254 | 0.864 |
| rel. sd of one library | 0.035 | 0.082 | 0.166 | 0.146 | 0.196 |
| rel. sd scaled to 2^26 chains | 0.009 | 0.021 | 0.041 | 0.037 | 0.049 |

The kernel model's mu_2 dependence: pooled ratio S0(35, mu_2) / S0(35, 35) per band, and the relative sd of that ratio between the six libraries (one library; divide by sqrt(6) for the pool):

| mu_2 (1/mm) | 1.50-2.00 | 2.00-2.25 | 2.25-2.50 | 2.50-2.75 | 2.75-3.00 |
|---|---|---|---|---|---|
| 0: pooled ratio (sd one library) | 1.000 (0.000) | 0.994 (0.002) | 0.959 (0.010) | 0.898 (0.024) | 0.859 (0.028) |
| 17.5: pooled ratio (sd one library) | 1.000 (0.000) | 0.997 (0.001) | 0.977 (0.006) | 0.943 (0.018) | 0.925 (0.015) |

## 4. Kernel model of the mu_2 fits (eleven pooled libraries) against the MC

Check at (35, 35)/mm: kernel-model power / direct static run, max over gates |ratio - 1| = 3.30e-14.

Power ratio model / MC data at each data set's own mu_2, and the same normalised to the 1.5-2 mm band:

| data (mu_2) | 0.30-1.00 | 1.00-1.50 | 1.50-2.00 | 2.00-2.25 | 2.25-2.50 | 2.50-2.75 | 2.75-3.00 |
|---|---|---|---|---|---|---|---|
| matched (0) | 1.074 (0.001) | 1.019 (0.002) | 1.006 (0.003) | 0.997 (0.005) | 0.999 (0.002) | 0.931 (0.005) | 0.957 (0.007) |
| musb17.5 (17.5) | 1.074 (0.001) | 1.019 (0.002) | 1.007 (0.003) | 0.999 (0.004) | 1.017 (0.003) | 0.964 (0.005) | 0.982 (0.005) |
| static (35) | 1.074 (0.001) | 1.019 (0.001) | 1.009 (0.002) | 1.003 (0.003) | 1.028 (0.003) | 0.979 (0.002) | 1.000 (0.003) |
| matched, / 1.5-2 mm band | 1.068 | 1.013 | 1.000 | 0.991 | 0.993 | 0.926 | 0.951 |
| musb17.5, / 1.5-2 mm band | 1.066 | 1.012 | 1.000 | 0.992 | 1.009 | 0.957 | 0.975 |
| static, / 1.5-2 mm band | 1.064 | 1.010 | 1.000 | 0.994 | 1.019 | 0.970 | 0.991 |

n = 1 share of the kernel-model power:

| mu_2 (1/mm) | 0.30-1.00 | 1.00-1.50 | 1.50-2.00 | 2.00-2.25 | 2.25-2.50 | 2.50-2.75 | 2.75-3.00 |
|---|---|---|---|---|---|---|---|
| 0 | 0.139 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 17.5 | 0.139 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 35 | 0.139 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |

Response to mu_2, power at mu_2 / power at 0, kernel model against the MC (MC: backdrop run / matched run):

| ratio | 0.30-1.00 | 1.00-1.50 | 1.50-2.00 | 2.00-2.25 | 2.25-2.50 | 2.50-2.75 | 2.75-3.00 |
|---|---|---|---|---|---|---|---|
| kernel model 17.5 / 0 | 1.000 | 1.000 | 1.000 | 1.004 | 1.020 | 1.045 | 1.074 |
| MC musb17.5 / matched | 1.000 (0.001) | 1.000 (0.003) | 0.999 (0.004) | 1.002 (0.007) | 1.002 (0.004) | 1.009 (0.007) | 1.047 (0.008) |
|   excess (model / MC) - 1 | -0.000 | -0.000 | 0.001 | 0.002 | 0.018 | 0.035 | 0.026 |
| kernel model 35 / 0 | 1.000 | 1.000 | 1.000 | 1.010 | 1.045 | 1.102 | 1.155 |
| MC static / matched | 1.001 (0.001) | 1.000 (0.002) | 0.997 (0.004) | 1.004 (0.006) | 1.015 (0.004) | 1.049 (0.005) | 1.106 (0.007) |
|   excess (model / MC) - 1 | -0.001 | -0.000 | 0.003 | 0.005 | 0.030 | 0.051 | 0.045 |

## 5. mu_2 from the power shape alone (scale free, MC noise only, mu_1 = 35/mm)

Grid 0-35/mm in steps of 1.75; best mu_2 by a parabola through the three lowest grid points (extrapolated when the minimum lies on the edge), sigma from the curvature (chi2 + 1). Per-gate MC noise from the 8 photon groups.

| data (true mu_2) | window (mm) | best mu_2 | sigma | sigma x sqrt(chi2/n) | chi2/n at best grid point | chi2/n at true mu_2 | n |
|---|---|---|---|---|---|---|---|
| matched (0) | 1.5-3.0 | 8.7 | 1.1 | 8.0 | 58.72 | 60.65 | 30 |
| matched (0) | 1.0-3.0 | 13.1 | 0.9 | 6.5 | 50.01 | 54.37 | 40 |
| matched (0) | 0.5-3.0 | 36.5 | 0.8 | 9.1 | 124.01 | 157.12 | 50 |
| matched (0) | 2.0-3.0 | 2.7 | 1.5 | 12.6 | 73.28 | 73.41 | 20 |
| musb17.5 (17.5) | 1.5-3.0 | 24.5 | 1.0 | 6.5 | 46.14 | 48.03 | 30 |
| musb17.5 (17.5) | 1.0-3.0 | 26.0 | 0.9 | 5.3 | 37.42 | 39.79 | 40 |
| musb17.5 (17.5) | 0.5-3.0 | 46.4 | 0.9 | 8.8 | 102.79 | 121.64 | 50 |
| musb17.5 (17.5) | 2.0-3.0 | 24.4 | 1.5 | 9.8 | 45.02 | 46.27 | 20 |
| static (35) | 1.5-3.0 | 34.6 | 0.8 | 5.6 | 52.49 | 52.49 | 30 |
| static (35) | 1.0-3.0 | 36.0 | 0.7 | 4.7 | 43.33 | 43.33 | 40 |
| static (35) | 0.5-3.0 | 54.3 | 0.8 | 8.5 | 125.04 | 125.04 | 50 |
| static (35) | 2.0-3.0 | 36.6 | 1.1 | 7.7 | 53.37 | 53.37 | 20 |

(run time 65 s)
