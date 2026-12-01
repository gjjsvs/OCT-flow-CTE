# Model C forward accuracy against the number of chains (blood, theta_c 20 deg, matched backdrop)

Model C at the true profile (n = 1 term from results_modelC/deep6_blood/n1_blood_th20.npz plus the wide part of the first N chains) against the gated MC results_mcG12/mcC_GX_blood_zg6000_cap15.npz. Seeds [2, 3]; chain counts found: 2^22 (seed 2), 2^26 (seed 2/3).

Band values over the gates in each band: rate ratio C / MC (geometric mean), signal ratio C / MC (mean), plane-to-plane scatter of the rate ratio (sd of its log), chi2 per point of |g| against the MC data with the data noise sigma(Z) of the fits (1 = data noise only).


Rate ratio C / MC:

| seed, N | 0.3-1.0 mm | 1.0-1.6 mm | 1.6-2.0 mm | 2.0-2.5 mm | 2.5-3.0 mm | 3.0-4.0 mm | 4.0-5.0 mm | 5.0-6.0 mm |
|---|---|---|---|---|---|---|---|---|
| 2, 2^22 | 0.982 | 0.996 | 1.012 | 1.090 | 1.055 | 1.053 | 1.061 | 0.946 |
| 2, 2^26 | 0.981 | 0.995 | 1.020 | 1.073 | 1.058 | 1.084 | 1.121 | 0.980 |
| 3, 2^26 | 0.985 | 0.998 | 1.019 | 1.057 | 1.089 | 1.068 | 1.042 | 1.049 |

Signal ratio C / MC:

| seed, N | 0.3-1.0 mm | 1.0-1.6 mm | 1.6-2.0 mm | 2.0-2.5 mm | 2.5-3.0 mm | 3.0-4.0 mm | 4.0-5.0 mm | 5.0-6.0 mm |
|---|---|---|---|---|---|---|---|---|
| 2, 2^22 | 1.083 | 1.006 | 1.055 | 1.046 | 0.931 | 0.877 | 0.927 | 1.366 |
| 2, 2^26 | 1.077 | 1.037 | 0.996 | 0.985 | 0.892 | 0.861 | 0.835 | 0.807 |
| 3, 2^26 | 1.080 | 1.031 | 0.985 | 0.966 | 0.943 | 0.887 | 0.849 | 0.872 |

Plane-to-plane scatter of the rate ratio (sd of log):

| seed, N | 0.3-1.0 mm | 1.0-1.6 mm | 1.6-2.0 mm | 2.0-2.5 mm | 2.5-3.0 mm | 3.0-4.0 mm | 4.0-5.0 mm | 5.0-6.0 mm |
|---|---|---|---|---|---|---|---|---|
| 2, 2^22 | 0.047 | 0.058 | 0.101 | 0.161 | 0.142 | 0.194 | 0.301 | 0.409 |
| 2, 2^26 | 0.014 | 0.022 | 0.025 | 0.032 | 0.041 | 0.070 | 0.113 | 0.151 |
| 3, 2^26 | 0.014 | 0.027 | 0.030 | 0.033 | 0.055 | 0.065 | 0.090 | 0.163 |

chi2 per point against the MC data:

| seed, N | 0.3-1.0 mm | 1.0-1.6 mm | 1.6-2.0 mm | 2.0-2.5 mm | 2.5-3.0 mm | 3.0-4.0 mm | 4.0-5.0 mm | 5.0-6.0 mm |
|---|---|---|---|---|---|---|---|---|
| 2, 2^22 | 5.48 | 8.16 | 15.72 | 33.30 | 26.94 | 33.52 | 38.40 | 33.84 |
| 2, 2^26 | 1.52 | 1.94 | 2.72 | 7.69 | 6.22 | 12.20 | 13.37 | 5.88 |
| 3, 2^26 | 1.44 | 2.70 | 2.83 | 6.16 | 11.60 | 8.30 | 6.57 | 11.02 |

Chain noise of one estimate, chi2 per point (half the seed 2 - seed 3 difference):

| seed, N | 0.3-1.0 mm | 1.0-1.6 mm | 1.6-2.0 mm | 2.0-2.5 mm | 2.5-3.0 mm | 3.0-4.0 mm | 4.0-5.0 mm | 5.0-6.0 mm |
|---|---|---|---|---|---|---|---|---|
| 2^26 | 0.17 | 0.88 | 1.13 | 1.06 | 3.01 | 4.85 | 5.85 | 6.67 |
