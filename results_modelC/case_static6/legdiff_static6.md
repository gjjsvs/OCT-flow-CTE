# Static backdrop to 6 mm with narrow-angle transport in model C, against the gated MC (Claude, 4 Dec 2026)

Produced by `results_modelC/case_static6/legdiff_static6.py` (see its docstring). theta_c 20 deg. Bands Z_g in mm (lower edge excluded). In brackets: the MC's standard error from its 8 photon groups; the model's chain noise is not included (about 2-8 % per band in power and 1.5-7 % in rate below 2 mm for one 2^26-chain run, about 1.4 times more for the 2^25-chain leg-diffusion runs).

Model power on the MC scale: G_C x 1.2360e-04. Chains per run: matched, straight, s2 2^26; matched, straight, s3 2^26; matched, leg diff + end delay 2^25; static, straight (to 3 mm) 2^26; static, leg diff + end delay 2^25.

## Power C / MC (absolute)

| run | 0.3-1.0 | 1.0-1.5 | 1.5-2.0 | 2.0-2.5 | 2.5-3.0 | 3.0-4.0 | 4.0-5.0 | 5.0-6.0 |
|---|---|---|---|---|---|---|---|---|
| matched, straight, s2 | 1.080 | 1.032 | 0.998 | 0.973 | 0.903 | 0.852 | 0.854 | 0.786 |
| matched, straight, s3 | 1.080 | 1.030 | 0.986 | 0.967 | 0.933 | 0.885 | 0.843 | 0.879 |
| matched, leg diff + end delay | 1.178 | 1.172 | 1.146 | 1.179 | 1.125 | 1.144 | 1.149 | 1.208 |
| static, straight (to 3 mm) | 1.083 | 1.017 | 1.009 | 1.018 | 0.987 |  |  |  |
| static, leg diff + end delay | 1.168 | 1.186 | 1.205 | 1.193 | 1.199 | 1.137 | 1.174 | 1.164 |

## Power C / MC, depth shape (normalised to the 1.5-2 mm band)

| run | 0.3-1.0 | 1.0-1.5 | 1.5-2.0 | 2.0-2.5 | 2.5-3.0 | 3.0-4.0 | 4.0-5.0 | 5.0-6.0 |
|---|---|---|---|---|---|---|---|---|
| matched, straight, s2 | 1.082 | 1.034 | 1.000 | 0.974 | 0.904 | 0.854 | 0.856 | 0.787 |
| matched, straight, s3 | 1.096 | 1.045 | 1.000 | 0.981 | 0.946 | 0.897 | 0.854 | 0.891 |
| matched, leg diff + end delay | 1.027 | 1.022 | 1.000 | 1.028 | 0.982 | 0.998 | 1.002 | 1.054 |
| static, straight (to 3 mm) | 1.073 | 1.007 | 1.000 | 1.008 | 0.978 |  |  |  |
| static, leg diff + end delay | 0.970 | 0.984 | 1.000 | 0.990 | 0.995 | 0.944 | 0.975 | 0.966 |

## 1/e rate C / MC (geometric band mean)

| run | 0.3-1.0 | 1.0-1.5 | 1.5-2.0 | 2.0-2.5 | 2.5-3.0 | 3.0-4.0 | 4.0-5.0 | 5.0-6.0 |
|---|---|---|---|---|---|---|---|---|
| matched, straight, s2 | 0.979 | 0.994 | 1.019 | 1.069 | 1.066 | 1.077 | 1.115 | 0.995 |
| matched, straight, s3 | 0.983 | 0.993 | 1.019 | 1.068 | 1.085 | 1.068 | 1.043 | 1.052 |
| matched, leg diff + end delay | 0.955 | 0.976 | 0.998 | 1.045 | 1.072 | 1.018 | 1.041 | 1.039 |
| static, straight (to 3 mm) | 0.980 | 1.002 | 1.033 | 1.087 | 1.109 |  |  |  |
| static, leg diff + end delay | 0.953 | 0.982 | 1.030 | 1.069 | 1.067 | 1.044 | 1.087 | 1.086 |

## Response to the backdrop: static / matched

Power (band mean of static over band mean of matched):

| pair | 0.3-1.0 | 1.0-1.5 | 1.5-2.0 | 2.0-2.5 | 2.5-3.0 | 3.0-4.0 | 4.0-5.0 | 5.0-6.0 |
|---|---|---|---|---|---|---|---|---|
| model, straight (s2 / s2) | 1.002 (0.006) | 0.984 (0.011) | 1.005 (0.014) | 1.050 (0.032) | 1.180 (0.028) |  |  |  |
| model, straight (s2 / s3) | 1.001 (0.005) | 0.983 (0.007) | 1.018 (0.012) | 1.055 (0.026) | 1.133 (0.042) |  |  |  |
| model, leg diff + end delay | 1.000 (0.007) | 1.009 (0.014) | 1.041 (0.018) | 1.017 (0.027) | 1.136 (0.045) | 1.259 (0.054) | 1.659 (0.067) | 2.183 (0.051) |
| model, null, matched s2 / s3 | 0.999 (0.004) | 0.999 (0.010) | 1.013 (0.007) | 1.005 (0.034) | 0.960 (0.032) | 0.976 (0.043) | 1.011 (0.054) | 0.901 (0.057) |
| MC static / matched | 1.001 (0.001) | 1.000 (0.002) | 0.997 (0.004) | 1.009 (0.004) | 1.074 (0.004) | 1.263 (0.005) | 1.650 (0.006) | 2.256 (0.006) |
| MC musb17.5 / matched | 1.000 | 1.000 | 0.999 | 1.002 | 1.026 | 1.131 | 1.352 | 1.729 |

Model response / MC response (power), and the share of the power from below the far wall, 1 - matched / static:

| pair | 0.3-1.0 | 1.0-1.5 | 1.5-2.0 | 2.0-2.5 | 2.5-3.0 | 3.0-4.0 | 4.0-5.0 | 5.0-6.0 |
|---|---|---|---|---|---|---|---|---|
| model / MC, straight (s2 / s2) | 1.001 | 0.983 | 1.008 | 1.041 | 1.099 |  |  |  |
| share below 2 mm, model, straight (s2 / s2) | 0.002 | -0.017 | 0.005 | 0.048 | 0.152 |  |  |  |
| model / MC, straight (s2 / s3) | 1.000 | 0.983 | 1.021 | 1.046 | 1.055 |  |  |  |
| share below 2 mm, model, straight (s2 / s3) | 0.001 | -0.017 | 0.017 | 0.052 | 0.117 |  |  |  |
| model / MC, leg diff + end delay | 0.999 | 1.009 | 1.044 | 1.008 | 1.058 | 0.997 | 1.006 | 0.968 |
| share below 2 mm, model, leg diff + end delay | -0.000 | 0.009 | 0.040 | 0.016 | 0.119 | 0.206 | 0.397 | 0.542 |
| share below 2 mm, MC | 0.001 | 0.000 | -0.003 | 0.009 | 0.069 | 0.208 | 0.394 | 0.557 |

Rate (geometric band mean of the per-gate ratio static / matched):

| pair | 0.3-1.0 | 1.0-1.5 | 1.5-2.0 | 2.0-2.5 | 2.5-3.0 | 3.0-4.0 | 4.0-5.0 | 5.0-6.0 |
|---|---|---|---|---|---|---|---|---|
| model, straight (s2 / s2) | 1.002 (0.005) | 1.008 (0.009) | 1.013 (0.014) | 1.020 (0.022) | 1.061 (0.018) |  |  |  |
| model, straight (s2 / s3) | 0.998 (0.004) | 1.009 (0.011) | 1.014 (0.015) | 1.021 (0.021) | 1.042 (0.026) |  |  |  |
| model, leg diff + end delay | 0.999 (0.006) | 1.007 (0.012) | 1.032 (0.022) | 1.026 (0.022) | 1.016 (0.041) | 1.095 (0.025) | 1.148 (0.029) | 1.167 (0.058) |
| model, null, matched s2 / s3 | 0.997 (0.003) | 1.001 (0.011) | 1.000 (0.012) | 1.001 (0.014) | 0.982 (0.016) | 1.008 (0.025) | 1.069 (0.039) | 0.946 (0.051) |
| MC static / matched | 1.001 (0.000) | 1.001 (0.002) | 1.000 (0.001) | 1.003 (0.002) | 1.020 (0.003) | 1.067 (0.003) | 1.099 (0.005) | 1.116 (0.004) |
| MC musb17.5 / matched | 1.000 | 1.000 | 0.997 | 1.004 | 1.005 | 1.034 | 1.069 | 1.074 |

## The same from 2 to 3 mm in quarter-millimetre bands, and 2-3 mm as one band

Power (band mean of static over band mean of matched):

| pair | 2.0-2.25 | 2.25-2.5 | 2.5-2.75 | 2.75-3.0 | 2.0-3.0 |
|---|---|---|---|---|---|
| model, straight (s2 / s2) | 1.021 (0.019) | 1.090 (0.060) | 1.161 (0.050) | 1.203 (0.027) | 1.097 (0.024) |
| model, straight (s2 / s3) | 1.022 (0.015) | 1.100 (0.045) | 1.091 (0.056) | 1.187 (0.064) | 1.084 (0.026) |
| model, leg diff + end delay | 0.964 (0.033) | 1.087 (0.018) | 1.061 (0.062) | 1.238 (0.049) | 1.061 (0.029) |
| model, null, matched s2 / s3 | 1.001 (0.018) | 1.009 (0.069) | 0.940 (0.053) | 0.987 (0.039) | 0.988 (0.023) |
| MC static / matched | 1.004 (0.006) | 1.015 (0.004) | 1.049 (0.005) | 1.106 (0.007) | 1.033 (0.003) |
| MC musb17.5 / matched | 1.002 | 1.002 | 1.009 | 1.047 | 1.011 |

Model response / MC response (power), and the share of the power from below the far wall, 1 - matched / static:

| pair | 2.0-2.25 | 2.25-2.5 | 2.5-2.75 | 2.75-3.0 | 2.0-3.0 |
|---|---|---|---|---|---|
| model / MC, straight (s2 / s2) | 1.016 | 1.073 | 1.107 | 1.088 | 1.061 |
| share below 2 mm, model, straight (s2 / s2) | 0.020 | 0.082 | 0.139 | 0.169 | 0.088 |
| model / MC, straight (s2 / s3) | 1.017 | 1.083 | 1.040 | 1.074 | 1.049 |
| share below 2 mm, model, straight (s2 / s3) | 0.021 | 0.091 | 0.083 | 0.158 | 0.077 |
| model / MC, leg diff + end delay | 0.960 | 1.071 | 1.012 | 1.120 | 1.026 |
| share below 2 mm, model, leg diff + end delay | -0.037 | 0.080 | 0.057 | 0.192 | 0.057 |
| share below 2 mm, MC | 0.004 | 0.015 | 0.046 | 0.096 | 0.032 |

Rate (geometric band mean of the per-gate ratio static / matched):

| pair | 2.0-2.25 | 2.25-2.5 | 2.5-2.75 | 2.75-3.0 | 2.0-3.0 |
|---|---|---|---|---|---|
| model, straight (s2 / s2) | 0.989 (0.025) | 1.053 (0.033) | 1.070 (0.032) | 1.052 (0.018) | 1.040 (0.015) |
| model, straight (s2 / s3) | 1.007 (0.018) | 1.035 (0.040) | 1.053 (0.052) | 1.032 (0.020) | 1.031 (0.017) |
| model, leg diff + end delay | 1.012 (0.017) | 1.040 (0.043) | 0.977 (0.045) | 1.056 (0.070) | 1.021 (0.023) |
| model, null, matched s2 / s3 | 1.018 (0.008) | 0.983 (0.026) | 0.984 (0.027) | 0.981 (0.022) | 0.991 (0.011) |
| MC static / matched | 1.000 (0.004) | 1.006 (0.004) | 1.013 (0.005) | 1.027 (0.003) | 1.011 (0.001) |
| MC musb17.5 / matched | 1.003 | 1.006 | 1.005 | 1.006 | 1.005 |

(The MC rate error is from the 8 groups' own rates, each from an eighth of the walks, as an error of the log; at the deepest gates a group's |g| can be noisy at the 1/e crossing. Model rows in the two response tables: in brackets a rough error of the log ratio, the gate-to-gate scatter of the per-gate log ratio over sqrt(number of gates); it assumes independent gates, which chains spanning several gates violate, so it is a guide only. The null row (two seeds, same medium) shows the chain noise directly. Static and matched runs with the same seed are not nested (their chains differ already above 2 mm, where the backdrop cannot act), so each pair is two independent estimates.)
