# Model C's response to the backdrop below the channel from one set of chains (Claude, 4 Dec 2026)

Produced by `results_modelC/tag_below/tag_below.py` (see its docstring). theta_c 20 deg, blood. Bands Z_g in mm (lower edge excluded). In brackets: standard errors (model: 8 groups of batches of the one run; MC: 8 photon groups of each of its two independent runs).

## (A) Checks: straight legs, seed 8 (the chains of static library seed 8)

- H of the tagged run against H of the library run results_modelC/libd_static/wide_blood_th20_n22s8.npz: max difference 8.3e-16 of max |H| (bit for bit: False; the GPU histograms add with atomic operations, so the summation order and the last bits vary between runs); mean wide order 2.735446661340 and 2.735446661340. Same chains.
- Wide part only, share from below 2 mm, tag against the library reweighted to mu_2 = 0 (same chains; the library keeps 0.999 of the weight per bin):

| wide share | 1.5-2.0 | 2.0-2.25 | 2.25-2.5 | 2.5-2.75 | 2.75-3.0 | 2.0-3.0 | 3.0-4.0 | 4.0-5.0 | 5.0-6.0 |
|---|---|---|---|---|---|---|---|---|---|
| tagged run | 0.000 | 0.007 | 0.041 | 0.097 | 0.106 | 0.055 |  |  |  |
| library seed 8, reweighted | 0.000 | 0.007 | 0.041 | 0.097 | 0.105 | 0.055 |  |  |  |

## Share of the power G(Z_g, 0) from paths below 2 mm, 1 - G_matched / G_static

| model / data | 1.5-2.0 | 2.0-2.25 | 2.25-2.5 | 2.5-2.75 | 2.75-3.0 | 2.0-3.0 | 3.0-4.0 | 4.0-5.0 | 5.0-6.0 |
|---|---|---|---|---|---|---|---|---|---|
| MC (static and matched runs) | -0.003 (0.004) | 0.004 (0.006) | 0.015 (0.004) | 0.046 (0.005) | 0.096 (0.007) | 0.032 (0.003) | 0.208 (0.004) | 0.394 (0.004) | 0.557 (0.003) |
| MC, mu_2 17.5/mm (musb17.5 and matched runs) | -0.001 | 0.002 | 0.002 | 0.009 | 0.045 | 0.011 | 0.116 | 0.260 | 0.421 |
| model C, straight, libraries seeds 8-12 pooled (5 x 2^22), reweighted to mu_2 = 0 | 0.000 (0.000) | 0.006 (0.001) | 0.039 (0.004) | 0.093 (0.003) | 0.142 (0.012) | 0.057 (0.002) |  |  |  |
| model C, straight, seed 8, 2^22 (tagged) | 0.000 (0.000) | 0.007 (0.001) | 0.041 (0.005) | 0.097 (0.018) | 0.106 (0.012) | 0.055 (0.005) |  |  |  |
| model C, leg diff + end delay, seed 3, 2^24 (tagged) | 0.000 (0.000) | 0.001 (0.000) | 0.024 (0.007) | 0.070 (0.007) | 0.138 (0.034) | 0.046 (0.009) | 0.236 (0.010) | 0.426 (0.018) | 0.586 (0.030) |

Response in power, static / matched = 1 / (1 - share):

| model / data | 1.5-2.0 | 2.0-2.25 | 2.25-2.5 | 2.5-2.75 | 2.75-3.0 | 2.0-3.0 | 3.0-4.0 | 4.0-5.0 | 5.0-6.0 |
|---|---|---|---|---|---|---|---|---|---|
| MC | 0.997 | 1.004 | 1.015 | 1.049 | 1.106 | 1.033 | 1.263 | 1.650 | 2.256 |
| model C, straight, libraries 8-12 pooled | 1.000 | 1.006 | 1.041 | 1.103 | 1.165 | 1.061 |  |  |  |
| model C, straight, seed 8, 2^22 (tagged) | 1.000 | 1.007 | 1.043 | 1.108 | 1.119 | 1.058 |  |  |  |
| model C, leg diff + end delay, seed 3, 2^24 (tagged) | 1.000 | 1.001 | 1.024 | 1.076 | 1.161 | 1.048 | 1.310 | 1.741 | 2.418 |

Model share / MC share:

| model | 1.5-2.0 | 2.0-2.25 | 2.25-2.5 | 2.5-2.75 | 2.75-3.0 | 2.0-3.0 | 3.0-4.0 | 4.0-5.0 | 5.0-6.0 |
|---|---|---|---|---|---|---|---|---|---|
| straight, libraries 8-12 pooled | -0.00 | 1.43 | 2.65 | 2.02 | 1.48 | 1.77 |  |  |  |
| straight, seed 8, 2^22 (tagged) | -0.00 | 1.52 | 2.76 | 2.10 | 1.11 | 1.70 |  |  |  |
| leg diff + end delay, seed 3, 2^24 (tagged) | -0.00 | 0.17 | 1.59 | 1.52 | 1.45 | 1.42 | 1.14 | 1.08 | 1.05 |

## 1/e rate response, static / matched

| model / data | 1.5-2.0 | 2.0-2.25 | 2.25-2.5 | 2.5-2.75 | 2.75-3.0 | 2.0-3.0 | 3.0-4.0 | 4.0-5.0 | 5.0-6.0 |
|---|---|---|---|---|---|---|---|---|---|
| MC | 1.000 (0.001) | 1.000 (0.004) | 1.006 (0.004) | 1.013 (0.005) | 1.027 (0.003) | 1.011 (0.001) | 1.067 (0.003) | 1.099 (0.005) | 1.116 (0.005) |
| MC, mu_2 17.5/mm | 0.997 | 1.003 | 1.006 | 1.005 | 1.006 | 1.005 | 1.034 | 1.069 | 1.074 |
| model C, straight, seed 8, 2^22 (tagged) | 1.000 (0.000) | 1.003 (0.002) | 1.011 (0.003) | 1.029 (0.007) | 1.047 (0.009) | 1.022 (0.003) |  |  |  |
| model C, leg diff + end delay, seed 3, 2^24 (tagged) | 1.000 (0.000) | 1.000 (0.000) | 1.007 (0.001) | 1.023 (0.003) | 1.014 (0.004) | 1.011 (0.001) | 1.090 (0.010) | 1.121 (0.016) | 1.137 (0.018) |

n = 1 share of the static model power (model A):

| run | 1.5-2.0 | 2.0-2.25 | 2.25-2.5 | 2.5-2.75 | 2.75-3.0 | 2.0-3.0 | 3.0-4.0 | 4.0-5.0 | 5.0-6.0 |
|---|---|---|---|---|---|---|---|---|---|
| straight, seed 8, 2^22 (tagged) | 4.7e-05 | 4.2e-06 | 1.1e-06 | 2.7e-07 | 9.0e-08 | 1.7e-06 |  |  |  |
| leg diff + end delay, seed 3, 2^24 (tagged) | 3.9e-05 | 3.3e-06 | 9.5e-07 | 2.8e-07 | 7.6e-08 | 1.5e-06 | 1.2e-08 | 3.4e-10 | 1.6e-11 |

## Static leg-diffusion runs against the MC: seed 3 (2^24, this run) and seed 2 (2^25, case_static6)

| quantity | 1.5-2.0 | 2.0-2.25 | 2.25-2.5 | 2.5-2.75 | 2.75-3.0 | 2.0-3.0 | 3.0-4.0 | 4.0-5.0 | 5.0-6.0 |
|---|---|---|---|---|---|---|---|---|---|
| power C / MC, seed 3 | 1.149 | 1.193 | 1.089 | 1.035 | 1.195 | 1.131 | 1.205 | 1.111 | 1.173 |
| power C / MC, seed 2 | 1.199 | 1.152 | 1.231 | 1.172 | 1.226 | 1.191 | 1.134 | 1.161 | 1.169 |
| power, matched estimate from the seed-3 chains, C / MC matched | 1.146 | 1.197 | 1.080 | 1.009 | 1.138 | 1.115 | 1.162 | 1.053 | 1.094 |
| rate C / MC, static, seed 3 | 1.030 | 1.106 | 1.043 | 1.065 | 1.078 | 1.073 | 1.099 | 1.108 | 1.099 |
| rate C / MC, static, seed 2 | 1.030 | 1.054 | 1.085 | 1.044 | 1.091 | 1.068 | 1.044 | 1.087 | 1.086 |
| rate C / MC, matched estimate from the seed-3 chains | 1.030 | 1.106 | 1.042 | 1.055 | 1.091 | 1.073 | 1.077 | 1.087 | 1.078 |
