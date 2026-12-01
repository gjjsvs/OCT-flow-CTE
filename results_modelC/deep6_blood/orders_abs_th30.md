# Signal per number of events above 30 deg: model C (theta_c 30) / gated MC, absolute scale

MC results_mcG12/mcC_GX_blood_zg6000_cap15.npz (Hwide at 30 deg); model C results_modelC/deep6_blood/modelC_blood_<tag>.npz. Band sums over the 50 um gates. The MC also has paths without any event above the threshold (n = 0), which model C does not have; their share of the MC signal is listed.

| band | MC share n = 0 / 1 / 2 / 3 / >=4 | straight legs: C / MC n = 1 / 2 / 3 / >=4 / total | leg diffusion + end delay: C / MC n = 1 / 2 / 3 / >=4 / total |
|---|---|---|---|
| 0.3-1 mm | 0.000 / 0.400 / 0.285 / 0.159 / 0.157 | 0.96 / 1.05 / 1.04 / 1.00 / 1.00 | 0.96 / 1.17 / 1.14 / 1.06 / 1.06 |
| 1-2 mm | 0.000 / 0.012 / 0.042 / 0.084 / 0.863 | 1.16 / 0.96 / 1.01 / 0.94 / 0.95 | 1.16 / 1.75 / 1.54 / 1.15 / 1.21 |
| 2-3 mm | 0.000 / 0.000 / 0.001 / 0.004 / 0.995 | 3.56 / 0.44 / 0.67 / 0.85 / 0.85 | 3.56 / 4.31 / 3.20 / 1.19 / 1.21 |
| 3-4.5 mm | 0.000 / 0.000 / 0.000 / 0.000 / 1.000 | 9.38 / 0.03 / 0.08 / 0.73 / 0.73 | 9.38 / 14.55 / 10.06 / 1.19 / 1.19 |
| 4.5-6 mm | 0.000 / 0.000 / 0.000 / 0.000 / 1.000 | - / - / 0.02 / 0.69 / 0.69 | - / - / 182.43 / 1.15 / 1.15 |
