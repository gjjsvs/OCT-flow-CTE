# Model C with narrow-angle transport in the chains vs gated MC

Reference results_mcG12/mcC_GX_blood_zg6000_cap15.npz; model files results_modelC/deep6_blood/modelC_blood_<tag>.npz. Band means over the gates in each band: rate ratio C / MC (geometric mean), signal ratio C / MC (absolute scale).


Rate ratio:

| run | 0.3-1.0 mm | 1.0-1.6 mm | 1.6-2.0 mm | 2.0-2.5 mm | 2.5-3.0 mm | 3.0-4.0 mm | 4.0-5.0 mm | 5.0-6.0 mm |
|---|---|---|---|---|---|---|---|---|
| C 20, straight legs | 0.981 | 0.995 | 1.020 | 1.073 | 1.058 | 1.084 | 1.121 | 0.980 |
| C 30, straight legs | 1.064 | 1.083 | 1.118 | 1.171 | 1.198 | 1.211 | 1.212 | 1.203 |
| C 20, leg diffusion + end delay | 0.957 | 0.977 | 0.998 | 1.031 | 1.069 | 1.020 | 1.056 | 1.025 |
| C 30, leg diffusion + end delay | 1.028 | 1.060 | 1.095 | 1.137 | 1.167 | 1.167 | 1.163 | 1.228 |
| C 20, leg diffusion only | 0.973 | 1.000 | 1.018 | 1.042 | 1.007 | 1.084 | 1.044 | 1.083 |

Signal ratio:

| run | 0.3-1.0 mm | 1.0-1.6 mm | 1.6-2.0 mm | 2.0-2.5 mm | 2.5-3.0 mm | 3.0-4.0 mm | 4.0-5.0 mm | 5.0-6.0 mm |
|---|---|---|---|---|---|---|---|---|
| C 20, straight legs | 1.077 | 1.037 | 0.996 | 0.985 | 0.892 | 0.861 | 0.835 | 0.807 |
| C 30, straight legs | 1.003 | 0.952 | 0.914 | 0.877 | 0.793 | 0.732 | 0.719 | 0.661 |
| C 20, leg diffusion + end delay | 1.169 | 1.174 | 1.153 | 1.153 | 1.136 | 1.151 | 1.144 | 1.221 |
| C 30, leg diffusion + end delay | 1.117 | 1.208 | 1.223 | 1.212 | 1.203 | 1.192 | 1.173 | 1.132 |
| C 20, leg diffusion only | 1.122 | 1.130 | 1.133 | 1.128 | 1.081 | 1.121 | 1.161 | 1.131 |

Seed-to-seed difference of the band means (|log ratio|, th20_n26 vs th20_n26s3):

| run | 0.3-1.0 mm | 1.0-1.6 mm | 1.6-2.0 mm | 2.0-2.5 mm | 2.5-3.0 mm | 3.0-4.0 mm | 4.0-5.0 mm | 5.0-6.0 mm |
|---|---|---|---|---|---|---|---|---|
| rate | 0.003 | 0.003 | 0.001 | 0.014 | 0.029 | 0.015 | 0.074 | 0.068 |
| signal | 0.002 | 0.006 | 0.011 | 0.020 | 0.055 | 0.029 | 0.017 | 0.077 |
