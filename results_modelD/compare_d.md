# Model D (correlation diffusion) and model C against the gated MC, true profile

Rate = 1/e point of |g(tau)|; ratio model / MC, geometric band means over the gates (50 um). Model C: theta_c 20, 2^26 chains (seed 2); to 6 mm only for the matched case. Model D: no fitted parameter.

| case | model | 1-1.5 mm | 1.5-2 mm | 2-2.5 mm | 2.5-3 mm | 3-4 mm | 4-5 mm | 5-6 mm |
|---|---|---|---|---|---|---|---|---|
| matched | model D | 0.497 | 0.686 | 0.893 | 1.002 | 1.115 | 1.213 | 1.271 |
| matched | model C | 0.994 | 1.019 | 1.069 | 1.066 | 1.077 | 1.115 | 0.995 |
| static | model D | 0.496 | 0.682 | 0.839 | 0.910 | 0.971 | 1.023 | 1.045 |
| static | model C | 1.002 | 1.033 | 1.087 | 1.109 | - | - | - |
| skew 0.8 | model D | 0.647 | 0.799 | 0.946 | 1.045 | 1.152 | 1.232 | 1.299 |
| skew 0.8 | model C | 0.986 | 1.060 | 1.088 | 1.078 | - | - | - |

Signal shape: model D G(Z_g, 0) times one factor (fitted over 3-4 mm, matched case) / MC P0, band means:

| case | 1-1.5 mm | 1.5-2 mm | 2-2.5 mm | 2.5-3 mm | 3-4 mm | 4-5 mm | 5-6 mm |
|---|---|---|---|---|---|---|---|
| matched | 1.130 | 1.270 | 1.112 | 1.018 | 1.000 | 0.991 | 0.997 |
| static | 1.131 | 1.301 | 1.282 | 1.228 | 1.178 | 1.144 | 1.133 |
| skew 0.8 | 1.131 | 1.273 | 1.113 | 1.028 | 1.000 | 0.990 | 0.999 |
