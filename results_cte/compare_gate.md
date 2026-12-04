# Correlation transfer for light in and out along the normal against the coherence-gated Monte Carlo

Blood (GK alpha 0.49, g 0.96), mu_s 35/mm, Poiseuille 2 mm, 5 mm/s. CTE: N = 96 ordinates per hemisphere, grid 2.5 um, 866 points on the Bromwich line (T = 32 mm, smoothing 40 um rms in path length); exit directions resolved at the last collision with the exact phase function for backward scattering (cte_slab.rows_dir). Path length l and gate depth: Z_g = l / 2 (geometric path length, as mc_gated.py).

## 1. Exit cones about the normal against the slab MC

Photons leaving with direction cosine above the value given; CTE: Gauss nodes between the cone edge and the normal. Path lengths 0.8-12 mm in 28 bins of 400 um; weighted mean of CTE / MC - 1 with the MC error (chi2 per bin).

| backdrop | exit directions | photons, 0.8-12 mm | G0 | <Omega^2> | kurtosis: mean of CTE - MC |
|---|---|---|---|---|---|
| matched (6 million photons) | all | 2947228 | -0.01 +- 0.06 % (0.79) | -0.13 +- 0.08 % (0.60) | +0.005 |
| matched (6 million photons) | cosine > 0.9 | 613151 | +0.20 +- 0.13 % (1.40) | +0.18 +- 0.18 % (0.80) | -0.004 |
| matched (6 million photons) | cosine > 0.98 | 127808 | +0.25 +- 0.28 % (1.48) | +0.72 +- 0.39 % (1.24) | -0.006 |
| matched (6 million photons) | cosine > 0.995 | 32035 | +0.74 +- 0.56 % (1.33) | +1.08 +- 0.79 % (1.17) | +0.003 |
| static (6 million photons) | all | 3167053 | -0.02 +- 0.06 % (0.85) | +0.10 +- 0.07 % (1.05) | -0.004 |
| static (6 million photons) | cosine > 0.9 | 669272 | -0.11 +- 0.12 % (1.22) | +0.07 +- 0.17 % (1.55) | -0.012 |
| static (6 million photons) | cosine > 0.98 | 140265 | -0.32 +- 0.27 % (1.10) | -0.23 +- 0.38 % (0.77) | +0.011 |
| static (6 million photons) | cosine > 0.995 | 35178 | +0.16 +- 0.53 % (0.90) | -1.19 +- 0.75 % (1.07) | +0.063 |

## 2. Exit along the normal against all exit directions (CTE, exit leg without phase)

| backdrop | path (mm) | 0.5 | 1 | 2 | 3 | 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|
| matched | <Omega^2> normal / all | 0.627 | 0.703 | 0.710 | 0.698 | 0.701 | 0.756 | 0.792 | 0.820 | 0.840 |
| | kurtosis normal | 3.114 | 2.969 | 2.929 | 2.912 | 2.935 | 3.069 | 3.147 | 3.173 | 3.180 |
| | kurtosis all | 2.605 | 2.701 | 2.705 | 2.679 | 2.688 | 2.814 | 2.930 | 2.993 | 3.031 |
| static | <Omega^2> normal / all | 0.627 | 0.703 | 0.710 | 0.698 | 0.701 | 0.771 | 0.826 | 0.856 | 0.874 |
| | kurtosis normal | 3.118 | 2.970 | 2.929 | 2.912 | 2.935 | 3.106 | 3.170 | 3.119 | 3.077 |
| | kurtosis all | 2.606 | 2.702 | 2.705 | 2.679 | 2.688 | 2.839 | 2.986 | 3.007 | 3.001 |

## 3. Against the coherence-gated MC (30 um single-mode beam) at the gate depth Z_g = l / 2

Gated MC: <Omega^2> and the kurtosis from the first lags of g(tau) (1 - g < 0.08, fit of 1 - <Omega^2> tau^2 / 2 + <Omega^4> tau^4 / 24), 1/e rate from the curve, errors from the 8 groups of the run; gates within 50 um of Z_g. CTE: light in and out along the normal (laterally integrated), and all exit directions, mean over the same range of l / 2; rate from <Omega^2> and the kurtosis with the Pade shape. Model C (theta_c = 20 deg): share of the gate's signal with two or more wide events, and the exact second moment of that part from the frozen-path libraries (kernel_closure moments, Poiseuille; matched: 5 libraries of 2^22 chains and one of 2^24 pooled).

### matched backdrop

| Z_g (um) | gated MC <Omega^2> (1e6 rad2/s2) | CTE normal / MC | CTE all directions / MC | kurtosis MC | CTE normal | rate MC (1/s) | CTE normal (Pade) / MC | model C: share with >= 2 wide events | its <Omega^2> / MC |
|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.56 +- 0.00 | 2.593 | 5.094 | 6.73 | 5.32 | 369 +- 0 | 1.812 | 0.348 | 1.82 |
| 200 | 2.90 +- 0.00 | 2.104 | 3.502 | 5.02 | 3.50 | 982 +- 0 | 1.703 | 0.501 | 1.38 |
| 300 | 9.24 +- 0.01 | 1.445 | 2.198 | 4.06 | 3.13 | 1887 +- 1 | 1.355 | 0.675 | 1.19 |
| 500 | 35.21 +- 0.03 | 0.884 | 1.256 | 3.08 | 2.99 | 4117 +- 2 | 0.959 | 0.905 | 1.02 |
| 700 | 65.93 +- 0.07 | 0.746 | 1.045 | 2.80 | 2.96 | 5811 +- 4 | 0.856 | 0.975 | 0.98 |
| 1000 | 98.12 +- 0.09 | 0.735 | 1.035 | 2.73 | 2.93 | 7141 +- 4 | 0.846 | 0.996 | 1.03 |
| 1300 | 111.90 +- 0.20 | 0.791 | 1.126 | 2.78 | 2.91 | 7576 +- 8 | 0.884 | 1.000 | 1.01 |
| 1600 | 118.28 +- 0.29 | 0.838 | 1.203 | 2.86 | 2.92 | 7756 +- 14 | 0.914 | 1.000 | 1.06 |
| 1900 | 123.53 +- 0.37 | 0.867 | 1.241 | 2.88 | 2.93 | 7910 +- 13 | 0.930 | 1.000 | 1.10 |
| 2500 | 148.35 +- 0.46 | 0.846 | 1.162 | 2.93 | 2.98 | 8633 +- 16 | 0.919 | 1.000 | 1.16 |
| 3000 | 167.52 +- 0.88 | 0.860 | 1.138 | 3.03 | 3.07 | 9091 +- 29 | 0.928 | 1.000 | 1.16 |
| 4000 | 200.72 +- 1.24 | 0.890 | 1.123 | 3.03 | 3.15 | 9910 +- 36 | 0.942 | | |
| 5000 | 232.08 +- 1.67 | 0.916 | 1.118 | 3.04 | 3.17 | 10667 +- 74 | 0.953 | | |
| 5900 | 267.06 +- 2.22 | 0.911 | 1.086 | 3.09 | 3.18 | 11381 +- 80 | 0.954 | | |

| Z_g band (mm) | 0.1-0.5 | 0.5-1 | 1-2 | 2-4 | 4-6 |
|---|---|---|---|---|---|
| <Omega^2>, CTE normal / MC: mean | 1.802 | 0.774 | 0.808 | 0.862 | 0.905 |
| <Omega^2>, CTE all directions / MC: mean | 3.087 | 1.090 | 1.154 | 1.152 | 1.107 |
| 1/e rate, CTE normal (Pade) / MC: mean | 1.491 | 0.877 | 0.895 | 0.928 | 0.951 |
| kurtosis, CTE normal - MC: mean | -1.061 | 0.119 | 0.103 | 0.063 | 0.091 |
| <Omega^2>, CTE normal / MC: range | 1.068-2.593 | 0.726-0.884 | 0.735-0.867 | 0.846-0.888 | 0.886-0.925 |

### static backdrop

| Z_g (um) | gated MC <Omega^2> (1e6 rad2/s2) | CTE normal / MC | CTE all directions / MC | kurtosis MC | CTE normal | rate MC (1/s) | CTE normal (Pade) / MC | model C: share with >= 2 wide events | its <Omega^2> / MC |
|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.56 +- 0.00 | 2.601 | 5.110 | 6.74 | 5.56 | 367 +- 0 | 1.760 | 0.350 | 1.80 |
| 200 | 2.90 +- 0.00 | 2.105 | 3.503 | 5.02 | 3.51 | 983 +- 1 | 1.702 | 0.499 | 1.39 |
| 300 | 9.24 +- 0.01 | 1.446 | 2.199 | 4.07 | 3.13 | 1886 +- 2 | 1.355 | 0.678 | 1.19 |
| 500 | 35.22 +- 0.02 | 0.884 | 1.256 | 3.08 | 2.99 | 4116 +- 2 | 0.959 | 0.904 | 0.98 |
| 700 | 65.97 +- 0.07 | 0.745 | 1.045 | 2.80 | 2.96 | 5813 +- 5 | 0.855 | 0.975 | 0.99 |
| 1000 | 98.10 +- 0.14 | 0.735 | 1.036 | 2.73 | 2.93 | 7141 +- 8 | 0.846 | 0.997 | 0.94 |
| 1300 | 112.10 +- 0.16 | 0.789 | 1.124 | 2.78 | 2.91 | 7583 +- 7 | 0.883 | 1.000 | 1.09 |
| 1600 | 118.29 +- 0.16 | 0.838 | 1.203 | 2.86 | 2.92 | 7752 +- 8 | 0.915 | 1.000 | 1.26 |
| 1900 | 124.43 +- 0.49 | 0.860 | 1.232 | 2.87 | 2.93 | 7951 +- 17 | 0.925 | 1.000 | 1.10 |
| 2500 | 150.28 +- 0.45 | 0.838 | 1.148 | 2.92 | 2.99 | 8697 +- 25 | 0.914 | 1.000 | 1.25 |
| 3000 | 181.90 +- 0.69 | 0.824 | 1.068 | 3.04 | 3.11 | 9444 +- 17 | 0.908 | 1.000 | 0.74 |
| 4000 | 239.35 +- 1.32 | 0.854 | 1.034 | 3.01 | 3.17 | 10842 +- 29 | 0.919 | | |
| 5000 | 288.38 +- 2.38 | 0.892 | 1.042 | 3.02 | 3.12 | 11905 +- 63 | 0.943 | | |
| 5900 | 329.13 +- 2.79 | 0.914 | 1.048 | 2.98 | 3.08 | 12782 +- 64 | 0.953 | | |

| Z_g band (mm) | 0.1-0.5 | 0.5-1 | 1-2 | 2-4 | 4-6 |
|---|---|---|---|---|---|
| <Omega^2>, CTE normal / MC: mean | 1.805 | 0.774 | 0.808 | 0.842 | 0.886 |
| <Omega^2>, CTE all directions / MC: mean | 3.092 | 1.090 | 1.153 | 1.105 | 1.040 |
| 1/e rate, CTE normal (Pade) / MC: mean | 1.478 | 0.877 | 0.894 | 0.917 | 0.938 |
| kurtosis, CTE normal - MC: mean | -1.005 | 0.118 | 0.107 | 0.085 | 0.113 |
| <Omega^2>, CTE normal / MC: range | 1.069-2.601 | 0.725-0.884 | 0.735-0.860 | 0.820-0.866 | 0.854-0.914 |

## 4. Slab MC with a lateral weight: from all returns to the beam (matched backdrop, 30 million photons)

Each detected photon weighted by exp(-rho^2 / w^2), rho the lateral distance of its last collision from the point of entry: the overlap of an illuminating and a detecting Gaussian mode of radius w along the normal. <Omega^2> of the weighted photons relative to all photons of the same exit cone (w infinite), paths within 200 um of 2 Z_g; error from the weighted fourth moment; in brackets the effective number of photons. Last column: what the beam of the gated MC does, gated MC / CTE normal of section 3.

exit cone with direction cosine above 0.9:

| Z_g (um) | w = 960 um | w = 480 um | w = 240 um | w = 120 um | w = 60 um | w = 30 um | gated MC (w = 30 um) / CTE normal |
|---|---|---|---|---|---|---|---|
| 300 | 1.008 +- 0.003 (213117) | 1.025 +- 0.003 (201851) | 1.035 +- 0.004 (150878) | 0.983 +- 0.005 (77413) | 0.902 +- 0.008 (28701) | 0.846 +- 0.015 (8240) | 0.790 |
| 500 | 1.044 +- 0.003 (247822) | 1.131 +- 0.004 (196774) | 1.241 +- 0.006 (90747) | 1.289 +- 0.010 (28164) | 1.313 +- 0.020 (7576) | 1.329 +- 0.040 (1929) | 1.144 |
| 700 | 1.090 +- 0.003 (245749) | 1.244 +- 0.005 (146151) | 1.386 +- 0.008 (46827) | 1.440 +- 0.017 (12433) | 1.459 +- 0.034 (3222) | 1.497 +- 0.069 (815) | 1.334 |
| 1000 | 1.143 +- 0.004 (194798) | 1.296 +- 0.006 (78285) | 1.370 +- 0.012 (20793) | 1.392 +- 0.025 (5273) | 1.434 +- 0.052 (1352) | 1.517 +- 0.114 (345) | 1.355 |
| 1500 | 1.152 +- 0.005 (105467) | 1.220 +- 0.009 (33057) | 1.251 +- 0.018 (8686) | 1.265 +- 0.037 (2177) | 1.282 +- 0.075 (545) | 1.414 +- 0.182 (150) | 1.215 |
| 2000 | 1.120 +- 0.006 (60347) | 1.142 +- 0.011 (17968) | 1.127 +- 0.021 (4614) | 1.068 +- 0.038 (1162) | 1.007 +- 0.067 (299) | 0.856 +- 0.108 (77) | 1.156 |
| 3000 | 1.126 +- 0.010 (24315) | 1.161 +- 0.021 (6917) | 1.207 +- 0.044 (1786) | 1.246 +- 0.102 (452) | 1.483 +- 0.289 (104) | 1.951 +- 0.819 (25) | 1.166 |

all exit directions:

| Z_g (um) | w = 960 um | w = 480 um | w = 240 um | w = 120 um | w = 60 um | w = 30 um | gated MC (w = 30 um) / CTE normal |
|---|---|---|---|---|---|---|---|
| 300 | 1.019 +- 0.001 (1356515) | 1.063 +- 0.001 (1233861) | 1.129 +- 0.002 (732251) | 1.116 +- 0.003 (240392) | 1.052 +- 0.006 (63829) | 1.010 +- 0.013 (16140) | 0.790 |
| 500 | 1.068 +- 0.001 (1373445) | 1.209 +- 0.002 (956150) | 1.365 +- 0.003 (319615) | 1.409 +- 0.006 (81620) | 1.418 +- 0.013 (20509) | 1.431 +- 0.026 (5133) | 1.144 |
| 700 | 1.121 +- 0.001 (1227967) | 1.312 +- 0.002 (606683) | 1.443 +- 0.005 (164485) | 1.477 +- 0.009 (41432) | 1.487 +- 0.019 (10512) | 1.516 +- 0.038 (2617) | 1.334 |
| 1000 | 1.171 +- 0.002 (881707) | 1.326 +- 0.003 (313871) | 1.387 +- 0.006 (81171) | 1.408 +- 0.012 (20474) | 1.411 +- 0.024 (5223) | 1.382 +- 0.048 (1309) | 1.355 |
| 1500 | 1.162 +- 0.002 (456299) | 1.224 +- 0.004 (139549) | 1.253 +- 0.008 (36502) | 1.279 +- 0.017 (9169) | 1.268 +- 0.034 (2288) | 1.253 +- 0.074 (587) | 1.215 |
| 2000 | 1.121 +- 0.003 (262511) | 1.147 +- 0.005 (77892) | 1.155 +- 0.011 (20307) | 1.152 +- 0.021 (5183) | 1.166 +- 0.045 (1306) | 1.188 +- 0.092 (344) | 1.156 |
| 3000 | 1.109 +- 0.005 (107682) | 1.128 +- 0.009 (30654) | 1.148 +- 0.017 (7932) | 1.175 +- 0.035 (2031) | 1.242 +- 0.081 (488) | 1.315 +- 0.176 (127) | 1.166 |

## 5. Other flow profiles: is the factor of the lateral selection the same?

F(Z_g) = <Omega^2> of the gated MC / <Omega^2> of the CTE for light in and out along the normal, each with the same flow profile (maximum 5 mm/s in the 2 mm channel; skew0.8: (1 - u^2)(1 - 0.8 u); blunt3: 1 - |u|^3; skewexp: (1 - x)(1 - exp(-x / 0.1)), steep at the near wall; D1000v10: Poiseuille in a 1 mm channel with 10 mm/s, four times the shear rate). CTE of this section: N = 64, grid 5 um, for Poiseuille too. If F does not depend on the profile, the laterally integrated moments times one calibrated F(Z_g) describe the gated light. Mean per band of Z_g.

Poiseuille, matched: <Omega^2> of the CTE normal at N = 64, grid 5 um relative to N = 96, grid 2.5 um, mean per band of Z_g: -3.0e-04, +2.3e-08, +9.8e-08, +8.1e-08, +4.2e-08; largest deviation over the gates from 0.3 mm: 1.9e-07.

Poiseuille, static: <Omega^2> of the CTE normal at N = 64, grid 5 um relative to N = 96, grid 2.5 um, mean per band of Z_g: -3.0e-04, +2.3e-08, +9.8e-08, +7.5e-08, +3.6e-08; largest deviation over the gates from 0.3 mm: 1.9e-07.

| backdrop | profile | quantity | 0.1-0.5 mm | 0.5-1 mm | 1-2 mm | 2-4 mm | 4-6 mm |
|---|---|---|---|---|---|---|---|
| matched | D1000v10 | <Omega^2> of the gated MC / Poiseuille | 10.858 | 4.757 | 6.058 | 6.452 | 6.637 |
| | | F | 0.562 | 0.936 | 1.396 | 1.190 | 1.090 |
| | | F / F of Poiseuille | 0.923 +- 0.001 | 0.723 +- 0.001 | 1.128 +- 0.002 | 1.025 +- 0.004 | 0.986 +- 0.014 |
| | | F / F of Poiseuille: range over the gates | 0.844-0.993 | 0.680-0.786 | 0.883-1.193 | 0.964-1.118 | 0.878-1.105 |
| matched | blunt3 | <Omega^2> of the gated MC / Poiseuille | 1.655 | 1.099 | 0.906 | 0.872 | 0.858 |
| | | F | 0.585 | 1.128 | 1.133 | 1.131 | 1.100 |
| | | F / F of Poiseuille | 0.950 +- 0.001 | 0.870 +- 0.001 | 0.915 +- 0.001 | 0.975 +- 0.002 | 0.996 +- 0.003 |
| | | F / F of Poiseuille: range over the gates | 0.908-0.993 | 0.861-0.889 | 0.865-0.950 | 0.945-0.997 | 0.977-1.015 |
| matched | skew0.8 | <Omega^2> of the gated MC / Poiseuille | 1.904 | 1.205 | 0.940 | 1.105 | 1.144 |
| | | F | 0.585 | 1.094 | 1.115 | 1.182 | 1.112 |
| | | F / F of Poiseuille | 0.950 +- 0.001 | 0.844 +- 0.001 | 0.902 +- 0.001 | 1.018 +- 0.002 | 1.006 +- 0.003 |
| | | F / F of Poiseuille: range over the gates | 0.907-0.991 | 0.817-0.882 | 0.817-1.008 | 0.997-1.037 | 0.973-1.035 |
| matched | skewexp | <Omega^2> of the gated MC / Poiseuille | 3.660 | 0.821 | 0.665 | 0.834 | 0.850 |
| | | F | 0.472 | 0.781 | 1.074 | 1.181 | 1.109 |
| | | F / F of Poiseuille | 0.797 +- 0.001 | 0.602 +- 0.001 | 0.872 +- 0.002 | 1.017 +- 0.002 | 1.004 +- 0.003 |
| | | F / F of Poiseuille: range over the gates | 0.655-0.967 | 0.584-0.626 | 0.668-1.037 | 0.990-1.047 | 0.970-1.019 |
| static | blunt3 | <Omega^2> of the gated MC / Poiseuille | 1.655 | 1.098 | 0.905 | 0.912 | 0.976 |
| | | F | 0.584 | 1.128 | 1.133 | 1.181 | 1.134 |
| | | F / F of Poiseuille | 0.950 +- 0.001 | 0.869 +- 0.001 | 0.914 +- 0.001 | 0.994 +- 0.001 | 1.005 +- 0.002 |
| | | F / F of Poiseuille: range over the gates | 0.909-0.995 | 0.860-0.888 | 0.868-0.941 | 0.951-1.031 | 0.994-1.021 |
| static | skewexp | <Omega^2> of the gated MC / Poiseuille | 3.664 | 0.821 | 0.663 | 0.794 | 0.718 |
| | | F | 0.472 | 0.781 | 1.071 | 1.186 | 1.108 |
| | | F / F of Poiseuille | 0.798 +- 0.001 | 0.601 +- 0.001 | 0.870 +- 0.001 | 0.998 +- 0.001 | 0.982 +- 0.002 |
| | | F / F of Poiseuille: range over the gates | 0.657-0.969 | 0.586-0.623 | 0.665-1.022 | 0.963-1.047 | 0.963-1.003 |

Check of the CTE with the skewexp profile against the slab MC with the same profile (cte_slab_mc.py --profile, matched, 6 million photons): <Omega^2>, weighted mean of CTE / MC - 1 (chi2 per bin of 400 um). Paths 0.8-2 mm: all +0.01 +- 0.14 % (0.00), cosine > 0.9 +0.17 +- 0.37 % (0.97), cosine > 0.98 +1.01 +- 0.90 % (1.17). Paths 2-4 mm: all -0.25 +- 0.13 % (2.62), cosine > 0.9 -0.22 +- 0.34 % (0.46), cosine > 0.98 -0.31 +- 0.79 % (0.33). Paths 4-12 mm: all -0.09 +- 0.13 % (0.87), cosine > 0.9 +0.16 +- 0.30 % (0.43), cosine > 0.98 +1.37 +- 0.67 % (1.73).

Check of the CTE with the blunt3 profile against the slab MC with the same profile (cte_slab_mc.py --profile, matched, 4 million photons): <Omega^2>, weighted mean of CTE / MC - 1 (chi2 per bin of 400 um). Paths 0.8-2 mm: all +0.07 +- 0.17 % (1.10), cosine > 0.9 -0.12 +- 0.43 % (2.05), cosine > 0.98 -1.40 +- 0.96 % (1.57). Paths 2-4 mm: all -0.19 +- 0.16 % (1.15), cosine > 0.9 +0.26 +- 0.38 % (0.54), cosine > 0.98 +1.18 +- 0.85 % (0.71). Paths 4-12 mm: all +0.18 +- 0.15 % (1.00), cosine > 0.9 +0.33 +- 0.35 % (1.33), cosine > 0.98 +0.32 +- 0.78 % (0.89).

F of Poiseuille, matched, at Z_g = 100 um, 200 um, 300 um, 500 um, 700 um, 1000 um, 1300 um, 1600 um, 1900 um, 2500 um, 3000 um, 4000 um, 5000 um, 5900 um: 0.386, 0.475, 0.692, 1.131, 1.341, 1.361, 1.265, 1.193, 1.154, 1.182, 1.163, 1.124, 1.091, 1.098.

F of Poiseuille, static, at Z_g = 100 um, 200 um, 300 um, 500 um, 700 um, 1000 um, 1300 um, 1600 um, 1900 um, 2500 um, 3000 um, 4000 um, 5000 um, 5900 um: 0.385, 0.475, 0.692, 1.132, 1.342, 1.361, 1.267, 1.193, 1.162, 1.193, 1.214, 1.171, 1.122, 1.095.
