# Shallow gates of the blood channel: the plain EHF and the correlation transfer against the gated MC (compare_cte_shallow.py)

Blood (GK alpha 0.49, g 0.96, mu_s 35/mm), 2 mm channel, 5 mm/s, beam radius 30 um focused at 1 mm. Gate bins of 50 um (100 um bins hide the steep rise of <Omega^2> with depth). <Omega^2> from the two-term fit of g over the lags with 1 - g < 0.08, kurtosis <Omega^4> / <Omega^2>^2 from the four-term fit over 1 - g < 0.5, for the MC and the EHF alike; for the CTE the moments themselves.
- EHF: ehf_fast.EHFfast with the real phase function at the true profile, per plane on the MC's 5 um gate grid, summed over the bin with its own power (lateral grid nfine = 80: the default 10 leaves the small-lag curvature 2-12 % high).
- CTE: run_cte_beam.py --set shallow --T 8000 --s 50 (900 um slab, exact for these gates), exit along z, lateral weight exp(-rho^2 / w^2) (the beam: w = 31.5 um at these depths, from the mode's radius 31.7 um at the surface and 30.1-31.7 um at the last collision); N = 32 (k to 0.161 /um), 48 (k to 0.161 /um). Smoothing 50 um rms in path length; the MC is smoothed alike for the CTE columns (the Gaussian in Z_g of 25 um rms with the tilt exp(12 / T) of the inversion).
- Rates of g: 1 / lag at which g falls to 1/e and to 1/2. For the CTE g comes from a closure on the second moment and the kurtosis, y = tau^2 <Omega^2> / 2: Pade exp(-y / (1 + kappa y)), kappa = (kurtosis - 3) / 6 (kernel_analyse.pade), or the gamma mixture (1 + c y)^(-1 / c), c = (kurtosis - 3) / 3 (Gaussian phase statistics per path, gamma-distributed variance over the paths; for a kurtosis below 3 the Pade form). CTE with closure for Poiseuille only (the fourth moment was solved for that profile); for both profiles the closures on the MC's own moments, which isolates the closure error.

## Poiseuille

<Omega^2> (1/s^2), and ratios to the gated MC:

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| gated MC | 5.528e+05 | 1.415e+06 | 2.989e+06 | 5.593e+06 | 9.440e+06 | 1.456e+07 | 2.079e+07 | 3.536e+07 | 5.118e+07 | 6.599e+07 | 7.901e+07 |
| MC error (relative) | 1.1e-03 | 6.7e-04 | 3.5e-04 | 6.3e-04 | 6.0e-04 | 8.1e-04 | 9.8e-04 | 8.7e-04 | 1.2e-03 | 1.3e-03 | 1.2e-03 |
| MC smoothed alike / as it is | 0.933 | 0.913 | 0.914 | 0.923 | 0.937 | 0.950 | 0.960 | 0.976 | 0.984 | 0.990 | 0.993 |
| plain EHF / MC | 1.282 | 1.303 | 1.352 | 1.418 | 1.498 | 1.586 | 1.682 | 1.889 | 2.079 | 2.250 | 2.365 |
| CTE N = 32, w = 31.5 um / MC smoothed | 0.972 | 1.002 | 1.004 | 1.005 | 1.004 | 1.003 | 1.001 | 1.001 | 0.997 | 1.001 | 0.996 |
| CTE N = 48, w = 60 um / MC smoothed | 1.548 | 1.472 | 1.339 | 1.217 | 1.127 | 1.069 | 1.035 | 1.009 | 0.998 | 1.000 | 0.995 |
| CTE N = 48, w = 40 um / MC smoothed | 1.184 | 1.159 | 1.113 | 1.071 | 1.041 | 1.022 | 1.011 | 1.003 | 0.998 | 1.001 | 0.996 |
| CTE N = 48, w = 31.5 um / MC smoothed | 0.988 | 1.000 | 1.002 | 1.004 | 1.004 | 1.003 | 1.001 | 1.001 | 0.997 | 1.001 | 0.996 |
| CTE N = 48, w = 30 um / MC smoothed | 0.951 | 0.970 | 0.982 | 0.992 | 0.997 | 1.000 | 1.000 | 1.001 | 0.997 | 1.001 | 0.996 |
| CTE N = 48, w = 20 um / MC smoothed | 0.678 | 0.753 | 0.839 | 0.911 | 0.957 | 0.981 | 0.992 | 0.999 | 0.997 | 1.001 | 0.996 |

Kurtosis:

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| gated MC | 5.77 | 5.23 | 4.84 | 4.41 | 4.01 | 3.67 | 3.41 | 3.10 | 2.92 | 2.83 | 2.79 |
| MC error | 0.01 | 0.01 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| gated MC smoothed alike | 7.28 | 6.05 | 5.36 | 4.75 | 4.23 | 3.82 | 3.51 | 3.14 | 2.94 | 2.84 | 2.80 |
| plain EHF | 8.43 | 7.82 | 8.01 | 7.12 | 6.64 | 6.16 | 5.72 | 5.06 | 4.62 | 4.37 | 4.19 |
| CTE N = 48, w = 60 um | 6.16 | 4.94 | 4.46 | 4.14 | 3.87 | 3.62 | 3.41 | 3.11 | 2.94 | 2.83 | 2.80 |
| CTE N = 48, w = 40 um | 6.88 | 5.61 | 5.01 | 4.53 | 4.11 | 3.76 | 3.48 | 3.13 | 2.94 | 2.83 | 2.80 |
| CTE N = 48, w = 31.5 um | 7.48 | 6.12 | 5.38 | 4.75 | 4.22 | 3.81 | 3.51 | 3.14 | 2.94 | 2.83 | 2.80 |
| CTE N = 48, w = 30 um | 7.63 | 6.24 | 5.46 | 4.79 | 4.24 | 3.82 | 3.51 | 3.14 | 2.94 | 2.83 | 2.80 |
| CTE N = 48, w = 20 um | 9.21 | 7.41 | 6.15 | 5.13 | 4.39 | 3.88 | 3.54 | 3.14 | 2.95 | 2.83 | 2.80 |

Rates of g, ratio to the gated MC:

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| plain EHF, 1/e | 1.012 | 1.033 | 1.041 | 1.046 | 1.060 | 1.082 | 1.101 | 1.173 | 1.251 | 1.311 | 1.359 |
| plain EHF, 1/2 | 1.031 | 1.048 | 1.055 | 1.066 | 1.084 | 1.113 | 1.149 | 1.222 | 1.303 | 1.362 | 1.410 |
| CTE N = 48, w = 31.5 um, Pade, 1/e (MC smoothed) | 0.727 | 0.887 | 0.957 | 1.004 | 1.026 | 1.029 | 1.016 | 1.012 | 1.004 | 1.005 | 0.995 |
| CTE N = 48, w = 31.5 um, Pade, 1/2 (MC smoothed) | 0.884 | 0.950 | 0.985 | 1.004 | 1.008 | 1.008 | 1.004 | 0.996 | 0.999 | 0.990 | 0.989 |
| CTE N = 48, w = 40 um, gamma mixture, 1/e (MC smoothed) | 1.107 | 1.093 | 1.088 | 1.079 | 1.065 | 1.047 | 1.025 | 1.013 | 1.004 | 1.005 | 0.994 |
| CTE N = 48, w = 40 um, gamma mixture, 1/2 (MC smoothed) | 1.095 | 1.092 | 1.080 | 1.060 | 1.037 | 1.022 | 1.011 | 0.997 | 1.000 | 0.990 | 0.989 |
| CTE N = 48, w = 31.5 um, gamma mixture, 1/e (MC smoothed) | 0.951 | 0.966 | 0.997 | 1.024 | 1.035 | 1.032 | 1.018 | 1.012 | 1.004 | 1.005 | 0.995 |
| CTE N = 48, w = 31.5 um, gamma mixture, 1/2 (MC smoothed) | 0.961 | 0.981 | 1.001 | 1.012 | 1.011 | 1.009 | 1.005 | 0.996 | 0.999 | 0.990 | 0.989 |
| CTE N = 48, w = 30 um, gamma mixture, 1/e (MC smoothed) | 0.919 | 0.940 | 0.979 | 1.014 | 1.030 | 1.030 | 1.016 | 1.012 | 1.004 | 1.005 | 0.995 |
| CTE N = 48, w = 30 um, gamma mixture, 1/2 (MC smoothed) | 0.934 | 0.959 | 0.986 | 1.004 | 1.007 | 1.007 | 1.004 | 0.996 | 0.999 | 0.990 | 0.989 |
| Pade from the MC's own moments, 1/e (MC smoothed) | 0.778 | 0.898 | 0.958 | 1.002 | 1.024 | 1.026 | 1.015 | 1.011 | 1.005 | 1.004 | 0.997 |
| Pade from the MC's own moments, 1/2 (MC smoothed) | 0.910 | 0.956 | 0.985 | 1.002 | 1.005 | 1.006 | 1.004 | 0.995 | 1.001 | 0.989 | 0.991 |
| gamma mixture from the MC's own moments, 1/e (MC smoothed) | 0.977 | 0.972 | 0.998 | 1.022 | 1.033 | 1.030 | 1.017 | 1.011 | 1.005 | 1.004 | 0.997 |
| gamma mixture from the MC's own moments, 1/2 (MC smoothed) | 0.980 | 0.986 | 1.002 | 1.011 | 1.009 | 1.007 | 1.004 | 0.995 | 1.001 | 0.989 | 0.991 |

Largest |g_model - g_MC| over the lags with g > 0.05 (the MC as it is for the EHF, smoothed alike for the CTE and the closures):

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| plain EHF | 0.026 | 0.030 | 0.035 | 0.044 | 0.055 | 0.072 | 0.086 | 0.130 | 0.161 | 0.198 | 0.221 |
| CTE N = 48, w = 31.5 um, Pade | 0.220 | 0.122 | 0.085 | 0.036 | 0.014 | 0.025 | 0.028 | 0.019 | 0.015 | 0.004 | 0.002 |
| CTE N = 48, w = 31.5 um, gamma mixture | 0.023 | 0.034 | 0.023 | 0.012 | 0.025 | 0.033 | 0.031 | 0.019 | 0.015 | 0.004 | 0.002 |
| Pade from the MC's own moments | 0.204 | 0.116 | 0.083 | 0.037 | 0.012 | 0.024 | 0.028 | 0.018 | 0.016 | 0.003 | 0.001 |
| gamma mixture from the MC's own moments | 0.013 | 0.031 | 0.022 | 0.011 | 0.024 | 0.032 | 0.031 | 0.019 | 0.016 | 0.003 | 0.001 |
| MC noise of g at g about 0.5 (one gate bin) | 0.0005 | 0.0003 | 0.0002 | 0.0002 | 0.0002 | 0.0003 | 0.0003 | 0.0004 | 0.0004 | 0.0005 | 0.0004 |

## skewexp

<Omega^2> (1/s^2), and ratios to the gated MC:

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| gated MC | 3.841e+06 | 7.380e+06 | 1.186e+07 | 1.722e+07 | 2.301e+07 | 2.865e+07 | 3.373e+07 | 4.143e+07 | 4.637e+07 | 4.952e+07 | 5.234e+07 |
| MC error (relative) | 1.2e-03 | 1.1e-03 | 8.0e-04 | 6.4e-04 | 6.7e-04 | 6.4e-04 | 8.5e-04 | 1.0e-03 | 1.3e-03 | 2.0e-03 | 3.4e-03 |
| MC smoothed alike / as it is | 0.910 | 0.918 | 0.930 | 0.942 | 0.956 | 0.968 | 0.977 | 0.989 | 0.994 | 0.998 | 0.998 |
| plain EHF / MC | 1.239 | 1.231 | 1.236 | 1.238 | 1.236 | 1.221 | 1.191 | 1.096 | 0.972 | 0.869 | 0.836 |
| CTE N = 32, w = 31.5 um / MC smoothed | 0.972 | 1.002 | 1.005 | 1.005 | 1.005 | 1.006 | 1.006 | 1.007 | 1.005 | 1.013 | 1.010 |
| CTE N = 48, w = 60 um / MC smoothed | 1.562 | 1.497 | 1.368 | 1.243 | 1.150 | 1.090 | 1.054 | 1.023 | 1.012 | 1.014 | 1.011 |
| CTE N = 48, w = 40 um / MC smoothed | 1.186 | 1.165 | 1.120 | 1.077 | 1.047 | 1.029 | 1.019 | 1.011 | 1.006 | 1.013 | 1.010 |
| CTE N = 48, w = 31.5 um / MC smoothed | 0.988 | 1.000 | 1.003 | 1.004 | 1.005 | 1.006 | 1.006 | 1.007 | 1.005 | 1.013 | 1.010 |
| CTE N = 48, w = 30 um / MC smoothed | 0.951 | 0.969 | 0.981 | 0.991 | 0.998 | 1.002 | 1.004 | 1.006 | 1.004 | 1.013 | 1.010 |
| CTE N = 48, w = 20 um / MC smoothed | 0.677 | 0.750 | 0.834 | 0.906 | 0.954 | 0.980 | 0.993 | 1.003 | 1.003 | 1.012 | 1.009 |

Rates of g, ratio to the gated MC:

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| plain EHF, 1/e | 1.009 | 1.027 | 1.029 | 1.023 | 1.019 | 1.011 | 1.002 | 0.966 | 0.914 | 0.881 | 0.912 |
| plain EHF, 1/2 | 1.028 | 1.040 | 1.035 | 1.033 | 1.028 | 1.023 | 1.013 | 0.977 | 0.927 | 0.892 | 0.911 |
| Pade from the MC's own moments, 1/e (MC smoothed) | 0.833 | 0.866 | 0.891 | 0.923 | 0.955 | 0.972 | 0.983 | 0.995 | 0.996 | 0.997 | 0.995 |
| Pade from the MC's own moments, 1/2 (MC smoothed) | 0.937 | 0.943 | 0.951 | 0.968 | 0.980 | 0.991 | 0.992 | 0.995 | 0.998 | 1.000 | 0.999 |
| gamma mixture from the MC's own moments, 1/e (MC smoothed) | 0.988 | 0.952 | 0.963 | 0.980 | 0.998 | 1.004 | 1.011 | 1.018 | 1.018 | 1.017 | 1.014 |
| gamma mixture from the MC's own moments, 1/2 (MC smoothed) | 0.994 | 0.978 | 0.980 | 0.992 | 0.998 | 1.005 | 1.004 | 1.004 | 1.007 | 1.009 | 1.008 |

Largest |g_model - g_MC| over the lags with g > 0.05 (the MC as it is for the EHF, smoothed alike for the CTE and the closures):

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| plain EHF | 0.021 | 0.023 | 0.022 | 0.021 | 0.021 | 0.019 | 0.017 | 0.020 | 0.046 | 0.066 | 0.053 |
| Pade from the MC's own moments | 0.176 | 0.141 | 0.131 | 0.095 | 0.085 | 0.073 | 0.047 | 0.042 | 0.039 | 0.036 | 0.039 |
| gamma mixture from the MC's own moments | 0.006 | 0.042 | 0.050 | 0.035 | 0.025 | 0.017 | 0.008 | 0.006 | 0.008 | 0.010 | 0.008 |
| MC noise of g at g about 0.5 (one gate bin) | 0.0003 | 0.0003 | 0.0003 | 0.0003 | 0.0002 | 0.0002 | 0.0003 | 0.0003 | 0.0003 | 0.0006 | 0.0007 |

## Convergence of the CTE at the shallow gates (Poiseuille, <Omega^2> per gate)

| change | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| N = 32 / 48 - 1, w = 31.5 um (k to 0.161) | -1.6e-02 | +2.6e-03 | +2.3e-03 | +1.1e-03 | +4.8e-04 | +1.4e-04 | +1.4e-05 | -2.9e-05 | -2.5e-05 | +5.5e-05 | +1.3e-04 |
| N = 32, w = 60 um: k to 0.040 / to 0.161 - 1 | +1.1e-02 | -7.6e-03 | -1.5e-02 | -1.6e-02 | -1.1e-02 | -3.6e-03 | -1.5e-03 | -1.6e-03 | +2.3e-03 | -2.6e-04 | -2.2e-03 |
| N = 32, w = 60 um: k to 0.081 / to 0.161 - 1 | -2.8e-05 | -5.1e-05 | -4.1e-05 | -2.2e-05 | -7.3e-06 | -1.2e-05 | -3.1e-06 | +5.5e-06 | -9.1e-06 | -1.5e-06 | +8.5e-06 |
| N = 32, w = 31.5 um: k to 0.040 / to 0.161 - 1 | +1.4e-01 | -2.2e-02 | -1.2e-01 | -1.5e-01 | -1.2e-01 | -6.0e-02 | -2.5e-02 | -3.9e-03 | +5.8e-03 | -6.5e-04 | -5.6e-03 |
| N = 32, w = 31.5 um: k to 0.081 / to 0.161 - 1 | -5.3e-03 | -1.5e-02 | -1.3e-02 | -7.0e-03 | -2.5e-03 | -8.4e-04 | -1.5e-04 | +2.5e-04 | -4.2e-04 | +4.4e-05 | +4.1e-04 |
| N = 32, w = 20 um: k to 0.040 / to 0.161 - 1 | +4.4e-01 | +2.7e-02 | -2.3e-01 | -3.3e-01 | -3.0e-01 | -1.8e-01 | -8.0e-02 | -4.8e-03 | +7.1e-03 | -8.0e-04 | -6.8e-03 |
| N = 32, w = 20 um: k to 0.081 / to 0.161 - 1 | -5.5e-03 | -8.4e-02 | -9.1e-02 | -5.3e-02 | -1.9e-02 | -3.5e-03 | -3.2e-04 | +6.1e-04 | -1.0e-03 | +1.1e-04 | +9.9e-04 |
| N = 32, w = 31.5 um: without the noise floor / with - 1 | +0.0e+00 | +0.0e+00 | +0.0e+00 | -6.7e-06 | -6.8e-05 | -3.2e-04 | -8.6e-04 | -1.3e-03 | +4.9e-04 | -7.1e-04 | -2.0e-04 |

Ordinates, on the coarser Bromwich line (smoothing 100 um) and the wavenumbers to 0.040 /um that the N = 64 run has (for w = 31.5 um that range is too short for the value itself at the gates above 0.4 mm; the difference between the N on the same wavenumbers is what is shown):

| change | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| N = 32 / 64 - 1, w = 60 um | -4.4e-02 | -1.2e-02 | -8.9e-04 | +4.0e-04 | +2.1e-04 | +8.1e-05 | +1.5e-05 | +3.3e-04 | +8.2e-04 | +8.3e-06 | -2.0e-04 |
| N = 48 / 64 - 1, w = 60 um | -1.0e-02 | -3.0e-03 | -4.9e-04 | -3.5e-05 | +2.2e-05 | +2.6e-05 | -7.8e-07 | +3.4e-04 | +7.5e-04 | -4.5e-06 | -2.6e-04 |
| N = 32 / 64 - 1, w = 31.5 um | -5.0e-02 | -1.5e-02 | -1.3e-03 | +7.7e-04 | +4.7e-04 | +1.8e-04 | +3.7e-05 | +5.4e-04 | +1.2e-03 | +4.0e-05 | -2.4e-04 |
| N = 48 / 64 - 1, w = 31.5 um | -1.2e-02 | -3.9e-03 | -7.3e-04 | -6.3e-05 | +2.1e-05 | +2.7e-05 | -1.2e-05 | +5.0e-04 | +1.1e-03 | +3.3e-05 | -3.1e-04 |
| N = 32 / 64 - 1, k = 0 | -3.0e-02 | -5.7e-03 | -3.0e-04 | +6.3e-05 | +1.3e-05 | -6.7e-07 | -2.0e-06 | -8.7e-07 | -3.4e-09 | +5.7e-07 | +9.8e-07 |
| N = 48 / 64 - 1, k = 0 | -7.2e-03 | -1.5e-03 | -1.5e-04 | -7.4e-06 | -5.0e-07 | -4.1e-07 | -3.1e-07 | -1.1e-07 | +4.9e-09 | +8.3e-08 | +1.4e-07 |
