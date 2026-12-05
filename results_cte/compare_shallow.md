# Shallow gates of the blood channel: the plain EHF and the correlation transfer against the gated MC (compare_cte_shallow.py)

Blood (GK alpha 0.49, g 0.96, mu_s 35/mm), 2 mm channel, 5 mm/s, beam radius 30 um focused at 1 mm. Gate bins of 50 um (100 um bins hide the steep rise of <Omega^2> with depth). <Omega^2> from the two-term fit of g over the lags with 1 - g < 0.08, kurtosis <Omega^4> / <Omega^2>^2 from the four-term fit over 1 - g < 0.5, for the MC and the EHF alike; for the CTE the moments themselves.
- EHF: ehf_fast.EHFfast with the real phase function at the true profile, per plane on the MC's 5 um gate grid, summed over the bin with its own power (lateral grid nfine = 80: the default 10 leaves the small-lag curvature 2-12 % high).
- CTE: run_cte_beam.py --set shallow --T 8000 --s 50 (900 um slab, exact for these gates), exit along z, lateral weight exp(-rho^2 / w^2) (the beam: w = 31.5 um at these depths, from the mode's radius 31.7 um at the surface and 30.1-31.7 um at the last collision); N = 32 (k to 0.161 /um). Smoothing 50 um rms in path length; the MC is smoothed alike for the CTE columns (the Gaussian in Z_g of 25 um rms with the tilt exp(12 / T) of the inversion).
- Rates of g: 1 / lag at which g falls to 1/e and to 1/2. For the CTE g is the closure exp(-y / (1 + kappa y)), y = tau^2 <Omega^2> / 2, kappa = (kurtosis - 3) / 6 (kernel_analyse.pade), Poiseuille only (the fourth moment was solved for that profile).

## Poiseuille

<Omega^2> (1/s^2), and ratios to the gated MC:

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| gated MC | 5.840e+05 | 1.476e+06 | 3.095e+06 | 5.759e+06 | 9.671e+06 | 1.485e+07 | 2.113e+07 | 3.575e+07 | 5.156e+07 | 6.635e+07 | 7.929e+07 |
| MC error (relative) | 1.1e-03 | 6.7e-04 | 3.3e-04 | 6.4e-04 | 6.0e-04 | 8.2e-04 | 1.0e-03 | 8.7e-04 | 1.2e-03 | 1.4e-03 | 1.2e-03 |
| MC smoothed alike / as it is | 0.930 | 0.913 | 0.914 | 0.924 | 0.937 | 0.950 | 0.961 | 0.976 | 0.985 | 0.990 | 0.993 |
| plain EHF / MC | 1.283 | 1.305 | 1.355 | 1.422 | 1.502 | 1.591 | 1.686 | 1.894 | 2.084 | 2.254 | 2.367 |
| CTE N = 32, w = 60 um / MC smoothed | 1.451 | 1.414 | 1.294 | 1.181 | 1.099 | 1.048 | 1.018 | 0.998 | 0.990 | 0.994 | 0.991 |
| CTE N = 32, w = 40 um / MC smoothed | 1.107 | 1.115 | 1.076 | 1.040 | 1.015 | 1.001 | 0.994 | 0.992 | 0.990 | 0.995 | 0.992 |
| CTE N = 32, w = 31.5 um / MC smoothed | 0.923 | 0.962 | 0.970 | 0.975 | 0.979 | 0.983 | 0.985 | 0.990 | 0.990 | 0.996 | 0.992 |
| CTE N = 32, w = 30 um / MC smoothed | 0.888 | 0.933 | 0.950 | 0.964 | 0.973 | 0.980 | 0.983 | 0.990 | 0.990 | 0.996 | 0.992 |
| CTE N = 32, w = 20 um / MC smoothed | 0.630 | 0.727 | 0.815 | 0.888 | 0.935 | 0.962 | 0.975 | 0.988 | 0.990 | 0.996 | 0.993 |

Kurtosis:

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| gated MC | 5.71 | 5.20 | 4.82 | 4.39 | 3.99 | 3.66 | 3.40 | 3.09 | 2.92 | 2.83 | 2.79 |
| MC error | 0.01 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| gated MC smoothed alike | 7.16 | 6.00 | 5.32 | 4.72 | 4.20 | 3.80 | 3.50 | 3.13 | 2.94 | 2.84 | 2.80 |
| plain EHF | 8.31 | 7.75 | 7.96 | 7.06 | 6.60 | 6.12 | 5.70 | 5.05 | 4.61 | 4.37 | 4.19 |
| CTE N = 32, w = 60 um | 6.24 | 4.94 | 4.46 | 4.14 | 3.87 | 3.62 | 3.41 | 3.11 | 2.94 | 2.83 | 2.80 |
| CTE N = 32, w = 40 um | 6.99 | 5.60 | 5.00 | 4.52 | 4.10 | 3.76 | 3.48 | 3.13 | 2.94 | 2.83 | 2.80 |
| CTE N = 32, w = 31.5 um | 7.61 | 6.11 | 5.37 | 4.75 | 4.22 | 3.81 | 3.51 | 3.14 | 2.94 | 2.83 | 2.80 |
| CTE N = 32, w = 30 um | 7.77 | 6.22 | 5.45 | 4.79 | 4.24 | 3.82 | 3.51 | 3.14 | 2.94 | 2.83 | 2.80 |
| CTE N = 32, w = 20 um | 9.42 | 7.37 | 6.11 | 5.11 | 4.38 | 3.88 | 3.54 | 3.14 | 2.95 | 2.83 | 2.80 |

Rates of g, ratio to the gated MC:

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| plain EHF, 1/e | 1.014 | 1.034 | 1.041 | 1.047 | 1.059 | 1.084 | 1.102 | 1.174 | 1.253 | 1.312 | 1.360 |
| plain EHF, 1/2 | 1.033 | 1.049 | 1.057 | 1.067 | 1.085 | 1.114 | 1.152 | 1.225 | 1.304 | 1.363 | 1.411 |
| CTE N = 32, w = 40 um, closure, 1/e (MC smoothed) | 0.877 | 1.013 | 1.040 | 1.045 | 1.042 | 1.032 | 1.013 | 1.006 | 1.000 | 1.002 | 0.992 |
| CTE N = 32, w = 40 um, closure, 1/2 (MC smoothed) | 0.983 | 1.047 | 1.049 | 1.037 | 1.020 | 1.008 | 1.002 | 0.991 | 0.995 | 0.987 | 0.988 |
| CTE N = 32, w = 31.5 um, closure, 1/e (MC smoothed) | 0.664 | 0.868 | 0.941 | 0.987 | 1.011 | 1.017 | 1.006 | 1.005 | 1.000 | 1.002 | 0.993 |
| CTE N = 32, w = 31.5 um, closure, 1/2 (MC smoothed) | 0.834 | 0.931 | 0.968 | 0.989 | 0.994 | 0.995 | 0.995 | 0.990 | 0.995 | 0.987 | 0.988 |
| CTE N = 32, w = 30 um, closure, 1/e (MC smoothed) | 0.615 | 0.837 | 0.921 | 0.976 | 1.006 | 1.014 | 1.005 | 1.004 | 1.000 | 1.002 | 0.993 |
| CTE N = 32, w = 30 um, closure, 1/2 (MC smoothed) | 0.803 | 0.907 | 0.953 | 0.980 | 0.990 | 0.993 | 0.994 | 0.990 | 0.995 | 0.987 | 0.988 |
| closure from the MC's own moments, 1/e (MC smoothed) | 0.796 | 0.901 | 0.962 | 1.002 | 1.024 | 1.027 | 1.015 | 1.010 | 1.005 | 1.004 | 0.997 |
| closure from the MC's own moments, 1/2 (MC smoothed) | 0.916 | 0.959 | 0.987 | 1.003 | 1.006 | 1.005 | 1.004 | 0.995 | 1.000 | 0.989 | 0.992 |

## skewexp

<Omega^2> (1/s^2), and ratios to the gated MC:

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| gated MC | 4.001e+06 | 7.586e+06 | 1.212e+07 | 1.752e+07 | 2.330e+07 | 2.892e+07 | 3.397e+07 | 4.159e+07 | 4.646e+07 | 4.961e+07 | 5.238e+07 |
| MC error (relative) | 1.2e-03 | 1.1e-03 | 7.8e-04 | 6.5e-04 | 6.3e-04 | 6.8e-04 | 8.3e-04 | 1.1e-03 | 1.4e-03 | 2.1e-03 | 3.6e-03 |
| MC smoothed alike / as it is | 0.910 | 0.919 | 0.930 | 0.943 | 0.957 | 0.968 | 0.978 | 0.990 | 0.995 | 0.997 | 0.998 |
| plain EHF / MC | 1.238 | 1.231 | 1.236 | 1.238 | 1.235 | 1.220 | 1.190 | 1.093 | 0.969 | 0.867 | 0.837 |
| CTE N = 32, w = 60 um / MC smoothed | 1.482 | 1.458 | 1.340 | 1.222 | 1.135 | 1.079 | 1.046 | 1.019 | 1.009 | 1.013 | 1.010 |
| CTE N = 32, w = 40 um / MC smoothed | 1.123 | 1.134 | 1.097 | 1.059 | 1.033 | 1.019 | 1.011 | 1.007 | 1.004 | 1.012 | 1.009 |
| CTE N = 32, w = 31.5 um / MC smoothed | 0.934 | 0.975 | 0.983 | 0.988 | 0.992 | 0.996 | 0.999 | 1.003 | 1.002 | 1.011 | 1.009 |
| CTE N = 32, w = 30 um / MC smoothed | 0.898 | 0.945 | 0.962 | 0.975 | 0.985 | 0.992 | 0.997 | 1.002 | 1.002 | 1.011 | 1.009 |
| CTE N = 32, w = 20 um / MC smoothed | 0.637 | 0.733 | 0.821 | 0.894 | 0.942 | 0.971 | 0.986 | 0.999 | 1.001 | 1.011 | 1.008 |

Rates of g, ratio to the gated MC:

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| plain EHF, 1/e | 1.011 | 1.027 | 1.027 | 1.023 | 1.019 | 1.011 | 1.001 | 0.965 | 0.913 | 0.881 | 0.914 |
| plain EHF, 1/2 | 1.029 | 1.040 | 1.035 | 1.033 | 1.028 | 1.022 | 1.012 | 0.976 | 0.926 | 0.892 | 0.913 |

## Convergence of the CTE at the shallow gates (Poiseuille, <Omega^2> per gate)

| change | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| N = 32, w = 60 um: k to 0.040 / to 0.161 - 1 | +1.1e-02 | -7.6e-03 | -1.5e-02 | -1.6e-02 | -1.1e-02 | -3.6e-03 | -1.5e-03 | -1.6e-03 | +2.3e-03 | -2.6e-04 | -2.2e-03 |
| N = 32, w = 60 um: k to 0.081 / to 0.161 - 1 | -2.8e-05 | -5.1e-05 | -4.1e-05 | -2.2e-05 | -7.3e-06 | -1.2e-05 | -3.1e-06 | +5.5e-06 | -9.1e-06 | -1.5e-06 | +8.5e-06 |
| N = 32, w = 31.5 um: k to 0.040 / to 0.161 - 1 | +1.4e-01 | -2.2e-02 | -1.2e-01 | -1.5e-01 | -1.2e-01 | -6.0e-02 | -2.5e-02 | -3.9e-03 | +5.8e-03 | -6.5e-04 | -5.6e-03 |
| N = 32, w = 31.5 um: k to 0.081 / to 0.161 - 1 | -5.3e-03 | -1.5e-02 | -1.3e-02 | -7.0e-03 | -2.5e-03 | -8.4e-04 | -1.5e-04 | +2.5e-04 | -4.2e-04 | +4.4e-05 | +4.1e-04 |
| N = 32, w = 20 um: k to 0.040 / to 0.161 - 1 | +4.4e-01 | +2.7e-02 | -2.3e-01 | -3.3e-01 | -3.0e-01 | -1.8e-01 | -8.0e-02 | -4.8e-03 | +7.1e-03 | -8.0e-04 | -6.8e-03 |
| N = 32, w = 20 um: k to 0.081 / to 0.161 - 1 | -5.5e-03 | -8.4e-02 | -9.1e-02 | -5.3e-02 | -1.9e-02 | -3.5e-03 | -3.2e-04 | +6.1e-04 | -1.0e-03 | +1.1e-04 | +9.9e-04 |
| N = 32, w = 31.5 um: without the noise floor / with - 1 | +0.0e+00 | +0.0e+00 | +0.0e+00 | -6.7e-06 | -6.8e-05 | -3.2e-04 | -8.6e-04 | -1.3e-03 | +4.9e-04 | -7.1e-04 | -2.0e-04 |
