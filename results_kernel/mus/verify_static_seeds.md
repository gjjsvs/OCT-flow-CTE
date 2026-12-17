# Model C with a static backdrop: is the error at the 2-3 mm gates chain noise? Check of the record (17 Dec 2026)

Asked by Gijs on 17 Dec 2026, after the models doc said that this "has not been established". It had been: the analysis
of 4 Dec 2026 is on master (results_kernel/mus/SUMMARY_mus.md, section "mu_2 scans with eleven pooled libraries", with
static_seed_moments.md, seed_rate_spread.md, diag_scan_pool11.md), not in this worktree, whose copy of SUMMARY_mus.md
stops on 3 Dec. I wrote the sentence in the doc on 16 Dec from the worktree's copy without looking on master. This file
rechecks the numbers from the saved runs (`verify_static_seeds.py <master checkout>`, CPU, seconds; output below). No
new runs.

## What the saved runs say

1. Pooling reduces the noise, as remembered. Kernel fits of the static MC data (N_a = 2, gates to 3 mm, kappa at the
   estimate), one static library (pooled with five matched ones below 2 mm) against six static libraries (seeds 2,
   8-12; eleven libraries in all): chi2/n at the true mu_2 = 35/mm 3.07 -> 2.30, at mu_2 = 0 2.01 -> 1.96; matched data
   3.03 -> 2.35 at 35/mm. With six libraries the three data sets come in the right order of mu_2.
2. The profile error does not move: band medians +0.5 / -0.6 / -2.6 / -2.2 % of v_max with one static library,
   +0.5 / -0.7 / -2.6 / -2.1 with six (mu_2 = 35/mm). So the error that the 2-3 mm gates bring is not the chain noise
   of the single static library.
3. The seed-2 static library is not an outlier at 2-3 mm: against seeds 8-12 its <Q> is 0.86 / 1.04 (z -0.8 / +0.7) and
   its W0 0.96 / 1.17 (z -1.1 / +1.2) at 2-2.5 / 2.5-3 mm. It is one at 1.5-2 mm (<Q> +24 %, z +2.3: the single chain
   of SUMMARY_mus.md), which is what pooling below 2 mm removed.
4. Model C at the true profile decorrelates 6-9 % faster than the MC at 2-3 mm, in independent sets of chains and with
   either backdrop. Rate of the data / rate of the model, band means at 2.0-2.25 / 2.25-2.5 / 2.5-2.75 / 2.75-3.0 mm:
   static, separate run (seed 2, 2^26 chains) 0.929 / 0.914 / 0.895 / 0.911; static, seeds 8-12 pooled (5 x 2^22)
   0.936 / 0.914 / 0.940 / 0.927 (sd of the pooled five, from the seed spread: 0.035 / 0.031 / 0.018 / 0.013);
   matched, seven 2^26-chain runs pooled 0.925 / 0.935 / 0.929 / 0.914 (sd of one run 0.009 / 0.014 / 0.026 / 0.021).
   That is model C's physics at gates below the far wall, not chain noise and not the backdrop.
5. Single gates of one run are another matter. The 0.85 at 2.25 mm quoted for the separate static run
   (SUMMARY_invert_cases.md: 0.96 / 0.85 / 0.99 / 0.91 / 0.91 at 1.95 / 2.25 / 2.5 / 2.75 / 2.95 mm; reproduced here as
   0.961 / 0.848 / 0.987 / 0.912 / 0.914) is a one-gate dip: 0.968 at 2.20 mm and 0.952 at 2.30 mm, and the same run
   has 0.799 at 2.45 mm and 0.826 at 2.60 mm. The 2^22-chain runs scatter by 7-18 % (sd) at single gates. So that
   drop was an outlier of one run at one gate. The run was the seed-2 static run, not a seed-3 one.
6. Seed 3 (the truth of the exact-model test, matched backdrop; SUMMARY_smooth.md, seed ensemble) is not an outlier
   among the seven 2^26-chain runs at the gates of the dip: at 1.15-1.4 mm its smoothed rate is 0.995 of the mean of
   the other six (z -0.7). The pointer in SUMMARY_smooth.md (seeds 4-7 decorrelate 1-2.6 % faster than seed 3 at
   1.2-1.4 mm) holds for seeds 4, 6, 7 (band means 1.012-1.016) but not for seed 5 (1.003) or the two seed-2 runs
   (0.995, 1.002), and the fits with seeds 2 and 5 dip as deeply (-48, -40 % at 1.1 mm). So the rates do not show that
   the seed-3 chain noise causes the dip; the data-noise draw of the synthetic set or the method remain, undecided.
   Seed 3's largest deviation is at 1.9-2.1 mm: 0.979 of the others (z -2.5; one of several bands looked at).

Caveats: z values use the sd of five or six runs with heavy-tailed chain weights, so they are rough; the sd of the
pooled static runs is the seed spread of the band means divided by sqrt(5), not a resampling of the pooled estimate.
The kernel model of the fits is 3.5-4 % too fast at 2.0-2.25 mm (SUMMARY_mus.md on master), less than the 6-9 % of the
forward run, because the fit shifts the profile to absorb part of it.

## Output of verify_static_seeds.py

```
== 1. Static backdrop, model C at the true profile: rate of the MC data / rate of the model, single gates (unsmoothed)
                                       1950   2250   2500   2750   2950
  separate run, seed 2, 2^26          0.961  0.848  0.987  0.912  0.914
  library run, seed 2, 2^22           0.884  0.854  0.946  0.882  0.824
  library run, seed 8, 2^22           0.825  0.933  0.900  0.847  0.858
  library run, seed 9, 2^22           0.794  0.991  0.839  1.052  0.957
  library run, seed 10, 2^22          0.841  0.964  0.937  0.941  0.852
  library run, seed 11, 2^22          0.979  0.782  0.494  0.928  0.788
  library run, seed 12, 2^22          0.900  0.987  0.906  0.943  0.837
    sd over seeds 8-12                0.073  0.087  0.183  0.073  0.061
  pooled seeds 8-12 (5 x 2^22)        0.856  0.920  0.852  0.921  0.859
  pooled six (6 x 2^22)               0.860  0.905  0.868  0.916  0.851
  wide power G_wide(0), seed-2 library run / separate 2^26 run:  1.079  0.999  0.675  1.286  1.255
  every gate from 1.9 mm, data / model:
                                      1900  1950  2000  2050  2100  2150  2200  2250  2300  2350  2400  2450  2500  2550  2600  2650  2700  2750  2800  2850  2900  2950  3000
  separate run, seed 2, 2^26         0.915 0.961 0.973 0.983 0.925 0.922 0.968 0.848 0.952 0.918 0.911 0.799 0.987 0.985 0.826 0.908 0.842 0.912 0.909 0.911 0.916 0.914 0.906
  pooled seeds 8-12                  0.865 0.856 1.015 0.876 0.967 0.899 1.018 0.920 0.979 1.013 0.932 0.794 0.852 0.947 0.976 0.967 0.888 0.921 0.904 1.014 0.894 0.859 0.962
  pooled six                         0.888 0.860 1.004 0.933 0.949 0.912 0.997 0.905 0.984 1.008 0.923 0.801 0.868 0.946 0.932 0.981 0.893 0.916 0.882 0.976 0.906 0.851 1.116
  band means (mm):                   1.00-1 1.50-2 2.00-2 2.25-2 2.50-2 2.75-3
  separate run, seed 2, 2^26          0.999  0.968  0.929  0.914  0.895  0.911
  pooled seeds 8-12                   0.993  0.970  0.936  0.914  0.940  0.927
  pooled six                          0.997  0.958  0.939  0.917  0.934  0.946
  library run, seed 2                 1.016  0.920  0.991  0.935  0.909  1.016
  library run, seed 8                 0.971  0.976  0.991  0.971  0.972  0.946
  library run, seed 9                 1.026  0.994  0.968  0.846  0.908  0.892
  library run, seed 10                1.008  0.924  0.814  0.970  0.985  0.934
  library run, seed 11                0.999  1.014  0.987  0.852  0.963  0.970
  library run, seed 12                0.980  0.959  1.007  0.982  1.016  0.931
    sd over seeds 8-12                0.022  0.034  0.079  0.069  0.039  0.028
    sd of the five pooled             0.010  0.015  0.035  0.031  0.018  0.013

== 2. Matched backdrop, model C at the true profile: rate of the MC data / rate of the model, single gates (unsmoothed)
                                       1950   2250   2500   2750   2950
  seed 2 (3 mm medium), 2^26          0.912  0.952  0.942  0.805  0.964
  seed 4 (3 mm medium), 2^26          0.967  0.966  0.934  0.789  0.959
  seed 5 (3 mm medium), 2^26          0.935  0.936  0.917  0.946  0.812
  seed 6 (3 mm medium), 2^26          0.953  0.950  0.898  1.045  0.791
  seed 7 (3 mm medium), 2^26          0.910  0.851  0.873  0.927  0.900
  seed 2 (6 mm medium), 2^26          0.962  0.922  1.010  0.939  0.900
  seed 3 (6 mm medium), 2^26          1.007  0.914  0.917  0.959  0.879
    mean of the seven ratios          0.950  0.927  0.927  0.916  0.887
    sd over the seven runs            0.034  0.038  0.043  0.090  0.066
  pooled seven (7 x 2^26)             0.949  0.925  0.925  0.910  0.877
  band means (mm):                   1.00-1 1.50-2 2.00-2 2.25-2 2.50-2 2.75-3
  seed 2 (3 mm medium)                1.008  0.974  0.934  0.947  0.903  0.948
  seed 4 (3 mm medium)                0.996  0.966  0.938  0.918  0.894  0.927
  seed 5 (3 mm medium)                1.002  0.981  0.916  0.938  0.924  0.885
  seed 6 (3 mm medium)                1.001  0.980  0.924  0.937  0.961  0.916
  seed 7 (3 mm medium)                0.996  0.968  0.919  0.917  0.960  0.902
  seed 2 (6 mm medium)                1.006  0.981  0.917  0.955  0.944  0.934
  seed 3 (6 mm medium)                1.007  0.982  0.934  0.938  0.930  0.915
  pooled seven                        1.002  0.975  0.925  0.935  0.929  0.914
    sd over the seven runs            0.005  0.007  0.009  0.014  0.026  0.021

== 3. Is the seed-3 run (truth of the exact-model test) an outlier? Rate of each run / mean rate of the six other runs
  smoothed as in the fits (200 um x Z / 1 mm from 1 mm)
                                        800    900   1000   1100   1200   1300   1400   1500   1600   1800   2000   mean 1.1-1.4
  seed 2 (3 mm medium)                0.966  1.000  0.996  0.999  0.986  0.980  0.992  0.992  0.983  0.999  1.015   0.9892 (z -1.7)
  seed 4 (3 mm medium)                1.013  1.003  1.003  0.996  1.007  1.008  1.017  1.011  1.020  1.015  1.000   1.0073 (z +1.0)
  seed 5 (3 mm medium)                1.020  1.003  1.005  1.005  1.008  0.989  1.000  0.994  1.012  0.990  0.997   0.9978 (z -0.3)
  seed 6 (3 mm medium)                0.998  0.978  0.991  0.994  1.001  1.011  1.002  0.997  0.988  1.003  1.005   1.0052 (z +0.7)
  seed 7 (3 mm medium)                1.003  1.011  1.005  1.007  1.011  1.016  1.004  0.994  0.986  1.011  1.012   1.0106 (z +1.7)
  seed 2 (6 mm medium)                0.978  0.997  0.995  0.993  0.995  1.000  0.997  1.008  1.005  0.989  0.994   0.9951 (z -0.7)
  seed 3 (6 mm medium)                1.024  1.008  1.004  1.006  0.991  0.996  0.987  1.005  1.005  0.994  0.977   0.9949 (z -0.7)
  z of seed 3 per gate                 +1.2   +0.8   +0.7   +1.1   -1.0   -0.3   -1.6   +0.6   +0.4   -0.7   -2.9
  MC data / mean of the seven         1.020  1.011  1.018  1.010  1.010  1.000  0.995  0.991  0.995  0.968  0.960
  unsmoothed
                                        800    900   1000   1100   1200   1300   1400   1500   1600   1800   2000   mean 1.1-1.4
  seed 2 (3 mm medium)                0.966  1.000  1.000  0.981  0.963  0.973  0.991  1.010  1.005  0.982  1.046   0.9879 (z -1.7)
  seed 4 (3 mm medium)                1.013  1.003  1.015  0.998  0.975  1.050  0.963  1.058  0.981  0.991  0.996   1.0052 (z +0.6)
  seed 5 (3 mm medium)                1.020  1.003  0.999  1.036  1.017  1.032  0.958  1.037  0.998  0.984  1.014   0.9938 (z -0.7)
  seed 6 (3 mm medium)                0.998  0.978  0.982  0.995  1.003  0.977  1.008  0.955  0.990  0.976  0.974   1.0083 (z +1.0)
  seed 7 (3 mm medium)                1.003  1.011  0.984  1.007  1.026  1.021  1.026  0.951  1.024  1.022  1.029   1.0128 (z +1.8)
  seed 2 (6 mm medium)                0.978  0.997  1.011  0.988  0.986  0.991  1.028  1.035  1.022  1.006  0.994   0.9972 (z -0.3)
  seed 3 (6 mm medium)                1.024  1.008  1.010  0.995  1.030  0.957  1.027  0.957  0.980  1.040  0.948   0.9949 (z -0.6)
  z of seed 3 per gate                 +1.2   +0.8   +0.8   -0.3   +1.3   -1.5   +0.9   -1.0   -1.2   +2.5   -2.2
  MC data / mean of the seven         1.020  1.011  1.020  1.011  1.013  1.006  0.986  0.995  1.004  0.968  0.972

== 4. Kernel fits of the static MC data, N_a = 2, gates to 3 mm: one static library pooled below 2 mm (pool6) against six static libraries (pool11)
  pool6   mu_2 =  0.00: chi2/n 2.013, a = 4956 -137, band medians +0.5 / -0.2 / -1.5 / -1.3
  pool6   mu_2 = 35.00: chi2/n 3.073, a = 4913 -214, band medians +0.5 / -0.6 / -2.6 / -2.2
  pool11  mu_2 =  0.00: chi2/n 1.961, a = 4953 -142, band medians +0.5 / -0.2 / -1.5 / -1.3
  pool11  mu_2 = 35.00: chi2/n 2.299, a = 4914 -200, band medians +0.5 / -0.7 / -2.6 / -2.1
  matched pool6: chi2/n 0: 2.024 8.75: 2.160 17.5: 2.329 26.25: 2.573 35: 3.030
  matched pool11: chi2/n 0: 1.800 8.75: 1.867 17.5: 1.983 26.25: 2.136 35: 2.353
  musb17.5 pool11: chi2/n 0: 1.850 8.75: 1.906 17.5: 2.009 26.25: 2.158 35: 2.380
contrast: mean rate ratio (run / mean of all seven) at 0.75-1.05 mm minus that at 1.15-1.4 mm; and the ratio at 1.9-2.1 mm
  s2 3mm   contrast +0.0020 (z +0.3);  1.9-2.1 mm 1.0164 (z +1.6)
  s4 3mm   contrast -0.0039 (z -0.6);  1.9-2.1 mm 0.9951 (z -0.4)
  s5 3mm   contrast +0.0081 (z +1.4);  1.9-2.1 mm 1.0011 (z +0.1)
  s6 3mm   contrast -0.0087 (z -1.5);  1.9-2.1 mm 1.0021 (z +0.2)
  s7 3mm   contrast -0.0059 (z -0.9);  1.9-2.1 mm 1.0131 (z +1.1)
  s2 6mm   contrast -0.0007 (z -0.1);  1.9-2.1 mm 0.9935 (z -0.5)
  s3 6mm   contrast +0.0090 (z +1.6);  1.9-2.1 mm 0.9788 (z -2.5)
pairwise, fit seed / seed-3 truth, smoothed rates, band means 0.75-1.05 | 1.15-1.4 mm
  s2 3mm   0.9884 | 0.9953
  s4 3mm   1.0007 | 1.0137
  s5 3mm   1.0022 | 1.0031
  s6 3mm   0.9943 | 1.0120
  s7 3mm   1.0005 | 1.0155
  s2 6mm   0.9924 | 1.0019

static library moments at (35, 35): seed 2 against seeds 8-12, bands 0-0.5 ... 2.5-3 mm
  W0 per chain: seed 2 / mean(8-12) 1.008 1.010 0.982 1.019 0.957 1.167   z +1.1 +0.6 -0.6 +0.5 -1.1 +1.2   rel sd 0.007 0.014 0.026 0.038 0.037 0.123
  <Q> true   : seed 2 / mean(8-12) 0.988 1.010 0.971 1.237 0.860 1.042   z -0.7 +0.3 -0.8 +2.3 -0.8 +0.7   rel sd 0.014 0.033 0.032 0.093 0.164 0.053
```
