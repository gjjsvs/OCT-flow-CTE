# Validation of the mu_s reweighting (validate_kernel_mus.py)

(1) static library with d against the one used so far: identical (21784721 vertices; d stored: True)
    matched library with d against the one used so far: identical
(2) reweighted at (35, 35) against the static moments: S0 max rel. difference 0.0e+00
(2) reweighted at (35, 35) against the static moments: SM max rel. difference 3.2e-14
(2) reweighted at (35, 35) against the static moments: SQ_true max rel. difference 1.7e-13
(2) reweighted at (35, 35) against the static moments: SR_true max rel. difference 5.8e-14
    passes: 0 s

relative standard error of W0 per band from the per-chain sums: static 35/mm 0.0069 0.0177 0.0327 0.0522 0.0684 0.0972; matched 0.0066 0.0182 0.0332 0.0465 0.0750 0.0877; static 30/mm 0.0076 0.0162 0.0341 0.0426 0.0574 0.0724

(3) static library reweighted to mu_2 = 0 against the matched library (bands 0-0.5 ... 2.5-3 mm; ratio | (difference) / sigma from the library halves | the same with sigma from the per-chain sums)
    W0 = Sum W per chain:   1.016 1.013 0.978 1.079 0.987 1.009  | +6.2 +0.5 -1.7 +1.3 -0.1 +0.1  | +1.6 +0.5 -0.5 +1.1 -0.1 +0.1
    <Q> at the true profile: 0.995 1.021 1.000 1.304 0.923 0.999  | -0.3 +0.5 +0.0 +1.1 -0.9 -0.0

(4) static library reweighted 35 -> 30/mm against the library sampled at 30/mm (bands 0-0.5 ... 2.5-3 mm; ratio | (difference) / sigma from the library halves | the same with sigma from the per-chain sums; reference W0 times 0.8571 (units))
    W0 = Sum W per chain:   1.000 1.017 0.986 1.061 0.946 0.952  | -0.0 +1.0 -0.4 +0.9 -0.4 -0.5  | -0.0 +0.7 -0.3 +0.9 -0.6 -0.4
    <Q> at the true profile: 1.022 1.004 1.054 1.047 0.950 1.021  | +0.4 +0.1 +0.3 +0.2 -0.4 +0.2

(5) matched libraries, seeds 2, 4, 5, 6, 7 (2^22 chains each); per band 0-0.5 ... 2.5-3 mm
    seed 2: W0 / mean 0.996 0.996 1.017 0.956 1.005 1.114  | <Q> / mean 1.001 1.002 0.996 1.001 0.961 0.924
    seed 4: W0 / mean 0.999 1.019 1.018 0.939 1.028 0.949  | <Q> / mean 1.020 1.013 1.017 1.012 0.961 0.899
    seed 5: W0 / mean 0.997 0.986 0.992 1.082 1.035 0.884  | <Q> / mean 1.009 0.993 0.967 1.025 1.064 1.060
    seed 6: W0 / mean 1.003 0.996 0.985 1.015 0.966 1.015  | <Q> / mean 0.968 1.001 1.053 0.970 1.038 1.075
    seed 7: W0 / mean 1.005 1.004 0.988 1.008 0.966 1.038  | <Q> / mean 1.003 0.991 0.966 0.992 0.976 1.042
    relative sd over the seeds (one library): W0 0.0040 0.0121 0.0162 0.0561 0.0330 0.0876  (per-chain estimate, seed 2: 0.0066 0.0182 0.0332 0.0465 0.0750 0.0877);  <Q> 0.0196 0.0088 0.0366 0.0207 0.0479 0.0820
    (3) again: static library reweighted to mu_2 = 0 against the mean of the five (ratio | difference / (seed sd x 1.095))
    W0:  1.012 1.009 0.995 1.032 0.992 1.124  | +2.8 +0.7 -0.3 +0.5 -0.2 +1.3
    <Q>: 0.996 1.023 0.997 1.306 0.887 0.923  | -0.2 +2.4 -0.1 +13.5 -2.2 -0.9
