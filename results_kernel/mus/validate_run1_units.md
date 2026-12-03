# Validation of the mu_s reweighting (validate_kernel_mus.py)

(1) static library with d against the one used so far: identical (21784721 vertices; d stored: True)
    matched library with d against the one used so far: identical
(2) reweighted at (35, 35) against the static moments: S0 max rel. difference 0.0e+00
(2) reweighted at (35, 35) against the static moments: SM max rel. difference 3.2e-14
(2) reweighted at (35, 35) against the static moments: SQ_true max rel. difference 1.7e-13
(2) reweighted at (35, 35) against the static moments: SR_true max rel. difference 5.8e-14
    passes: 5577 s

(3) static library reweighted to mu_2 = 0 against the matched library (bands 0-0.5 ... 2.5-3 mm; ratio, then (difference) / sigma from the library halves)
    W0 = Sum W per chain:   1.016 1.013 0.978 1.079 0.987 1.009  | +6.2 +0.5 -1.7 +1.3 -0.1 +0.1
    <Q> at the true profile: 0.995 1.021 1.000 1.304 0.923 0.999  | -0.3 +0.5 +0.0 +1.1 -0.9 -0.0

(4) static library reweighted 35 -> 30/mm against the library sampled at 30/mm (bands 0-0.5 ... 2.5-3 mm; ratio, then (difference) / sigma from the library halves)
    W0 = Sum W per chain:   0.857 0.872 0.845 0.910 0.811 0.816  | -2.8 -7.5 -4.9 -1.3 -1.6 -2.1
    <Q> at the true profile: 1.022 1.004 1.054 1.047 0.950 1.021  | +0.4 +0.1 +0.3 +0.2 -0.4 +0.2
