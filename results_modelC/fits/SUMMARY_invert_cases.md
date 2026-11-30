# Model-C inversion of the three new cases and of gates beyond the far wall (Claude, 30 Nov 2026)

Method as in SUMMARY_invert_c.md (theta_c = 20 deg, frozen-path library 2^22 chains, control-variate run 2^25 chains
per outer iteration, n = 1 correction from model A, 3 outer iterations, B-spline with 10 inner knots, lam = 1). MC data:
../../results_mcG12_cases/SUMMARY_mc_cases.md. Errors: median (rms) of v_est - v_true in % of v_max per band.

New in the code (`run_model_c.py --zgate`, `invert_model_c.py`): the gates may extend below the modelled medium
(zfit > zmod). The medium (channel + matched backdrop) ends at the channel bottom; the gates go 1 mm deeper. Those
gates get no EHF plane; their n = 1 term is model A, cut at the medium (`ehf_delay.gate_profile(..., zcut)`), and
almost all of their signal comes from the wide chains (orders n >= 2), whose path-length range now follows the gates
(`Lmax = 2 zgate + 100`). With zgate = zmax the old results are reproduced bit for bit.

## Forward model C against the MC at gates to 3 mm (`plot_thc_scan.py --zmax 3000`)

Rate of g, model C / MC, mean +- sd over the planes per 0.5 mm band of Z_g (2^26 chains, at the true profile):

| case | 0-0.5 | 0.5-1 | 1-1.5 | 1.5-2 | 2-2.5 | 2.5-3 mm |
|---|---|---|---|---|---|---|
| blood, matched backdrop (`../deep_blood/fwd_deep_blood.png`) | 1.00 +- 0.03 | 0.97 +- 0.01 | 0.99 +- 0.02 | 1.03 +- 0.05 | 1.07 +- 0.04 | 1.09 +- 0.07 |
| blood, static backdrop (`../case_static/fwd_static.png`) | 1.00 +- 0.03 | 0.98 +- 0.01 | 1.00 +- 0.02 | 1.03 +- 0.03 | 1.09 +- 0.07 | 1.11 +- 0.05 |

Below the channel the model decorrelates 6-11 % faster than the MC on average, with 4-7 % plane-to-plane scatter
(single planes up to 1.24). The signal (absolute scale) is 0.95-1.05 to 2.5 mm and falls to 0.8-0.9 at 2.8-3 mm in
the matched case. Part of the scatter is Monte Carlo noise of the chain estimate: two chain runs at the same profile
(2^25 and 2^26 chains, static case) differ by 0.90-1.15 in G_wide(0) and up to 12 % in the rate at 2.25-2.75 mm.

## Do gates beyond the far wall see the far-wall velocity? (`jac_farwall.py`)

Norm of the Jacobian column (residual g / sigma per um/s of the spline coefficient) per band of Z_g, at the true
profile, with the case's library and the EHF (n = 1); Delta and the wide offset set to zero (they are additive and
fixed in a fit, so they enter only through G(0)). Coefficient 4 (support from 364 um) is the mid-channel reference;
8-11 have their support from 1091 / 1273 / 1455 / 1636 um to the far wall (2 mm).

Matched backdrop, the baseline geometry (`logs/jac_farwall_blood.log`, library `../deep_blood/paths`):

| coef | 1-1.5 | 1.5-2 | 2-2.5 | 2.5-3 mm | all gates | gates <= 2 mm |
|---|---|---|---|---|---|---|
| 4 | 6.3e-2 | 5.3e-2 | 5.5e-2 | 5.1e-2 | 1.4e-1 | 1.2e-1 |
| 8 | 1.2e-3 | 1.0e-2 | 1.4e-2 | 1.7e-2 | 2.4e-2 | 1.0e-2 |
| 9 | 6e-5 | 8.9e-3 | 2.1e-2 | 1.7e-2 | 2.8e-2 | 8.9e-3 |
| 10 | 2e-8 | 2.6e-3 | 1.1e-2 | 1.3e-2 | 1.7e-2 | 2.6e-3 |
| 11 | 8e-13 | 3.5e-4 | 4.3e-3 | 6.4e-3 | 7.7e-3 | 3.5e-4 |

Static backdrop (`logs/jac_farwall_static.log`):

| coef | 1-1.5 | 1.5-2 | 2-2.5 | 2.5-3 mm | all gates | gates <= 2 mm |
|---|---|---|---|---|---|---|
| 4 | 6.5e-2 | 7.0e-2 | 5.3e-2 | 5.8e-2 | 1.5e-1 | 1.3e-1 |
| 8 | 2.5e-3 | 1.4e-2 | 2.3e-2 | 1.7e-2 | 3.2e-2 | 1.4e-2 |
| 9 | 1.0e-4 | 1.2e-2 | 2.6e-2 | 1.8e-2 | 3.4e-2 | 1.2e-2 |
| 10 | 1e-8 | 4.8e-3 | 1.4e-2 | 1.6e-2 | 2.1e-2 | 4.8e-3 |
| 11 | 8e-12 | 8.5e-4 | 7.4e-3 | 8.3e-3 | 1.1e-2 | 8.5e-4 |

The gates from 2 to 3 mm carry most of the sensitivity to the last three coefficients, in both geometries. In the
matched geometry the column norm of coefficient 11 grows 22-fold (information about 480-fold) when they are added,
that of 10 6.7-fold, 9 3.2-fold, 8 2.3-fold; static backdrop 13 / 4.5 / 2.9 / 2.3-fold. The far wall stays weaker
than mid-channel (coefficient 11 at 1/19 (matched) and 1/14 (static) of coefficient 4 over all gates), but it is no
longer 1/100-1/400 as with gates to 2 mm (the matched value of 3.5e-4 at <= 2 mm agrees with the 2.3e-4 found at the
fit estimate, `SUMMARY_invert_c.md`). So the long paths that turn in the channel, seen at gates below it, do carry
the far-wall velocity, as Gijs expected from the rising MC rate.

## Static backdrop, first model-C fit (start = plain-EHF fit to 3 mm): failed

| fit | chi2/n (true profile, separate run) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm |
|---|---|---|---|---|---|
| plain EHF, z 3000 | 31.3 | -56.2 (54.3) | -68.5 (67.1) | -63.6 (62.0) | -36.1 (31.4) |
| C, 20 deg, EHF start | 19.57 (7.22) | -35.3 (35.1) | -35.6 (35.4) | -41.7 (38.7) | -20.1 (20.9) |

- The plain EHF cannot describe gates below 2 mm (rate EHF / MC 3.1-3.4 there, see fwd_static.md), and its fit is
  unusable as a start: negative velocity near the probe (-2.0 mm/s at 80 um, true +0.8) and a maximum of 1.5 mm/s.
- Model C started from it and stayed in that basin: v_est is negative from 0 to about 190 um (-1.1 mm/s at 42 um, true
  +0.4), 0.5-0.65 of the truth in mid-channel, and 1.3-2.8 x the truth at 1.88-1.96 mm. Each outer iteration converged
  (LM chi2 change < 1e-5), chi2/n 24.5 / 19.9 / 19.6.
- The true profile in the separate forward run has chi2/n 7.22, far below 19.6. The fit misfits the shallowest gates
  that the true profile fits (chi2 at 50 / 100 / 150 um lower by 9300 / 6400 / 2800 at the true profile).
- With the fit's own model (library + saved offsets, `chi2_true_own.py`, `logs/chi2_true_static.log`) the true
  profile scores worse (22.97, mostly from 1.5-3 mm). That number is not decisive here: Delta (n = 1) is held at
  the wrong estimate (n = 1 rate at the true profile 0.53-0.58 of model A below 2 mm). The wide part also differs
  between the two chain runs, as above.
- Conclusion: a failure of the start, not of the forward model at the true profile. Retry queued after the deep-gate
  runs: generic start with depth continuation (`run_static_generic.bat`, output
  `invc_blood_static_zg6000_cap15_C_th20_z3000_n26g`). The first fit is kept.

## Pending

- Deep gates: blood (matched) to 3 mm, skew to 3 mm, D1000 to 2 mm (`run_deep_gates.bat`, started 30 Nov 2026 about 15:10).
- Static retry from the generic start.
