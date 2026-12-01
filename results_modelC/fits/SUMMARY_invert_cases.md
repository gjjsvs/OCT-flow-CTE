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
the matched case. Part of the scatter is Monte Carlo noise of the chain estimate. In the static case, the first 2^25
chains of the forward run and all 2^26 chains differ by 0.90-1.15 in G_wide(0) at 2.25-2.5 mm. The control-variate
run is that first half: same seed and batch size, and the chain sampling does not depend on v. So the two halves of
the run differ by -18 to +36 % at single planes, and the rate differs by up to 12 % at 2.25-2.75 mm.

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

## Baseline blood with gates to 3 mm (matched backdrop): far wall better, not fixed

Figure `invert_c_deep_blood.png`, table `invert_c_deep_blood.md`. Same MC data as the 2 mm fit, planes to 3 mm (60),
medium to 2 mm, library and forward run `../deep_blood` (2^22 / 2^26 chains, Lmax 6100 um), start = plain-EHF fit to
2 mm.

| fit | chi2/n (true profile, separate run) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | sigma_v per band |
|---|---|---|---|---|---|---|
| C, 20 deg, gates to 2 mm | 2.01 (2.23) | +0.2 (0.6) | +1.5 (1.5) | -5.3 (12.1) | +50.9 (59.1) | 0.1 / 0.3 / 0.8 / 8.6 |
| C, 20 deg, gates to 3 mm | 3.34 (5.09) | +0.2 (0.3) | +2.1 (2.8) | -10.5 (11.8) | +38.8 (46.8) | 0.1 / 0.2 / 0.6 / 1.8 |

- Outer iterations: chi2/n 8.84 / 3.40 / 3.34; far wall +26.2 / +30.9 / +38.8, 1-1.5 mm -6.9 / -9.3 / -10.5. The
  far-wall error grew with each update of the n = 1 correction and the chain offset at the estimate.
- The profile keeps the bump next to the far wall (5.4 mm/s at 1.80 mm, true 1.8) and dips at 1.2-1.25 mm
  (3.9 mm/s, true 4.7-4.8). Down to 0.9 mm it is within 4 % of v_max, as with gates to 2 mm.
- Why (`chi2_true_own.py`, `logs/chi2_true_deep_blood.log`): with the fit's own model the true profile has chi2/n
  10.18 against 3.34 at the estimate. The whole difference comes from 1.5 to 3 mm (data chi2 per band 1.5-2 / 2-2.5 /
  2.5-3 mm: 2442 / 5830 / 5471 at the true profile against 993 / 1458 / 1150). Two Monte Carlo estimates of model C at
  the true profile disagree there. They are not independent: the library (2^22 chains) and the control-variate run
  (2^25) are the first chains of the separate run (2^26, same seed).
  - the fit's own model (library + offset of the 2^25 run at the estimate) against the separate 2^26 run: rate
    0.97 / 1.22 / 1.00 / 0.96 at 2.25 / 2.5 / 2.75 / 2.95 mm, 1.06 at 1.95 mm;
  - the separate run against the data: rate 1.04-1.24 at single planes from 1.9 to 3 mm, mean excess 7-9 %.
  Both differences are entirely in the wide part: the n = 1 class does not reach these gates.
  The data noise is about 3 % of the rate per plane there: a 7.6 % rate error costs chi2 140-270 over 25 lags. So the
  model error at the deep gates is a systematic excess of 7-9 % plus Monte Carlo noise of 4-7 % sd per plane in the
  separate run, and up to 22 % between the two estimates. That is two to several times the data noise.
- Reading: the gates beyond the far wall do carry the far-wall velocity (previous section), but in the current model
  they also carry Monte Carlo noise and a systematic rate excess larger than the data noise. With residuals weighted
  by the data noise only, the fit uses its new leverage on the far-wall coefficients to follow that model error.
  The extra gates cut the far-wall error from +51 to +39 % and the formal sigma_v from 8.6 to 1.8 %, but the bias
  remains model error, not lack of information.

Options for the next step:
1. Less chain noise at the same model: control-variate run and library with more chains (2^27: noise / 2, GPU time
   x 4 per outer iteration, the deep blood fit from 2 h to about 6 h).
2. Smooth the wide part over neighbouring gates below the channel (the true G_wide(Z_g) is smooth there), which cuts
   the plane-to-plane noise without changing the physics.
3. Find the systematic 7-9 % excess: forward runs to 3 mm at other theta_c (15 / 25 / 30 deg, about 30 min GPU each).
4. Weight the residuals by data and model noise (declined earlier as a first option because it complicates the model).
5. Synthetic test: invert model-C output at the true profile, which shows how far the deep gates can determine the
   far wall when the model is exact up to its Monte Carlo noise.

Decision (Gijs, 1 Dec 2026): 3 and 5 first, then 2, then 4. Also use longer paths: the MC rate keeps rising to the
deepest gate (blood, matched backdrop: 7.2e3 / 8.2e3 / 9.3e3 / 10.1e3 / 11.3e3 /s at Z_g = 1 / 2 / 3 / 4 / 5.95 mm;
data noise sigma 0.005-0.009 to 3 mm, 0.009-0.023 from 3.5 to 6 mm), so gates to 6 mm (the MC limit) are used.
Gates beyond 6 mm would need a new gated MC run.

## Skewed profile (gates to 3 mm) and 1 mm tube (gates to 2 mm), matched backdrop

`run_deep_gates.bat`, finished 30 Nov 2026 21:13. Gates go 1 mm below the channel in both cases. Figure
`invert_c_cases_deep.png`, table `invert_c_cases_deep.md`; forward comparisons `../deep_skew/fwd_deep_skew.*` and
`../deep_D1000/fwd_deep_D1000.*` (model C at the true profile, 2^26 chains, seed 2). D1000: v_max = 10 mm/s, so its
errors are in % of 10 mm/s.

Forward model C / MC at the true profile (rate; absolute signal):

| case | rate at 0.3 / 0.5 / 0.7 / 1.0 / 1.3 / 1.6 / 1.9 mm | below the channel | signal |
|---|---|---|---|
| skew 0.8 (peak at 0.70 mm) | 1.03 / 0.97 / 0.93 / 0.96 / 0.99 / 1.05 / 1.13 | 1.17 / 1.04 / 1.01 at 2.2 / 2.5 / 2.8 mm | 0.97-1.10 to 2.2 mm; 0.94 / 0.82 at 2.5 / 2.8 mm |
| D1000, 10 mm/s | 1.03 / 0.99 / 0.95 / 1.09 (to 1.0 mm) | 1.01 / 1.08 / 0.95 at 1.3 / 1.6 / 1.9 mm | 0.97-1.09 to 1.0 mm; 0.84 / 0.73 / 0.70 at 1.3 / 1.6 / 1.9 mm |

| fit | chi2/n (true profile, separate run) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | sigma_v per band |
|---|---|---|---|---|---|---|
| skew, plain EHF, z 2000 (start) | 55.2 (363) | -6.7 (7.4) | -11.2 (9.9) | +22.0 (22.4) | +44.8 (52.9) | |
| skew, C 20 deg, gates to 3 mm | 3.54 (6.58) | +0.4 (0.7) | +3.6 (5.4) | +22.8 (24.0) | +30.0 (29.6) | 0.2 / 0.3 / 0.6 / 1.6 |
| D1000, plain EHF, z 1000 (start) | 83.1 (153) | -12.9 (12.2) | +7.4 (24.7) | - | - | |
| D1000, C 20 deg, gates to 2 mm | 2.87 (4.92) | +0.9 (1.1) | +6.9 (49.9) | - | - | 0.3 / 0.6 |

- Outer iterations: skew chi2/n 6.26 / 3.64 / 3.54, errors stable from the first (1-1.5 mm +25.3 / +24.2 / +22.8);
  D1000 3.71 / 2.91 / 2.87 (0.5-1 mm median +9.1 / +8.2 / +6.9).
- Skew: model C fixes the near half (to 1 mm within 4 %, plain EHF -7 to -11 %), but not the far half, where the true
  profile falls from 4.4 to 0.2 mm/s (1.0 to 1.9 mm). The estimate stays at 4.4 mm/s at 1.3 mm (true 3.1) and 2.0 mm/s
  at 1.9 mm (true 0.2): +23 / +30 % in the last two bands, against +22 / +45 % for the plain EHF. The forward model's
  largest rate excess is in the same place (1.13 at 1.9 mm, 1.17 at 2.2 mm).
- D1000: within 2 % of 10 mm/s to 0.6 mm (plain EHF -13 %); the last quarter is wrong, with a bump of 13 mm/s at
  0.93 mm (true 2.6). Below the tube model C has only 0.70-0.84 of the MC signal.
- Same pattern as the baseline: the profile is recovered to a few hundred um past the velocity maximum; beyond that the
  far side follows model errors at the deepest gates.
- Own-model check (`chi2_true_own.py`, `logs/chi2_true_deep_cases.log`): neither fit is in a local minimum. With the
  fit's own model the true profile has chi2/n 9.29 (skew) and 14.7 (D1000), against 3.54 and 2.87 at the estimates.
  The difference sits at the gates past the velocity maximum and below the channel: skew data chi2 per band 1.5-2 /
  2-2.5 / 2.5-3 mm 3066 / 3563 / 4846 at the true profile against 976 / 1260 / 1624; D1000 1-1.5 / 1.5-2 mm 9405 / 4410
  against 1080 / 1372. There the data are slower than model C at the true profile (data / separate run, rate): skew
  0.92 / 0.89 / 0.97 / 0.86 at 1.95 / 2.25 / 2.5 / 2.75 mm; D1000 0.92 / 0.90 / 0.93 / 0.94 / 0.93 at 1.0 / 1.25 / 1.5 /
  1.75 / 1.95 mm. The fit's own model and the separate run agree within 2 % to 2 mm in skew (0.92-0.93 at 2.25-2.5 mm)
  and within 5 % in D1000 to 1.75 mm (0.89 at 1.95 mm). So the main error is the systematic rate excess of model C at
  deep gates (7-14 %), seen now in all three geometries, with Monte Carlo noise on top. This is what the theta_c scan
  with gates to 6 mm (option 3) is meant to explain.

## Pending (queued in this order, one GPU job at a time)

- Deep gates: skew to 3 mm, D1000 to 2 mm: done (section above).
- Option 3 at gates to 6 mm (`run_deep6_fwd.bat`, `../deep6_blood`): theta_c 20 with library (seed 2), theta_c 20
  seed 3 (synthetic data), theta_c 15 / 25 / 30; forward comparison with the MC to 6 mm.
- Option 5 (`make_synth.py`, `run_synth.bat`): synthetic data = model C at the true profile, seed 3 (independent of
  the seed-2 library and control-variate runs), with the MC noise level; inverted with gates to 3 mm and to 6 mm.
- Baseline blood (MC data) with gates to 6 mm (`run_deep6_invert.bat`): done 1 Dec 2026 08:50 (section below).
- Static retry from the generic start (`run_static_generic.bat`): done 1 Dec 2026 12:02 (section below).
- Matched backdrop and skewed profile from the generic start (`run_generic_cases.bat`): done 1 Dec 2026 19:20 (last section).
- Static backdrop with gates to 6 mm (`run_static6.bat`): queued after the noise-remedy runs.

## Option 5, gates to 3 mm: done (1 Dec 2026, details in SUMMARY_smooth.md)

Exact-model test (synthetic data = model C seed 3 + MC-level noise, fit with the seed-2 library and control-variate
runs): chi2/n 3.17 (true profile 3.73); error 0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm -0.0 (0.1), +0.4 (6.8), -29.5 (30.8),
-10.1 (11.0). The far half fails even without physics error. Cause: the chain noise of model C is 2-13 times the data
noise variance beyond 1 mm (`smooth_noise_check.py`), and the residuals are weighted by the data noise only. Option 2
(smoothing the wide part over gates, `--smooth-wide 200`) cuts it 4-12 times to 3 mm at negligible bias; queued for the
synthetic test and the MC data with gates to 6 mm (`run_smooth_wide.bat`).

## Baseline blood, MC data, gates to 6 mm: done (1 Dec 2026)

`run_deep6_invert.bat` (spec `../deep6_spec_blood.json`): model C, theta_c 20, library and control-variate run from
`../deep6_blood` (seed 2, 2^22 / 2^25 chains, gates to 6 mm, 27.2 M library vertices), start = plain-EHF fit to 2 mm,
3 outer iterations, 4.1 h. Figure `invert_c_deep6_blood.png` (blood fits with gates to 2 / 3 / 6 mm, and the two
synthetic fits of SUMMARY_smooth.md), table `invert_c_deep6_blood.md`.

| fit | chi2/n (true profile, separate run) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | sigma_v per band |
|---|---|---|---|---|---|---|
| C 20 deg, gates to 2 mm | 2.01 (2.23) | +0.2 (0.6) | +1.5 (1.5) | -5.3 (12.1) | +50.9 (59.1) | |
| C 20 deg, gates to 3 mm | 3.34 (5.09) | +0.2 (0.3) | +2.1 (2.8) | -10.5 (11.8) | +38.8 (46.8) | |
| C 20 deg, gates to 6 mm | 7.13 (7.06) | +0.5 (0.8) | +0.4 (3.7) | -1.3 (3.7) | +46.9 (51.7) | 0.2 / 0.2 / 0.3 / 0.5 |

- Outer iterations: chi2/n 18.43 / 7.48 / 7.13; 1.5-2 mm +46.6 / +48.4 / +46.9 %. The offsets of the control-variate
  run agree to three decimals between the outer iterations (as in the earlier fits: library and control-variate run
  are nested, so the offset is set mostly by the extra chains).
- v_est - v_true in % of v_max at 1.0 / 1.25 / 1.5 / 1.75 / 1.95 mm: +3 / -3 / +12 / +53 / +60 (gates to 3 mm: -7 / -15
  / +9 / +57 / +40; to 2 mm: +1 / -18 / +23 / +59 / +68). The 6 mm fit is closer to 1.5 mm (rms 3.7 % at 1-1.5 mm,
  against 11.8 % with gates to 3 mm), but the far wall is as wrong as before: all three fits stay at 4.8-5.1 mm/s at
  1.75 mm, where the true profile has 2.2 mm/s.
- The 60 extra planes (3-6 mm) do not carry the far-wall velocity into the fit. Instead they add the largest model
  noise: chi2/n per 0.5 mm band at the estimate 1.5 / 3.0 / 4.2 / 3.2 / 3.7 / 5.3 (0-3 mm) and 6.8 / 21.9 / 6.9 / 7.2 /
  9.3 / 12.8 (3-6 mm).
- Own-model check (`chi2_true_own.py`, `logs/chi2_true_deep6_blood.log`, CPU 18 min): with the fit's own model the true
  profile has chi2/n 36.7 against 7.13 at the estimate, so this is not a local minimum. The difference sits beyond
  3 mm (data chi2 per band 3-3.5 / ... / 5.5-6 mm 21050 / 12981 / 28402 / 18876 / 17643 / 4530 at the true profile
  against 1765 / 5683 / 1805 / 1870 / 2409 / 3331) and at 1.5-2.5 mm (2355 / 4362 against 822 / 955). Single planes
  carry much of it (3.25 mm +10 490, 4.2 mm +20 072, 5.1 mm +11 864). At the true profile the fit's own model differs
  from the separate 2^26-chain run in the rate of the wide part by +8 / -10 / +29 % at 1.95 / 2.25 / 2.5 mm.
  Same signature as the 6 mm synthetic test (SUMMARY_smooth.md): the v-dependence of the 2^22-chain library is noisy
  at the deep gates, and the fit follows it.
- With the separate run, which does not depend on the fit, the true profile scores slightly better than the estimate
  (7.06 against 7.13). With gates to 3 mm it scored worse (5.09 against 3.34). So the extra gates do not make the data
  prefer the wrong profile; the fit's own model does. The data / separate run rate at the true profile is 0.96 / 0.92 /
  1.01 / 0.94 / 0.90 at 1.95 / 2.25 / 2.5 / 2.75 / 2.95 mm: the systematic excess of model C at the deep gates
  (previous sections) is still there.
- Reading: the gates beyond the far wall are not used well with the present library. The smoothed fits
  (`run_smooth_wide.bat`, queued) address the control-variate noise; the library noise needs smoothing plus a larger
  library (SUMMARY_smooth.md, `run_lib24.bat`, prepared, not run).

## Static backdrop, retry from the generic start: far half much better (1 Dec 2026)

`run_static_generic.bat`: model C, theta_c 20, gates to 3 mm, static medium to 3 mm (`../case_static`, library 2^22
chains, 21.8 M vertices), generic start (half-sine on the known channel, v = A sin(pi z / D) for z < D, A by grid
search: 4159 um/s), depth continuation in the first outer iteration (gates to 1 / 2 / 3 mm), 3 outer iterations, 3.2 h.
Figure `invert_c_static_retry.png`, table `invert_c_static_retry.md`.

| fit | chi2/n (true profile, separate run) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | sigma_v per band |
|---|---|---|---|---|---|---|
| plain EHF, z 3000 | 31.3 (577) | -56.2 (54.3) | -68.5 (67.1) | -63.6 (62.0) | -36.1 (31.4) | |
| C 20 deg, EHF start (first fit) | 19.57 (7.22) | -35.3 (35.1) | -35.6 (35.4) | -41.7 (38.7) | -20.1 (20.9) | |
| C 20 deg, generic start | 6.79 (7.22) | +0.0 (0.7) | -1.2 (2.2) | -10.1 (11.4) | +2.3 (15.8) | 0.2 / 0.3 / 0.8 / 1.4 |

- Outer iterations: chi2/n 8.09 / 6.84 / 6.79; 1-1.5 mm -7.5 / -8.4 / -10.1 %, 1.5-2 mm +5.2 / +3.2 / +2.3 %.
- v_est - v_true in % of v_max at 1.0 / 1.25 / 1.5 / 1.75 / 1.95 mm: -5 / -18 / +2 / +2 / +29 (matched backdrop, gates to
  3 mm, EHF start: -7 / -15 / +9 / +57 / +40). A dip at 1.25 mm and a bump of +29-34 % at 1.9 mm remain, but at 1.75 mm
  the estimate is 2.27 mm/s (true 2.19) where all matched-backdrop fits give 4.8-5.1 mm/s. This is the best far half of
  any fit to MC data so far.
- With the fit's own model (`chi2_true_own.py`, `logs/chi2_true_static_g.log`) the true profile scores 12.10 against 6.79
  at the estimate; the difference is at 1.5-3 mm (data chi2 per band 1.5-2 / 2-2.5 / 2.5-3 mm 2425 / 9559 / 5070 against
  1004 / 6087 / 1623). With the separate run the true profile also scores a little worse (7.22). At the true profile
  the data are slower than the separate run below the channel (rate 0.96 / 0.85 / 0.99 / 0.91 / 0.91 at 1.95 / 2.25 /
  2.5 / 2.75 / 2.95 mm): the systematic rate excess of model C at deep gates is present with the static backdrop too.
- Caveat: the start is closer to the truth than the plain-EHF start of the matched fits. The half-sine uses the known
  channel depth and differs from the parabola by at most 5 % of the peak (here 17 % low in amplitude). So the
  comparison with the matched backdrop is not yet on equal terms. Queued (Gijs, 1 Dec 2026): matched backdrop and
  skewed profile from the generic start, gates to 3 mm (`run_generic_cases.bat`), and the static backdrop with gates to
  6 mm (`run_static6.bat`, with a new model-C forward run and library for a 6 mm static medium).

## Matched backdrop and skewed profile from the generic start (1 Dec 2026)

`run_generic_cases.bat` (spec `../generic_spec_cases.json`): as the static retry (model C, theta_c 20, gates to 3 mm,
generic start with depth continuation, 3 outer iterations), now on the matched-backdrop blood data and the skewed
profile, with the same libraries and forward runs as their EHF-start fits (`../deep_blood`, `../deep_skew`). 2.7 h each.
The grid search gave a half-sine amplitude of 5570 um/s for both (static: 4159 um/s). Figure
`invert_c_generic_cases.png` (matched / static / skew, plain EHF, model C from the EHF start, model C from the generic
start), table `invert_c_generic_cases.md`.

| fit | chi2/n (true profile, separate run) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | sigma_v per band |
|---|---|---|---|---|---|---|
| matched, C, EHF start | 3.34 (5.09) | +0.2 (0.3) | +2.1 (2.8) | -10.5 (11.8) | +38.8 (46.8) | 0.1 / 0.2 / 0.6 / 1.8 |
| matched, C, generic start | 3.24 (5.09) | +0.3 (0.5) | +1.1 (2.6) | -10.9 (13.6) | +32.1 (50.3) | 0.1 / 0.2 / 0.6 / 1.9 |
| static, C, generic start | 6.79 (7.22) | +0.0 (0.7) | -1.2 (2.2) | -10.1 (11.4) | +2.3 (15.8) | 0.2 / 0.3 / 0.8 / 1.4 |
| skew, C, EHF start | 3.54 (6.58) | +0.4 (0.7) | +3.6 (5.4) | +22.8 (24.0) | +30.0 (29.6) | 0.2 / 0.3 / 0.6 / 1.6 |
| skew, C, generic start | 3.11 (6.58) | +0.3 (0.8) | +2.0 (4.9) | +27.9 (40.3) | +46.3 (46.3) | 0.2 / 0.3 / 0.7 / 1.9 |

v_est - v_true in % of v_max at 0.25 / 0.5 / 0.7 / 1.0 / 1.25 / 1.5 / 1.75 / 1.95 mm (v_est at 1.75 mm in brackets):

| fit | errors | v_est (true) at 1.75 mm |
|---|---|---|
| matched, EHF start | -0 / +1 / +3 / -7 / -15 / +9 / +57 / +40 | 5.05 (2.19) mm/s |
| matched, generic start | -0 / +1 / +1 / -6 / -15 / +12 / +39 / +70 | 4.13 (2.19) mm/s |
| static, generic start | -1 / +2 / -0 / -5 / -18 / +2 / +2 / +29 | 2.27 (2.19) mm/s |
| skew, EHF start | -0 / +2 / +2 / +9 / +23 / +34 / +25 / +28 | 2.04 (0.78) mm/s |
| skew, generic start | -0 / +2 / +0 / +7 / +28 / +62 / +47 / +34 | 3.12 (0.78) mm/s |

- Outer iterations: matched chi2/n 6.16 / 3.15 / 3.24, 1.5-2 mm +16.9 / +26.2 / +32.1 %; skew 9.20 / 3.27 / 3.11,
  1-1.5 mm +32.0 / +30.1 / +27.9 %. After the first outer iteration (with depth continuation) the matched fit was
  closest to the truth in the far half; the later updates of Delta and the chain offset moved it towards the EHF-start
  result.
- Matched against static, both from the generic start: the matched fit ends where the EHF-start fit did (dip at
  1.25 mm, far-wall bump: 4.1 / 4.0 mm/s at 1.75 / 1.95 mm, true 2.2 / 0.5), while the static fit has the far half to
  1.75 mm. The start does not explain the difference. The backdrop probably does not either (corrected the same
  evening; the first version of this section said it did, without checking the data): the two MC data sets are the
  same to 2.4 mm (P0 and rate static / matched 0.99-1.02 at single gates to 2.25 mm; paths with z_max > 2 mm carry
  0 / 3 / 7 / 10 % of the signal at 2.25 / 2.5 / 2.75 / 2.95 mm, and the rate differs by 1-4 % there), while the two
  model-C runs at the true profile differ by 2-5 % at 1-2 mm and 4-23 % below the channel (G(0) and rate;
  independent chain realisations, since the medium depth changes the chain sampling). So the far-half difference
  between the two fits is more likely the chain noise of two different libraries than light from below the channel.
  Light from below becomes a large share only deeper (MC P0 static / matched 1.15 / 1.41 / 1.93 / 2.59 at 3 / 4 / 5 /
  5.9 mm), i.e. in the static fit with gates to 6 mm (`run_static6.bat`, queued). The order mix (MC Hwide at 30 / 60 /
  90 deg) is the same for both backdrops within 0.02 per band to 6 mm.
- Skew: the generic start is worse in the far half (+62 % at 1.5 mm: 5.1 mm/s, true 2.0). The symmetric half-sine is
  far from this profile there, and the fit stays close to it. Its chi2/n is lower than that of the EHF-start fit (3.11
  against 3.54) with a worse profile: the data with the present model do not fix the far half, and the prior decides.
  The generic prior is not a safe default when the profile may be skewed.
- Own-model check (`chi2_true_own.py`, `logs/chi2_true_generic_cases.log`): neither fit is in a local minimum. With the
  fit's own model the true profile has chi2/n 11.14 (matched) and 12.57 (skew) against 3.24 and 3.11 at the estimates;
  the difference sits at 1.5-3 mm (matched data chi2 per band 1.5-2 / 2-2.5 / 2.5-3 mm 2871 / 4505 / 7598 at the true
  profile against 925 / 1379 / 1083; skew 4596 / 4669 / 7083 against 629 / 765 / 1629). At the true profile the data
  are slower than the separate run below the channel (matched 0.91 / 0.95 / 0.94 / 0.81 / 0.96 at 1.95 / 2.25 / 2.5 /
  2.75 / 2.95 mm; skew 0.92 / 0.89 / 0.97 / 0.86 / 0.96), and the fit's own model differs from the separate run by up
  to 8 % (matched) and 26 % (skew, 0.74 at 2.5 mm) in the wide-part rate. Same picture as all earlier fits: the
  systematic rate excess of model C at deep gates plus library noise, not the start.
