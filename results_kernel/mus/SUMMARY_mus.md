# Kernel model at other scattering coefficients: validation of the mu_s reweighting (3 Dec 2026)

Asked by Gijs: fit the velocity profile and the scattering coefficients of the flow (mu_1, z < D = 2 mm) and of the
background (mu_2, z > D) with the kernel model. The kernel model's mu-dependent parts (kernel K(Z_g), wide level W0,
Pade kappa) come from a model-C path library; `kernel_mus.py` reweights one library, sampled at mu_ref = 35/mm, to other
(mu_1, mu_2) instead of sampling new ones:

    r = prod_i mu(z_i) / mu_ref  x  exp(-f_w Sum_legs [(mu_1 - mu_ref) l_1 + (mu_2 - mu_ref) l_2])  x  X' / X

(i over the wide events, l_1 and l_2 the leg lengths above and below D, f_w the wide fraction of the phase function,
X the overlap of the dressed in and out beams, which depends on mu along them). The libraries now store the lateral
distance d of each vertex from the beam axis (`run_lib_d.bat`), which X' needs. Units: model C's signal is per mu_s of the
first wide event, so a reweighted library stays in units of mu_ref; a library sampled at mu' is in units of mu' and is
multiplied by mu' / mu_ref before a comparison. The n = 1 EHF term is scaled by mu(Z) / mu_ref (`kernel_mus.EHFlayer`).

## Validation (`validate_kernel_mus.py` -> validate.md)

Bands 0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 / 2-2.5 / 2.5-3 mm (gate depth). W0 = Sum W per chain; <Q> = Sum W Q / Sum W at the true
(Poiseuille) profile, Q the tau^2 coefficient of -ln g of a score.

1. The libraries with d hold the same chains as the ones used so far (static and matched, bit-identical).
2. Identity: reweighted at (35, 35), the moments reproduce the static library's to 3e-14 (S0 exactly).
3. Static library reweighted to mu_2 = 0 (non-scattering below the channel) against the matched library (other chains):
   W0 ratio 1.016 / 1.013 / 0.978 / 1.079 / 0.987 / 1.009, within 1.6 sigma of the per-chain standard error in every band
   (the reweighting removes the static backdrop's 17-31 % excess at 2-3 mm). <Q>: 0.995 / 1.021 / 1.000 / **1.304** /
   0.923 / 0.999; see 5.
4. Static library reweighted 35 -> 30/mm against a library sampled at 30/mm (seed 3), units converted: W0 1.000 / 1.017 /
   0.986 / 1.061 / 0.946 / 0.952 (within 0.9 sigma, per-chain errors), <Q> 1.022 / 1.004 / 1.054 / 1.047 / 0.950 / 1.021.
   The first run compared W0 without the unit factor 30/35 and found 0.81-0.91; that was my error in the validation
   script, not in the reweighting (log and report of that run kept as `*_run1_units`).
5. Five independent matched libraries (seeds 2, 4-7, 2^22 chains each): relative sd of one library W0 0.004 / 0.012 /
   0.016 / 0.056 / 0.033 / 0.088 (per-chain estimate 0.007 / 0.018 / 0.033 / 0.047 / 0.075 / 0.088), <Q> 0.020 / 0.009 /
   0.037 / 0.021 / 0.048 / 0.082. Against their mean the reweighted static library is at +2.8 / +0.7 / -0.3 / +0.5 / -0.2
   / +1.3 sigma in W0, but <Q> at 1.5-2 mm is 1.306, **13.5 sigma**.

The half-library errors (two halves of one library, one degree of freedom per band) gave a 6.2 sigma W0 difference at
0-0.5 mm in 3; with the per-chain error it is 1.6 sigma. They are kept in the log but not used for conclusions.

## The 1.5-2 mm <Q> excess: one chain of the static library

The excess is the static library's, not the reweighting's: at its own mu_s (35, 35) the static library has the same
<Q> ratio, 1.306 (for gates below 2 mm the mu_2 = 0 factor is exactly 1, see below). Per chain (scratch analysis):
chain 2950142 (W = 9.1, Doppler-phase Q = 1.1e9, nine times the band mean, deepest vertex 1.09 mm, 15 vertices) carries
17 % of Sum W Q in the 1.5-2 mm band and 70 % in the gate bin at 1.8 mm, where <Q> is 3.3 times the matched mean. In the
matched libraries the largest single chain carries 3-6.5 % of the band. Without that chain the static <Q> at 1.5-2 mm is
11 % above the matched mean instead of 31 %; the static library's top 10 chains carry 35 % of the band (17-20 % in the
matched ones). This is the frozen chain noise of a single library in its heavy-tailed form: an sd from a few seeds does
not bound it.

## Geometry: at gates shallower than 2 mm the backdrop does not enter

A path that reaches depth z has gate depth Z_g >= z (Z_g = L / (2n), L >= 2 n z). The moments of gates shallower than D
therefore depend neither on mu_2 nor on the backdrop: W0(mu_2) / W0(35) is exactly 1 there (the deep ratios at 2.9 mm:
0.864 for mu_2 = 0, 0.924 for 17.5/mm). The same holds for the data: the static and the matched MC data differ at
Z_g < 2 mm by 0.0-0.2 of the combined noise in chi2/n (evidently the same photon histories until a photon goes below
2 mm). The n = 1 term and Delta of the two setups are identical there; their W0 (2^26-chain runs) differ by +-3-7 % gate
to gate (chain noise). So for gates shallower than 2 mm the static library is a sixth realisation of the same moments as the five
matched ones, and the static fits with gates to 2 mm (true-profile chi2/n 8.6 against 2.0 for the matched fit on
practically the same data) differ from the matched fits only on the model side.

Consequence: the bins centred below 1.99 mm can be pooled over all six libraries (`kernel_param.py --moments ...
--pool-below 1990`; `kernel_param_mu.py --pool` with mu_1 fixed at mu_ref, per-chain normalised so that W0 smoothed over
gates does not jump at 2 mm; checked: kernel identical to the pooled kernel of kernel_param to 1e-14, W0 ratio exactly 1
to 1.85 mm and unchanged deeper). Free mu_1 needs every pooled library with d (only seed 2 has it).

GPU (agreed by Gijs, 3 Dec): five more static libraries with d, seeds 8-12, 2^22 chains each (`run_lib_static_seeds.bat`,
about 40 min), queued after the MC runs of run_mc_xprof.bat; they replace the legacy model-C runs run_static6,
run_order_checks and run_static_g24 in that queue (the question of run_static_g24, library or light from below for the
static fit at shallow gates, is answered by the geometry above as far as the kernel goes).

## Reproduce
    python validate_kernel_mus.py            # full (about 1 h CPU); --reuse loads the saved moments (a few minutes)
    python kernel_mus.py ...                 # see its docstring; grid: results_kernel/kc_n26_static_mu35_*_moments.npz
    python kernel_closure.py --moments --lib results_modelC/deep_blood/paths/paths_blood_th20_n26s<s>.npz --out results_kernel/kc_n26s<s>

## First mu_2 fits (3 Dec 2026, evening)

`kernel_param_mu.py --pool`, MC data with gates to 3 mm, N_a = 2, mu_1 fixed at 35/mm, mu_2 free (grid 0-35/mm),
kappa iterated at the estimate. The first run clamped mu_2 at 0 inside the model; both data sets went below 0 in the
first pass (static data -0.71, matched data -3.52/mm) and stayed in the flat region (singular covariance, no result
saved; logs `results_kernel/param/logs/fitpmu_*_pool6_run1_clamp.log`). mu_2 now enters as |x|. Instead of the fit,
a profile chi2 over mu_2 (`--scan-mu2`: profile refitted at each value, kappa at the estimate, Fisher sigma of mu_2):

| mu_2 (1/mm) | 0 | 8.75 | 17.5 | 26.25 | 35 |
|---|---|---|---|---|---|
| static data (true 35): chi2/n | 2.013 | 2.117 | 2.272 | 2.544 | 3.073 |
| matched data (true 0): chi2/n | 2.024 | 2.160 | 2.329 | 2.573 | 3.030 |
| static data: K = 2 error 1-1.5 / 1.5-2 mm | -1.5 / -1.3 | -1.7 / -1.4 | -1.9 / -1.6 | -2.2 / -1.8 | -2.6 / -2.2 |

(n = 1560 points; Delta chi2 at 35/mm against 0: 1653 for the static data, 1569 for the matched data. Fisher sigma of
mu_2 0.6-1.6/mm.) Both data sets prefer mu_2 = 0, with practically the same curve: the model's mu_2 response is not
what distinguishes the two data sets. Per gate (scratch analysis at the scan's estimates):

1. The MC data hardly see the backdrop at these gates: the 1/e rates of the static and matched data agree within 2 %
   to 2.85 mm; only at 2.9-3.0 mm does the static backdrop make the decorrelation about 3.5 % faster.
2. The model reacts earlier and more strongly: mu_2 = 35 against 0 makes it decorrelate about 5 % faster already at
   2.5-2.8 mm (paths to the static blood cross the whole channel in their dressed in and out legs), and the kappa of the
   Pade closure changes by 0.02-0.04 there.
3. The model decorrelates too fast at depth even at mu_2 = 0: 3-6 % above both data sets at 2.2-2.9 mm. mu_2 = 0 is
   therefore the least wrong value for both data sets.
4. Of the chi2 difference between 35 and 0/mm (static data), 1158 is at the 2.5-3 mm gates; 415 at gates shallower than
   1.5 mm, which mu_2 cannot reach in the model: the profile shifts (a = 4956, -137 at 0; 4913, -214 at 35 um/s) to
   absorb the deep misfit and pays for it there.

So, with gates to 3 mm, the fit of mu_2 is decided by model error at 2.2-3 mm, and the data themselves carry little
information on mu_2 there (point 1). Open: whether that model error is the single static library's chain noise at 2-3
mm (the five static libraries of seeds 8-12, queued tonight, decide it) or model C's physics for paths that reach below
the channel (model C at the true profile with the static backdrop also decorrelates faster than the MC there, rate data
/ model 0.85-0.99 at 1.95-2.95 mm; SUMMARY_param.md). The data become informative on mu_2 at deeper gates (the MC data
go to 6 mm); that needs static libraries with the medium to 6 mm.

Reproduce:
    python kernel_param_mu.py --data static|matched --K 2 --fix-mu1 --pool --tag pool6 --scan-mu2 0,8.75,17.5,26.25,35

## mu_2 scans with eleven pooled libraries (4 Dec 2026, night)

The five static libraries of seeds 8-12 (2^22 chains each, with d; `run_lib_static_seeds.bat`) and their mu_2 grid
moments (`kernel_mus.py --moments`, results_kernel/mus/kc_n22s<s>_static_mu*) are pooled with the seed-2 static library at
every gate and, at gates shallower than 2 mm, with the five matched libraries (`kernel_param_mu.py --pool --pool-static`;
pooling checked in `check_spool.py`). Scans as before (gates to 3 mm, N_a = 2, mu_1 = 35/mm, kappa at the estimate),
now also on the MC data with a static backdrop of half mu_s (true mu_2 = 17.5/mm):

| mu_2 (1/mm) | 0 | 8.75 | 17.5 | 26.25 | 35 | minimum (parabola through 0, 8.75, 17.5) |
|---|---|---|---|---|---|---|
| matched data (true 0): chi2/n | 1.800 | 1.867 | 1.983 | 2.136 | 2.353 | -8.0/mm |
| musb17.5 data (true 17.5): chi2/n | 1.850 | 1.906 | 2.009 | 2.158 | 2.380 | -5.9/mm |
| static data (true 35): chi2/n | 1.962 | 1.963 | 2.017 | 2.123 | 2.299 | +4.1/mm |

Delta chi2 at 35/mm against 0: matched 862, musb17.5 826, static 527 (with the single static library: matched 1569, static
1653, the wrong order). Fisher sigma of mu_2 1.2-1.7/mm (2.0-2.4 scaled by sqrt(chi2/n)). Profile errors at the scans'
best values as before (K = 2: about -1.5 / -1.3 % at 1-1.5 / 1.5-2 mm, static data).

So pooling puts the three data sets in the right order, but every estimate is 8-31/mm too low, far beyond the
statistical error, and the spread of the estimates (12/mm) is a third of the true spread (35/mm). Per gate band
(`diag_scan_pool11.py` -> diag_scan_pool11.md; 1/e rates):

1. Data: the backdrop changes the rate little at these gates: static / matched 1.000 / 1.006 / 1.013 / 1.027 at
   2.0-2.25 / 2.25-2.5 / 2.5-2.75 / 2.75-3.0 mm; musb17.5 / matched 1.003-1.006 (the MC noise level).
2. Model response to mu_2 (0 -> 35/mm, fits to the static data): 0.994 / 1.007 / 1.032 / 1.047 in the same bands, about
   twice the data's at 2.5-3 mm; for 17.5/mm 1.013 / 1.025 at 2.5-3 mm against the data's 1.005 / 1.006.
3. Model against its own data at mu_2 = 0: +3.5 to +4.0 % at 2.0-2.25 mm for all three data sets (this band hardly
   depends on mu_2), +1.4 to +2.0 % at 2.25-2.75 mm; at the true mu_2 the static and musb17.5 models are 3-4 % too fast at
   2.5-3 mm. At 1-1.5 mm the model is 1.6-1.7 % too slow, absorbed by the profile.
4. The chi2 penalty for the true mu_2 comes from 2.5-3 mm (static data: 298 of 527) and from gates shallower than
   1 mm (155, the profile shifts to absorb the deep misfit).

Chain noise of the pooled model (`seed_rate_spread.py` -> seed_rate_spread.md: the model at the same parameters with
each static library alone): sd of one library's rate 3.1-3.6 % per band at 2-3 mm, so 1.3-1.5 % for the pooled six. The
excess at 2.0-2.25 mm is about 3 of those sigma. Single libraries mostly give a slower rate than the pool (five of six at
2.0-2.25 mm), as expected for heavy-tailed chain weights, so more chains would raise the model's rate rather than lower
it. The smoothing over gates is not the cause either (`smooth_width_test.py` -> smooth_width_test.md): with half the
window or none the model is 0.7 or 1.8 % faster at 2.0-2.25 mm, not slower. The seed spread of the moments themselves
(`static_seed_moments.py` -> static_seed_moments.md): one static library's <Q> varies by 16-17 % at 2-2.5 mm and its W0
by 12-13 % at 2.5-3 mm; the seed-2 library is not an outlier there (within 1.2 sd), only at 1.5-2 mm (<Q> +24 %, 2.3 sd,
the single chain above).

Conclusion: with gates to 3 mm the fit of mu_2 is decided by the kernel model's error at 2-3 mm, which is mostly model
C's physics (or the kernel closure) for paths that reach the far wall and below, not chain noise: the model is too fast
by 3.5-4 % just below the far wall whatever mu_2, and its response to mu_2 is about twice the MC's. The data change by
at most 2.7 % between the backdrops at these gates; the decorrelation rate carries the mu_2 information mainly deeper
(SUMMARY_mc_cases.md: 3.5-12 % at 3-6 mm), and the power G(Z_g, 0) far more (1.1 at 2.9 mm, 1.4-2.6 at 4-6 mm).

Reproduce:
    python kernel_param_mu.py --data static|matched|musb17.5 --K 2 --fix-mu1 --pool --pool-static --tag pool11 --scan-mu2 0,8.75,17.5,26.25,35
    python results_kernel/mus/diag_scan_pool11.py results_kernel/mus/diag_scan_pool11.md     (likewise seed_rate_spread.py, smooth_width_test.py)

## Power G(Z_g, 0) below the channel: model C against the MC (4 Dec 2026, morning)

Asked by Gijs: before fitting the depth shape of the power for mu_2, check how well model C matches the MC power below
the channel. `power_match.py` -> power_match.md (CPU, 1 min). Power on the MC's absolute scale (heterodyne efficiency;
model C's EHF units times mu_s p(pi) (lambda/n)^2 sigma_gate sqrt(2 pi) = 1.236e-4 for blood). MC errors from the 8
photon groups (0.1-0.7 % per band); the MC backdrop ratios are 0.997-1.001 above 2 mm, as they must be.

Depth shape, model C / MC normalised to the 1.5-2 mm band (theta_c 20 deg, 2^26 chains; leg-diffusion runs 2^25):

| run | 0.3-1 | 1-1.5 | 2-2.5 | 2.5-3 | 3-4 | 4-5 | 5-6 mm |
|---|---|---|---|---|---|---|---|
| matched, seed 2 / seed 3 | 1.07 / 1.09 | 1.04 / 1.05 | 0.97 / 0.98 | 0.90 / 0.95 | 0.86 / 0.89 | 0.85 / 0.85 | 0.78 / 0.88 |
| static, seed 2 | 1.06 | 1.01 | 1.01 | 0.98 | | | |
| matched, leg diffusion + end delay | 0.99 | 1.03 | 1.03 | 0.99 | 0.99 | 1.01 | 1.05 |
| matched, leg diffusion only | 0.98 | 1.00 | 0.98 | 0.95 | 1.01 | 0.98 | 1.01 |

Response to the backdrop, power at mu_2 / power at mu_2 = 0 (kernel model of the fits, eleven pooled libraries; MC:
backdrop run / matched run, error about 0.5-0.8 %):

| | 2.0-2.25 | 2.25-2.5 | 2.5-2.75 | 2.75-3.0 mm |
|---|---|---|---|---|
| model 17.5 / 0 | 1.004 | 1.020 | 1.045 | 1.074 |
| MC musb17.5 / matched | 1.002 | 1.002 | 1.009 | 1.047 |
| model 35 / 0 | 1.010 | 1.045 | 1.102 | 1.155 |
| MC static / matched | 1.004 | 1.015 | 1.049 | 1.106 |

1. Model C's share of the power from paths with an event below 2 mm (1 - P(0) / P(35)) is 4.3 / 9.3 / 13.4 % at
   2.25-2.5 / 2.5-2.75 / 2.75-3 mm against the MC's 1.5 / 4.7 / 9.6 %: in power, too, model C responds 1.4-3 times
   too strongly to the backdrop. The direct runs agree (static / matched 1.05 and 1.13-1.18 at 2-2.5 and 2.5-3 mm,
   MC 1.01 and 1.07). With the static backdrop model C's shape is about right to 3 mm; with the matched one it loses
   5-10 % at 2.5-3 mm and 11-22 % at 3-6 mm.
2. Chain noise of the wide power (six static libraries, 2^22 chains each): 8-20 % per band at 2-3 mm for one library,
   2-5 % scaled to the 2^26-chain run that sets W0. The ratio P(mu_2) / P(35) is far less noisy (same chains): 1-3 %
   for one library at 2.5-3 mm.
3. mu_2 from the power shape alone (scale free, mu_1 = 35/mm, gates 1.5-3 mm): 8.7 / 24.5 / 34.6/mm for true
   0 / 17.5 / 35. Better than the rate (-8 / -6 / +4), but biased by up to 9/mm, chi2/n 46-60 against the MC noise
   (sigma inflated by sqrt(chi2/n) 6-8/mm). With gates from 0.5 mm the estimates run to 36-54/mm, because model C's
   power is 7 % high at 0.3-1 mm relative to 1.5-2 mm.
4. The narrow-angle transport options of model C (`leg_diff`, `end_delay`; SUMMARY_deep6.md) make the matched depth
   shape flat to within 1-5 % from 0.3 to 6 mm (2^25 chains), against 0.78-1.09 with straight legs, but they raise the
   absolute level by 11-18 % at all depths. No static-backdrop run with them exists yet, so whether they also remove
   the over-response to mu_2 is untested.

Conclusion: the power shows the same model-C error as the rate: model C's chains take too large a share of the power
from below the far wall (too deep a reach for their path length, consistent with the straight mid legs, whose l* is 8 %
too long at theta_c 20 deg, and the undelayed in/out legs). Fitting G(Z_g, 0) would inherit it. Next step (option 3):
a static-backdrop forward run with leg diffusion, compared with the MC for the power and rate response (GPU, Gijs's
decision).

Follow-up (4 Dec 2026, midday): the static leg-diffusion run to 6 mm, results_modelC/case_static6/
SUMMARY_static6_legdiff.md.
- From 3 to 6 mm, model C with leg diffusion and end delay gives the MC's power response. The share from below the
  wall is 21 / 40 / 54 % against 21 / 39 / 56 %. The rate response is about 1.45 times the MC's, within the chain
  noise.
- At 2-3 mm the independent static and matched runs are too noisy to decide. The power response is 1.061 with leg
  diffusion, 1.08-1.10 with straight legs and 1.033 in the MC, with errors of about 0.03.
- A same-chain test would decide it in about 20 min of GPU: tag the scores of paths that went below 2 mm in one static
  run.

Follow-up (4 Dec 2026, afternoon): the same-chain test, results_modelC/tag_below/SUMMARY_tag_below.md.
- Tagging the scores of paths below 2 mm in one static run reproduces the library reweighting to mu_2 = 0 on the same
  chains (seed 8).
- With straight legs the share of the power from below the wall at 2-3 mm is 1.77 times the MC's, and the rate
  response's excess 2 times.
- With leg diffusion and end delay (seed 3, 2^24 chains) the share is 1.42 times the MC's, and the rate response
  equals the MC's (1.011).
- Kernel libraries with leg diffusion would therefore remove the rate part of the mu_2 error at 2-3 mm and about half
  of the power part. They would also need reweighting along the curved legs. That is Gijs's decision.

## Follow-up (4 Dec 2026, evening): leg-diffusion libraries; a bug in the half-library errors

- Leg-diffusion kernel libraries: see results_kernel/mus_ld/SUMMARY_mus_ld.md. With leg diffusion, the kicks of a leg
  cannot be reweighted to another mu_s (the variance grows by 1 / (rho (2 - rho)) per kick, ~27 kicks per mm). Only
  mu_2 = 0, an exact cut at 2 mm, and mu_2 = mu_ref are available from those libraries.
- Bug: `kernel_closure.load_lib` with `--half` did not cut the lateral distance d. The half-library moments in
  validate_kernel_mus.py at the flow-layer target 35 -> 30/mm (kc_n26_static_h0/h1_mu30_30) were therefore computed
  with misaligned d in X'/X. That affects the half-library error estimates of that comparison in validate.md, not the
  full-library results. The mu_2 = 0 halves are not affected: X'/X = 1 for every chain that is not cut. Fixed
  4 Dec 2026; the h0/h1 files have not been recomputed.

## Follow-up (5 Dec 2026): mu_2 scans with the leg-diffusion hybrid

Option A (`kernel_param_mu.py --ld-hybrid`, results_kernel/mus_ld/SUMMARY_mus_ld.md): the straight mu_2 dependence plus
the leg-diffusion difference, interpolated linearly in mu_2. The scans above, repeated with it, put the minimum at
mu_2 = 0 for all three data sets (matched, musb17.5, static). chi2/n is 0.6-1.0 higher than with straight legs. Leg
diffusion removes the +4 % rate excess at 2.0-2.25 mm, but the model is 4-7 % too fast at 2.5-3 mm whatever mu_2.
This confirms the conclusion above with a second leg model: with gates to 3 mm the fitted mu_2 is decided by model C's
error at 2.5-3 mm, not by the backdrop.
