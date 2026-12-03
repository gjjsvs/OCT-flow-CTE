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
