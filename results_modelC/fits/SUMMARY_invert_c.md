# Flow inversion with model C (Claude, 30 Nov 2026)

Data: 12 mm gated MC (`results_mcG12/mcC_GX_<m>_zg6000_cap15.npz`), planes Z_g = 50, 100, ..., 2000 um, all 26 lags.
Figure `invert_c_baseline.png`, table `invert_c_baseline.md`. Forward model status: ../SUMMARY_conv_lobe.md.

## Method (`invert_model_c.py`, driver `run_invert_c.py`)

Forward model in EHF units at each gate: G = G1 + G_wide.
- **G_wide** (orders n >= 2 of wide events): frozen-path library (first 2^22 chains of the theta_c run, pruned to 99.9 %),
  evaluated exactly for every trial profile with `model_c_path.PathEval` (GPU, ~1 s). The library alone is too noisy
  (it differs from a 2^25-chain run that contains its chains, same seed, by +2.4 / -7.6 / +8.2 % at 0.5 / 1 / 1.5 mm in blood), so each outer iteration
  runs 2^25 fresh chains at the current estimate v_k (control variate, same seed): G_wide(v) = G_big(v_k) +
  [G_lib(v) - G_lib(v_k)]. The level comes from the big run, the variation with v from the library.
- **G1** (n = 1): EHF with the forward kernel b_<theta_c (CPU, threaded over planes) + Delta_k, with Delta_k = model A
  (path delay; PS: x the lobe factor) minus that EHF, both at v_k. Fixed during a fit, updated per outer iteration.
- Fit as invert_global.py: |g| per plane and lag, residuals / sigma (MC noise from Im g, floor 0.005); clamped cubic
  B-spline, 10 inner knots, v = 0 at both walls; second-difference penalty (lam = 1); Levenberg-Marquardt with a
  finite-difference Jacobian (n = 1 columns only recomputed for planes below the spline support).
- 3 outer iterations, theta_c = 20 deg (PS with the lobe), started from the plain-EHF fit made by the same script
  (`--model ehf`, the invert_global.py forward model on the same planes). No use of the true profile except for scoring
  and for the chi2 of the true profile (forward model-C run at the true profile, 2^26 chains).
- Cost per case: 35-67 min (per outer iteration: model A 10-13 min on the CPU, overlapped with the 6-10 min chain run on
  the GPU in later cases; LM 10-20 min at ~60 s per iteration).
- Formal sigma_v from the final Jacobian (`sigma_invert_c.py`, rebuilt on the CPU; it reproduces the fit's chi2 exactly).

## Results: error v_est - v_true, % of v_max, median (rms) per depth band

| case | model | chi2/n (true profile) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | sigma_v per band |
|---|---|---|---|---|---|---|---|
| blood | plain EHF | 29.1 (203) | -3.4 (5.0) | -18.2 (17.5) | -13.6 (14.0) | +30.6 (36.9) | |
| blood | C, 20 deg | 2.01 (2.23) | +0.2 (0.6) | +1.5 (1.5) | -5.3 (12.1) | +50.9 (59.1) | 0.1 / 0.3 / 0.8 / 8.6 |
| blood | C, 30 deg | 1.69 (10.6) | -1.4 (1.9) | -4.9 (5.2) | -1.7 (7.7) | +44.4 (47.3) | 0.1 / 0.3 / 1.5 / 7.3 |
| PS 10 | plain EHF | 39.3 (137) | -8.8 (8.8) | -13.6 (13.4) | -6.5 (8.4) | +38.2 (42.9) | |
| PS 10 | C, 20 deg + lobe | 3.52 (3.17) | +2.1 (2.1) | +0.5 (2.0) | +6.8 (8.2) | +73.3 (81.2) | 0.2 / 0.3 / 0.6 / 1.7 |
| PS 10 | C, 20 deg + lobe, generic start | 3.80 (3.17) | +2.2 (2.1) | +0.6 (2.0) | +4.9 (4.9) | +68.0 (72.6) | 0.2 / 0.3 / 0.7 / 2.0 |
| PS 5 | plain EHF | 37.9 (73.3) | -10.2 (9.9) | -13.1 (13.0) | -8.4 (8.7) | +49.1 (52.9) | |
| PS 5 | C, 20 deg + lobe | 3.25 (8.83) | +1.7 (1.7) | +1.0 (1.6) | -4.9 (7.5) | +67.6 (80.8) | 0.2 / 0.2 / 0.5 / 0.5 |

The chi2 of the true profile in brackets is that of the separate forward run (2^26 chains), not of the fit's own
model; see 'Same-model check' below before comparing the two.

Convergence of the outer iteration (blood, 20 deg): chi2/n 3.51 / 1.98 / 2.01, error 0-1 mm +0.2 / +1.0, +0.2 / +1.5,
+0.2 / +1.5 after outer iterations 1 / 2 / 3.

## Reading

1. **Model C removes the bias of the plain EHF down to about 1.1 mm (blood) and 1.3 mm (PS).** Median errors are within
   +-2 % of v_max from 0 to 1 mm in all three media (plain EHF -3 to -18 %), and chi2/n falls from 29-39 to 2.0-3.5.
2. **The sensitivity to theta_c matches the forward comparison.** At 30 deg the blood fit is 5 % low at 0.5-1 mm,
   the size of the 30 deg rate excess (1.05-1.06); 20 deg is within 1.5 %.
3. **The far wall (1.5-2 mm) is wrong in every fit**, worse than with the plain EHF (+51 / +73 / +68 % against +31 / +38
   / +49 %); all fits put a velocity bump near 1.85 mm. This is not a lack of information: sigma_v is 0.5-8.6 % there,
   and a 10-1000x stronger smoothness penalty leaves the bump in place (linearised estimate from the Jacobian:
   +45 to +68 % in blood, +73 to +75 % in PS 10). Per-plane chi2 shows what drives it:
   - PS 5: the true profile under model C misfits the gates from 1.3 to 1.9 mm (model rates 1.08-1.16 of the MC,
     chi2 290-460 per plane against 4-190 for the fit); the fit absorbs this forward-model error by distorting v.
   - blood: the true profile is worse mainly at 1.9 mm (rate 1.07; chi2 207 against 66).
   - PS 10: an earlier version of this summary called this fit a local minimum, because the true profile had the
     lower chi2 (3.17 against 3.52). That was wrong: the two numbers come from different model evaluations (see
     'Same-model check'). With the fit's own model the true profile has chi2/n 6.39, and a start from the generic
     shape with depth continuation (`--generic`) ends at the same far-wall bump (+68 %, chi2/n 3.80).
4. So the remaining errors at depth are forward-model errors (physics and Monte Carlo noise of the wide part, see below) at the deepest gates (see SUMMARY_conv_lobe.md: PS 5
   rate 1.08-1.16 from 1 to 1.9 mm, blood 1.07 at 1.9 mm) that the fit maps into the least constrained part of the
   profile, next to the far wall.

## Same-model check (`chi2_true_own.py`, log `logs/chi2_true_parts.log`)

The objective at the estimate and at the true profile, both with the fit's own model (library + saved Woff and Delta,
rebuilt on the CPU):

| fit | chi2/n at the estimate | chi2/n at the true profile, own model | true profile, separate 2^26 run |
|---|---|---|---|
| blood, 20 deg | 2.01 | 3.70 | 2.23 |
| PS 10, EHF start | 3.52 | 6.39 | 3.17 |
| PS 10, generic start | 3.80 | 6.51 | 3.17 |
| PS 5 | 3.25 | 17.7 | 8.83 |

No fit is in a local minimum of its own objective. The two models at the true profile differ (rate of g, fit model /
separate run): PS 10 0.99-1.01 to 0.75 mm, 0.93 / 1.04 / 1.02 / 1.09 / 1.12 at 1 / 1.25 / 1.5 / 1.75 / 1.95 mm; blood
within 1.3 % to 1.75 mm, 1.08 at 1.95 mm; PS 5 0.90 at 1.75 mm and 1.14 at 1.95 mm. The difference sits in the wide
part (orders n >= 2). At 1 mm the estimate equals the true profile to within 1-2 %, so the control-variate
extrapolation is not the cause: it is Monte Carlo noise of the chain estimate, several percent in the rate at Z_g >= 1 mm
in PS 10, comparable to or larger than the data noise. (Correction, 1 Dec 2026: this was called run-to-run noise of
independent runs, 2^25 against 2^26 chains. The runs are nested, not independent. The library, the control-variate run
and the separate forward run use the same seed and batch size, and the chain sampling does not depend on v. So the
library is the first 2^22 chains of the separate run and the control-variate run its first 2^25 chains. The
difference at the true profile is the noise of the other 2^25 chains plus the library's error in the change from the
estimate to the true profile.) The fit weights the
residuals by the data noise only, so it treats this model noise as signal. The n = 1 part also differs at the far wall
(rate 1.2-1.9 at 1.75-1.95 mm), as it should: Delta is evaluated at the estimate, not at the true profile.

Caution: 'own model at the true profile' keeps Delta from the estimate, so it is the surrogate, not model C, at the
true profile; this table does not by itself show that the full model prefers the estimate.

## n = 1 surrogate and far-wall sensitivity (`jac_n1_check.py`, log `logs/jac_n1_blood.log`)

Blood, 20 deg. Columns of the Jacobian with the n = 1 term from model A itself (full model) against the fit's surrogate
(EHF + fixed Delta), at the estimate, for spline coefficients 4 (support from 364 um) and 8-11 (from 1091 / 1273 /
1455 / 1636 um):
- full and surrogate columns agree (cosine 1.000, norms per band equal to 3 digits), and so do the gradients and the
  Gauss-Newton steps (-0.1 / +0.5 / -0.8 / +1.8 / +4.8 % of v_max). The outer iteration stops at a stationary point of
  the full model; the far-wall bump is not an artifact of fixing Delta during a fit.
- the data to Z_g = 2 mm hardly see the far wall: column norm in the 1.5-2 mm band 2.2e-2 (coef 8), 6.3e-3, 1.5e-3,
  2.3e-4 (coef 11), against 9.5e-2 for coef 4 in its band. A change of 20 % of v_max in the last coefficient moves
  chi2 by about 0.05. The far-wall values are set by the smoothness penalty and small residual pulls, and the formal
  sigma_v there reflects the penalty, not the data.

Consequence: with gates to 2 mm the far wall is essentially undetermined, and what the fit puts there follows from
small forward-model errors at the deepest gates (physics and Monte Carlo noise of the wide part). Next step (Gijs,
30 Nov 2026): use the gates beyond the far wall, which in the MC still carry decorrelation from the channel
(`run_model_c.py --zgate`, `run_deep_gates.bat`).

## Caveats

- Forward model at theta_c = 20 deg chosen on agreement with the MC (blood not converged in theta_c).
- The control-variate run uses 2^25 chains; its noise (1-6 % in G(0), less in g) is a fixed model error per gate.
- sigma_v is the formal (linearised) uncertainty, scaled by sqrt(chi2/n); it does not include model error.
- MC reference: 15 deg junction cap, matched backdrop.

## Reproduce

```
python run_invert_c.py --cases blood ps10 ps5 --thc 20 --label _n26 --outer 3 --wide-chains 33554432
python run_invert_c.py --cases blood --thc 30 --label "" --outer 3 --wide-chains 33554432 --skip-ehf
python sigma_invert_c.py results_modelC/fits/invc_blood_zg6000_cap15_C_th20_z2000_n26.npz
python run_invert_c.py --cases ps10 --thc 20 --label _n26 --outer 3 --wide-chains 33554432 --generic --skip-ehf
python chi2_true_own.py <invc npz>@results_modelC/modelC_<medium>_th20_n26[_lobe].npz ...
python plot_invert_c.py --cases blood=<ehf>,<C 20>,<C 30> ps10=<ehf>,<C> ps5=<ehf>,<C> --out results_modelC/fits/invert_c_baseline
```
