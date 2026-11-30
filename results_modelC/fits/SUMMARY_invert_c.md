# Flow inversion with model C (Claude, 30 Nov 2026)

Data: 12 mm gated MC (`results_mcG12/mcC_GX_<m>_zg6000_cap15.npz`), planes Z_g = 50, 100, ..., 2000 um, all 26 lags.
Figure `invert_c_baseline.png`, table `invert_c_baseline.md`. Forward model status: ../SUMMARY_conv_lobe.md.

## Method (`invert_model_c.py`, driver `run_invert_c.py`)

Forward model in EHF units at each gate: G = G1 + G_wide.
- **G_wide** (orders n >= 2 of wide events): frozen-path library (first 2^22 chains of the theta_c run, pruned to 99.9 %),
  evaluated exactly for every trial profile with `model_c_path.PathEval` (GPU, ~1 s). The library alone is too noisy
  (it differs from a 2^25-chain run by +2.4 / -7.6 / +8.2 % at 0.5 / 1 / 1.5 mm in blood), so each outer iteration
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
| PS 5 | plain EHF | 37.9 (73.3) | -10.2 (9.9) | -13.1 (13.0) | -8.4 (8.7) | +49.1 (52.9) | |
| PS 5 | C, 20 deg + lobe | 3.25 (8.83) | +1.7 (1.7) | +1.0 (1.6) | -4.9 (7.5) | +67.6 (80.8) | 0.2 / 0.2 / 0.5 / 0.5 |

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
   - PS 10: the true profile has the lower chi2 (3.17 against 3.52), so this fit is in a local minimum; it started
     from the plain-EHF estimate, which already has a far-wall excess. A start from the generic shape with depth
     continuation is being tested (`--generic`).
4. So the remaining errors at depth are forward-model errors at the deepest gates (see SUMMARY_conv_lobe.md: PS 5
   rate 1.08-1.16 from 1 to 1.9 mm, blood 1.07 at 1.9 mm) that the fit maps into the least constrained part of the
   profile, next to the far wall.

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
python plot_invert_c.py --cases blood=<ehf>,<C 20>,<C 30> ps10=<ehf>,<C> ps5=<ehf>,<C> --out results_modelC/fits/invert_c_baseline
```
