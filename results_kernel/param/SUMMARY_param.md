# Parametric flow profiles with the Doppler-variance kernel model (CPU, 2 Dec 2026)

Asked by Gijs (2 Dec 2026): walls known, v_max or the integrated velocity as a parameter, skewness (0 = parabola), at
most 4-5 parameters. Follows step 1 (`../SUMMARY_kernel.md`): with a free 12-coefficient B-spline the kernel model
retrieves the near half to 0.2 % of v_max but not the far wall (+66 to +79 % on exact-model data, +33 to +45 % on MC data).

## Family (`kernel_param.py`)

Walls at z = 0 and D = 2 mm, u = 2 z / D - 1 (-1 at the probe-side wall, +1 at the far wall):

    v(z) = (1 - u^2) (a0 + a1 u + a2 u^2 + a3 u^3),  nested K = 1..4

| K | adds | meaning |
|---|---|---|
| 1 | a0 | Poiseuille, a0 = v_max |
| 2 | a1 | skewness s = -a1 / a0, the definition of the MC's skewed run ((1 - u^2)(1 - s u) up to scale; s > 0 moves the maximum towards the probe) |
| 3 | a2 | bluntness (a2 = a0: 1 - u^4, flat-topped; a2 < 0: more peaked) |
| 4 | a3 | second antisymmetric term (peak position and wall-shear asymmetry independent) |

Reported with formal 1-sigma: v_mean = (1/D) int v dz = 2/3 a0 + 2/15 a2 (linear in a; the flow per unit width over D in
this slab geometry), v_max (from the envelope theorem), s. The choice of v_max or v_mean does not change the fit.
K <= 2 is exactly in the fits' spline space; K = 3, 4 project with relative errors 1.6e-4 and 7.5e-4.

Forward model as `kernel_analyse.py --fit` (Pade closure, kernel and kappa smoothed over gates as the fits, n = 1 by the
EHF plus a fixed Delta from the model-C fit of the same MC data). No smoothing penalty. Fits run K = 1..4 in turn, each
from the previous solution (K = 1 from the EHF fit, projected over 0-1 mm).

Data: exact-model data (the 2^22 library's exact evaluation at the true profile, isolates the closure error; same chains
as the kernel) and the gated MC data (results_mcG12, Poiseuille; results_mcG12_cases, skew 0.8, both 10^7 walk pairs).
kappa(Z_g), the shape parameter of the closure: `ref` = from another profile, as a first pass would (Poiseuille data:
the estimate of the smoothed model-C fit, `mcfit`; skewed data: the Poiseuille); `own` = from the profile that made
the data, as a converged outer iteration would. kappa is 0.03-0.05 for the Poiseuille and 0.08-0.23 at 0.5-1.25 mm for
skew 0.8.

## Formal precision (`fisher_param.md`)

At the true profile, MC data noise, chi2/n = 1. Largest 1-sigma of v(z) in the 1.5-2 mm band, % of v_max:

| K | Poiseuille, gates to 3 mm | gates to 2 mm | skew 0.8, gates to 3 mm | gates to 2 mm |
|---|---|---|---|---|
| 1 | 0.05 | 0.06 | - | - |
| 2 | 0.12 | 0.14 | 0.32 | 0.34 |
| 3 | 0.74 | 0.76 | 0.41 | 0.54 |
| 4 | 1.36 | 2.40 | 0.51 | 0.55 |

sigma of v_mean 0.05-0.7 %, of s 0.002-0.02. The free spline had 2.6 % (3 mm gates) and lost the far wall with gates to
2 mm (12.6 and 72 %). With K <= 4, noise does not limit; model error does.

## Fits

Median of v_est - v_true per band 0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm, % of v_max; chi2/n of the fit (true profile in
brackets where it differs per case). Gates to 3 mm unless stated. Logs: `logs/fitp_*.log` (also the error at 8 depths,
v_mean, v_max, peak position and formal sigma_v).

### Exact-model data (closure error only)

| data, kappa | K = 1 | K = 2 (s) | K = 3 (s) | K = 4 (s) |
|---|---|---|---|---|
| Poiseuille, ref | +0.1 / +0.2 / +0.2 / +0.1 | -0.1 / +0.2 / +0.5 / +0.4 (-0.007) | 0.0 / +0.1 / +2.1 / +2.8 (-0.041) | 0.0 / +0.2 / +0.7 / -0.4 (-0.015) |
| Poiseuille, own | +0.1 / +0.3 / +0.3 / +0.1 | 0.0 / +0.2 / +0.5 / +0.3 (-0.006) | 0.0 / +0.2 / +0.5 / +0.4 (-0.007) | 0.0 / +0.1 / -3.0 / -7.2 (+0.061) |
| Poiseuille, ref, gates to 2 mm | 0.0 / 0.0 / 0.0 / 0.0 | -0.1 / 0.0 / +0.2 / +0.2 (-0.003) | +0.1 / 0.0 / +2.7 / +3.9 (-0.056) | +0.1 / -0.3 / +6.4 / +14.5 (-0.134) |
| Poiseuille, ref, MC-level noise | +0.1 / +0.3 / +0.3 / +0.1 | 0.0 / +0.2 / +0.6 / +0.4 (-0.008) | +0.1 / +0.2 / +2.8 / +3.8 (-0.055) | +0.1 / +0.2 / +1.9 / +1.5 (-0.037) |
| skew 0.8, own | -14.1 / +0.7 / +33.9 / +31.3, chi2/n 23 | +0.2 / +0.4 / +0.3 / +0.1 (0.798) | +0.1 / +0.3 / +0.2 / -0.1 (0.801) | +0.2 / +0.7 / +1.4 / -0.1 (0.766) |
| skew 0.8, ref | -15.6 / -1.8 / +31.4 / +30.2, chi2/n 28 | +0.3 / -4.9 / -11.0 / -8.0 (1.047) | +0.1 / -5.0 / -11.3 / -8.6 (1.052) | -0.2 / -6.7 / -15.3 / -6.8 (1.208) |
| skew 0.8, ref, gates to 2 mm | -15.1 / -1.1 / +32.2 / +30.5 | +0.6 / -5.1 / -12.1 / -9.0 (1.082) | 0.0 / -5.5 / -13.6 / -11.4 (1.120) | -0.2 / -6.9 / -16.1 / -7.9 (1.230) |
| skew 0.8, ref, MC-level noise | -15.5 / -1.8 / +31.5 / +30.2 | +0.4 / -4.9 / -11.1 / -8.1 (1.050) | +0.1 / -5.0 / -11.3 / -8.6 (1.054) | -0.1 / -6.8 / -15.6 / -6.7 (1.222) |

### MC data

| data, kappa | K = 1 | K = 2 (s) | K = 3 (s) | K = 4 (s) |
|---|---|---|---|---|
| Poiseuille, ref (true 2.98) | -0.3 / -0.6 / -0.6 / -0.3, 2.92 | +0.3 / -0.4 / -1.6 / -1.3 (+0.026), 2.85 | +0.3 / -0.4 / -1.8 / -1.6 (+0.030), 2.85 | 0.0 / -0.7 / +3.5 / +16.0 (-0.066), 2.28 |
| Poiseuille, own (true 2.68) | -0.3 / -0.6 / -0.6 / -0.3, 2.62 | +0.4 / -0.3 / -1.6 / -1.3 (+0.027), 2.54 | +0.3 / -0.3 / -2.6 / -2.8 (+0.048), 2.53 | 0.0 / -0.6 / +3.0 / +14.4 (-0.054), 2.06 |
| Poiseuille, ref, gates to 2 mm (true 1.99) | +0.4 / +0.8 / +0.8 / +0.4, 1.86 | +0.1 / +0.8 / +1.4 / +0.9 (-0.013), 1.84 | 0.0 / +0.8 / +0.8 / 0.0 (0.000), 1.84 | 0.0 / +0.7 / +1.2 / +1.2 (-0.008), 1.83 |
| skew 0.8, ref (true 3.41) | -16.2 / -2.8 / +30.5 / +29.7, 27.5 | -2.0 / -2.6 / -0.9 / +0.3 (0.775), 2.18 | -0.4 / -1.3 / +3.1 / +5.7 (0.693), 1.87 | -0.5 / -1.8 / +0.7 / +5.2 (0.755), 1.85 |
| skew 0.8, own (true 4.15) | -14.7 / -0.4 / +32.9 / +30.8, 25.4 | -1.9 / +0.9 / +6.4 / +5.6 (0.638), 3.54 | +0.1 / +3.5 / +16.8 / +18.6 (0.434), 2.77 | +0.1 / +3.5 / +16.9 / +18.6 (0.431), 2.77 |
| skew 0.8, ref, gates to 2 mm (true 2.96) | -15.1 / -1.0 / +32.2 / +30.5, 38.4 | -1.3 / -2.2 / -1.8 / -0.6 (0.808), 2.16 | -0.4 / -1.4 / +1.6 / +3.8 (0.728), 2.02 | -0.5 / -1.7 / +0.7 / +4.2 (0.755), 2.01 |

Flow parameters, K = 2, gates to 3 mm: Poiseuille v_mean -1.0 %, v_max -1.0 %, s = +0.026 +- 0.004; skew 0.8 with
kappa ref v_mean -2.1 %, v_max -2.7 %, s = 0.775 +- 0.010, peak at 710 um (true 704); with kappa own v_mean +4.4 %,
v_max +0.6 %, s = 0.638 +- 0.012, peak at 744 um. Largest single-depth errors: Poiseuille K = 4 +18.4 % at 1.75 mm;
skew K = 2 ref -2.8 % at 0.5 mm, K = 2 own +7.4 % at 1.5 mm.

For comparison (free 12-coefficient spline, MC data, gates to 3 mm): model-C library, smoothed: Poiseuille +0.3 / +1.8 /
-13.6 / +28.9; skew 0.8 (unsmoothed): +0.4 / +3.6 / +22.8 / +30.0; kernel model (Pade): Poiseuille +0.1 / +0.8 / +5.4 / +44.5.

## Conclusions

1. With the walls known and K <= 2 (v_max or v_mean, plus skew), the kernel model retrieves both MC profiles to within
   2.8 % of v_max at every depth, including the far wall, with kappa from a reference profile; v_mean to 1-2 %, s to
   0.03. The best free-spline fit so far had +13 % at 1.5-2 mm (model-C library, gates to 6 mm, smoothed).
2. The skewed case involves a cancellation, so the 2-3 % should not be taken as the accuracy for skewed flow. On exact-model
   data the reference kappa gives -11 % at 1-1.5 mm (s = 1.05): the closure error of a wrong kappa. On MC data the
   skew profile's own kappa gives +6 to +7 % (s = 0.64): model C's physics error against the MC. The two are 6-11 % each and
   of opposite sign here. A converged outer iteration (kappa at the estimate) should approach the own-kappa result, so
   about +6 to +7 % at 1-2 mm for skew 0.8 with K = 2; for the Poiseuille the two kappa give the same answer (within 2 %).
3. chi2 cannot choose K. On the MC data chi2/n falls from K = 1 to K = 4 (Poiseuille 2.92 to 2.28) while the far-wall
   error grows to +16 %: the model error (chi2/n of the true profile 2-4, against 1 for the data noise) exceeds what
   separates the families, and the deep gates (2-3 mm) drive it (with gates to 2 mm, K = 4 stays within 1.3 % on the
   Poiseuille MC data). The one clear verdict: a parabola is rejected for the skewed data (chi2/n 25-38 against 2-3.5).
   K must come from prior knowledge (flow modelling, vessel geometry) until the model error is reduced.
4. The closure's shape parameter kappa matters at the 5-10 % level for skewed profiles (steep shear near the probe), much
   more than for the parabola. It must follow the estimate (outer iteration) and is itself a model-C quantity, with model
   C's physics error and chain noise (0.23 at 1 mm for skew 0.8 looks like noise).

Caveats: the MC profiles are members of the K = 2 family; a profile outside the family (misspecification) is not
tested. In the exact-model test the kernel, kappa and data come from the same chains, so the own-kappa case is
optimistic. Delta for the skewed data is from the model-C fit at its (wrong) estimate. One MC run per profile.

## Options

- Outer iteration for kappa: scalar moments of the library at the current estimate (CPU), refit; tests whether the
  converged skew result is the +6 to +7 % of own kappa.
- Misspecification: exact-model evaluation (CPU, about 25 min each) and fits for a profile outside the family (blunt
  power-law profile, or a channel of 1.8 mm fitted with walls assumed at 2 mm); an MC run of a blunt profile would need
  the GPU (about 1.6 h, after the queue).
- Step 2 (kernel and closure from the gated MC): removes model C's physics error, which is now the dominant term (6-10 %
  for skew 0.8 at 1-2 mm). With K <= 2 the data carry ample information, so accuracy is set by the model.

## Reproduce

```
python kernel_param.py --fisher
python kernel_param.py --data DATA --kappa ref|own [--zfit 2000] [--noisy] --threads 3   (DATA = ex_true, ex_skew, mc_true, mc_skew)
python plot_kernel_param.py   -> kernel_param.png
```
CPU, 7 jobs in parallel: 14 fits (K = 1..4 each) in 50 min; Fisher 1 min.
