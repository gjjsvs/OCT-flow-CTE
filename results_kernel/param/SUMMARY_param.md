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

## Conclusions of the first pass (partly superseded, see the update below)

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

## Update (2 Dec 2026, evening): outer iteration for kappa, profiles outside the family, wrong walls

Asked by Gijs: (1) the outer iteration for kappa, (2) misspecification, including a strongly skewed profile with a steep
gradient at the near wall and a wall position that is not accurate. Figure: `kernel_param2.png` (models doc Figure 12.3).

### Outer iteration (`--outer 3`)

After each LM fit, kappa(Z_g) is recomputed from the library's scalar moments at the estimate (`kernel_closure.
scalar_moments`, 60-180 s on CPU; checked bit for bit against the saved moments of the true profile, `--check-scalar`,
`../logs/check_scalar.log`) and the fit is repeated, 3 times per K; K = k + 1 starts from the K = k solution and its
kappa. kappa is scale-free (kappa(lambda v) = kappa(v)), so for K = 1 one update (to the parabola's own kappa) settles it. For K >= 2 the largest change per
update was 0.02-0.30, then up to 0.12, then up to 0.035 (skewexp K = 3; elsewhere 0.013 or less): settled within the
3 updates except skewexp K = 3, whose errors still moved by about 1 %. Correction of my earlier
statement in the conversation that it converges after the first update: that was true only of K = 1.

Converged kappa (rows as the tables above; median per band, (s), chi2/n; true profile with the reference kappa in brackets):

| data | K = 1 | K = 2 (s) | K = 3 (s) | K = 4 (s) |
|---|---|---|---|---|
| exact, Poiseuille (1.59) | +0.1 / +0.3 / +0.3 / +0.1, 1.38 | 0.0 / +0.2 / +0.4 / +0.3 (-0.005), 1.37 | 0.0 / +0.2 / +0.5 / +0.5 (-0.007), 1.37 | 0.0 / +0.1 / -3.0 / -7.5 (0.062), 1.32 |
| exact, skew 0.8 (3.15) | -15.6 / -1.8 / +31.4 / +30.2, 28.3 | +0.2 / +0.4 / +0.5 / +0.3 (0.794), 1.83 | +0.1 / +0.3 / +0.2 / -0.1 (0.801), 1.77 | +0.2 / +0.6 / +1.2 / -0.3 (0.773), 1.74 |
| MC, Poiseuille (2.98) | -0.3 / -0.6 / -0.6 / -0.3, 2.62 | +0.4 / -0.2 / -1.4 / -1.2 (0.026), 2.58 | +0.3 / -0.3 / -2.4 / -2.6 (0.046), 2.58 | 0.0 / -0.5 / +3.0 / +14.1 (-0.053), 2.19 |
| MC, Poiseuille, gates to 2 mm (1.99) | +0.3 / +0.7 / +0.7 / +0.3, 1.78 | +0.2 / +0.6 / +0.9 / +0.5 (-0.005), 1.76 | 0.0 / +0.6 / -1.4 / -2.8 (0.043), 1.75 | 0.0 / +0.6 / -1.5 / -3.0 (0.044), 1.75 |
| MC, skew 0.8 (3.41) | -16.2 / -2.8 / +30.5 / +29.7, 27.6 | -1.9 / +0.5 / +5.5 / +4.9 (0.656), 2.84 | +0.1 / +3.0 / +14.1 / +15.5 (0.489), 2.19 | 0.0 / +2.9 / +13.7 / +15.6 (0.498), 2.20 |
| MC, skew 0.8, gates to 2 mm (2.95) | -15.1 / -1.0 / +32.2 / +30.5, 38.4 | -1.2 / +1.2 / +5.5 / +4.6 (0.668), 3.19 | 0.0 / +2.9 / +13.9 / +15.3 (0.492), 2.53 | 0.0 / +2.8 / +13.6 / +16.1 (0.500), 2.55 |

- Exact-model skew 0.8: the converged kappa removes the closure error of the reference kappa (K = 2: -11 % at 1-1.5 mm
  becomes +0.5 %, s = 0.794 against 0.8), as the own-kappa run predicted.
- MC skew 0.8, K = 2: +5 to +6 % at 1-2 mm (largest +6.4 % at 1.5 mm), s = 0.656 +- 0.011, v_mean +3.6 %, v_max +0.2 %,
  peak at 739 um (true 704). The first pass's 2-3 % was the cancellation described in conclusion 2; this is the honest
  number, model C's physics error against the MC. K = 3 and 4 absorb more of the model error (+14 to +16 % at 1-2 mm)
  while chi2/n falls (2.84 to 2.19): chi2 would choose the wrong K.
- MC Poiseuille: K <= 3 within 2.6 % at every band; K = 4 +14 % at 1.5-2 mm with gates to 3 mm, within 3 % with gates to 2 mm.

### Profiles outside the family (exact-model data, gates to 3 mm, kappa iterated)

Test profiles (`kernel_closure.xprofile`, all with maximum 5 mm/s; exact library evaluations `kernel_closure.py
--exact NAME --bfix`, about 25 min each on CPU, `../logs/exact_*.log`):

- skewexp: v ~ (1 - x)(1 - exp(-x / 0.1)), x = z / D; maximum at 436 um, wall slopes 3.6 and 0.36 times the parabola's
  (the near wall at the probe); a strongly skewed profile with a steep near-wall gradient.
- blunt3: 1 - |u|^3; symmetric, flatter top, wall slopes 1.5 times the parabola's.
- tube18: Poiseuille in a channel of 1.8 mm (v = 0 from 1.8 to 2 mm), fitted with the walls assumed at 0 and 2 mm:
  the true far wall is shallower than assumed.
- Poiseuille in the 2 mm channel fitted with the walls assumed at 0 and 1.8 mm: the true far wall is deeper than
  assumed (exact-model and MC data). The 2 mm spline space cannot hold the family's kink at 1.8 mm (projection errors
  2.5-15 %), so the kernel is computed in the family basis itself (`kernel_closure.py --basis-dfit 1800`, 15 min,
  checked against the spline kernel on the shared 2 mm basis to 1.2e-13, `../logs/family_kernel_d1800.log`;
  `kernel_param.py --dfit 1800`).

Family error (`param_misspec_check.py`, `misspec_check.md`): the best least-squares fit of the true profile by the
family over 0-2 mm, i.e. what K parameters could reach with a perfect forward model. Fit error and family error, median
per band; chi2/n of the fit:

| profile | K | fit | family | chi2/n |
|---|---|---|---|---|
| skewexp | 1 | -42.8 / -2.4 / +31.6 / +21.9 | -46.9 / -10.2 / +23.8 / +18.3 | 137.7 |
| | 2 | -26.7 / -9.1 / -19.0 / -22.6 (s 1.56) | -18.4 / +11.3 / +2.3 / -10.4 | 43.2 |
| | 3 | -6.1 / -13.2 / -11.0 / +16.0 | -5.1 / +4.4 / -3.7 / +3.6 | 18.3 |
| | 4 | +1.1 / -4.1 / +1.2 / -2.5 | -0.5 / -0.7 / +0.5 / -0.8 | 40.4 |
| blunt3 | 1 | -14.0 / -5.8 / -5.8 / -14.0 | -8.3 / +4.1 / +4.1 / -8.3 | 23.4 |
| | 2 | -1.9 / -2.6 / -26.0 / -34.9 (s 0.56) | as K = 1 (symmetric) | 3.27 |
| | 3 | +0.2 / +0.5 / -6.7 / -10.1 (s 0.16) | +0.4 / -0.2 / -0.2 / +0.4 | 1.58 |
| | 4 | +0.2 / +0.5 / -6.5 / -9.4 (s 0.16) | +0.4 / -0.2 / -0.2 / +0.4 | 1.58 |
| tube18 | 1 | -2.3 / +0.3 / +12.6 / +27.5 | -7.1 / -9.9 / +2.4 / +21.7 | 3.24 |
| | 2 | -0.1 / +1.3 / +10.0 / +24.2 | +5.3 / -0.6 / -6.3 / +9.4 | 2.47 |
| | 3 | -0.3 / -0.4 / -11.5 / +0.4 | -2.5 / +2.7 / -3.0 / +2.3 | 1.76 |
| | 4 | +0.1 / +0.1 / -5.3 / -0.6 | +0.7 / -0.5 / +0.8 / -0.9 | 1.26 |
| Poiseuille, walls at 1.8 | 1 | +2.5 / +0.2 / -11.8 / -26.3 | +5.8 / +6.9 / -5.9 / -24.3 | 2.64 |
| | 2 | 0.0 / -0.8 / -9.0 / -24.5 | -4.4 / +1.8 / +4.5 / -18.4 | 1.69 |
| | 3 | 0.0 / -0.8 / -9.4 / -24.7 | +2.5 / -2.8 / +4.0 / -13.8 | 1.70 |
| | 4 | -0.1 / -0.9 / -6.3 / -20.6 | -1.0 / +0.2 / +0.4 / -10.2 | 1.63 |
| same, MC data | 1-4 | +2.0 / -0.6 / -12.5 / -26.5 (K = 1) to -0.3 / -1.7 / -12.5 / -22.7 (K = 4) | as above | 5.47 / 4.88 / 4.94 / 4.49 |

Flow parameters at the largest K: skewexp K = 4 v_mean -1.8 %, v_max +1.7 %, peak at 408 um (436), largest error 5.0 %;
blunt3 K = 3 v_mean -4.8 %, v_max +0.4 %, largest error 12 %; tube18 K = 4 v_mean -2.6 % (of the 2 mm mean), v_max
-0.2 %, largest error 8.2 % (in the 1.8-2 mm gap). With MC-level noise added, skewexp is unchanged within 0.3 % (the
errors are systematic). Logs: `logs/fitp_ex_{skewexp,blunt3,tube18}_ref*_o3.log`, `logs/fitp_*_d1800_o3.log`.

### Closure error and the fixed point (`misspec_check.md`)

chi2/n of the true profile on its own exact-model data (noise-free, so a perfect forward model would give 0; sigma is
the MC noise), through the 2 mm splines, against the converged fits:

| profile | true, kappa of mcfit | true, own kappa | fits, kappa iterated (K = 2 / 3 / 4) | converged kappa at 0.5 / 0.75 / 1 mm |
|---|---|---|---|---|
| Poiseuille | 1.59 | 1.39 | 1.37 / 1.37 / 1.32 | 0.03 / 0.05 / 0.04 |
| skew 0.8 | 3.15 | 1.78 | 1.83 / 1.77 / 1.74 | 0.08 / 0.10 / 0.23 |
| skewexp | 13.3 | 60.8 | 43.2 / 18.3 / 40.4 | 0.36 / 0.48 / 0.54 |
| blunt3 | 2.90 | 1.52 | 3.27 / 1.58 / 1.58 | 0.08 / 0.08 / 0.16 |
| tube18 (projection error 2.5 %) | 2.00 | 1.23 | 2.47 / 1.76 / 1.26 | 0.04 / 0.06 / 0.07 |

Two different failures:

1. skewexp: the Pade closure fails. With its own kappa (0.36-0.54 at 0.5-1 mm, ten times the parabola's) the true
   profile gives chi2/n 61 on noise-free data, worse than the four-parameter estimate (40) and the three-parameter one
   (18, which is wrong by 11-16 % at 0.5-2 mm). chi2 therefore cannot point to the truth, and the four-parameter result
   (within 4 %) is partly luck. The closure test of the earlier profiles (`../SUMMARY_kernel.md`: Pade within 1-2 % in
   the 1/e rate) did not include a profile this steep; see the closure test below.
2. blunt3 and tube18: the closure is adequate (true profile 1.52 and 1.23 with own kappa), but the outer iteration
   stops at a fixed point, a = argmin chi2(a; kappa(a_previous)), which is not the minimum of chi2(a; kappa(a)). At the
   blunt3 fixed point chi2/n is 1.58 against 1.52 at the truth (Delta chi2 = 94 over 1560 points), with -6.7 / -10.1 %
   at 1-2 mm and a spurious s = 0.16; tube18 similarly (1.26 against 1.23, -5.3 % at 1-1.5 mm). Minimizing with kappa
   following the profile would move away from these fixed points; whether to the truth is not yet tested.

### Closure test for the new profiles (`param_misspec_check.py --closure`, appended to `misspec_check.md`)

As `kernel_analyse.py --closure` (smoothed), with the moments from `scalar_moments`: 1/e rate of |g| of the wide part,
closure / exact, at 0.5 / 0.75 / 1 / 1.5 / 2 mm; chi2 per band 0.5-1 / 1-1.5 / 1.5-2 mm (MC noise sigma, 260 points per
band; includes the library's chain noise, so compare between rows rather than with 260):

| profile | Gaussian | Pade | class mixture |
|---|---|---|---|
| Poiseuille | 1.018 / 1.032 / 1.021 / 1.012 / 1.036; 802 / 276 / 487 | 1.001 / 1.005 / 0.998 / 1.005 / 1.012; 297 / 112 / 75 | 1.016 / 1.030 / 1.015 / 0.994 / 1.014; 491 / 376 / 334 |
| skewexp | 1.172 / 1.223 / 1.196 / 1.033 / 1.035; 17112 / 4959 / 744 | 0.927 / 0.871 / 0.712 / 0.997 / 0.991; 60400 / 30089 / 103 | 1.157 / 1.138 / 1.121 / 1.029 / 1.016; 6270 / 1723 / 493 |
| blunt3 | 1.043 / 1.062 / 1.077 / 1.036 / 1.064; 2585 / 1331 / 1209 | 0.999 / 1.014 / 0.983 / 1.008 / 1.013; 517 / 404 / 64 | 1.040 / 1.051 / 1.044 / 1.011 / 1.030; 1029 / 427 / 701 |
| tube18 | 1.022 / 1.036 / 1.037 / 1.020 / 1.038; 1114 / 452 / 377 | 1.001 / 1.006 / 0.996 / 1.006 / 1.008; 330 / 115 / 68 | 1.020 / 1.033 / 1.022 / 0.997 / 1.006; 569 / 321 / 209 |

For blunt3 and tube18 Pade is as good as for the parabola (rates within 1.7 %), confirming that their 5-10 % errors
come from the fixed point, not the closure. For skewexp every closure fails at 0.5-1.25 mm: the Gaussian decays 17-22 %
too fast, Pade 7-29 % too slow (kappa 0.4-0.5 over-weights the few paths with a large Doppler variance from the steep
wall), and the class mixture (classes of the deepest vertex) is 12-16 % too fast but has 10 times less chi2 than Pade.
The true decay lies between the Gaussian and Pade. The fourth-cumulant variants (cum4, mix4) are worse still (in the
.md). From 1.5 mm all closures are within 3 %. A better closure for steep shear would need more of the distribution
of the path Doppler variance than two moments, for example Pade per class of the deepest vertex.

### Conclusions of the update

1. kappa iterated at the estimate: honest numbers for in-family profiles. MC skew 0.8 with two parameters: +5 to +6 %
   at 1-2 mm (largest +6.4 %), s 0.66 (0.8), v_mean +3.6 %, v_max +0.2 %; MC Poiseuille within 1.4 % (K = 2). Within
   the 10-20 % Gijs considers useful, and model C's physics is now the largest error for these profiles.
2. More parameters do not help on MC data: K = 3, 4 fit the model error (+14 to +16 % for skew 0.8) and chi2 prefers them.
3. Outside the family, exact-model data: with enough parameters to represent the profile (family error below 1 %) the
   band medians reach 4-10 % (skewexp K = 4: 4 %, largest single error 5 %; blunt3 K = 3: 10 %, largest 12 %; tube18
   K = 4: 5 %, largest 8 % in the 1.8-2 mm gap). With too few parameters the errors are 10-45 %. chi2/n then is large for
   skewexp (18-138) and blunt3 with K = 1 (23), but only moderately raised for blunt3 with K = 2 (3.27, -35 % at
   1.5-2 mm) and tube18 with K = 2 (2.47, +24 %), against 1.2-1.5 at the truth; on MC data, where model C's physics
   already gives chi2/n 2.7-4.2 at the truth, those would go unnoticed. The causes of the 4-10 % are the closure
   (skewexp) and the fixed point of the outer iteration (blunt3, tube18), not the information in the data.
4. Wall position: a far wall assumed 0.2 mm too shallow costs -9 to -25 % at 1-2 mm for every K (the family is zero
   where the truth is up to 36 % of v_max); a wall assumed 0.2 mm too deep costs +10 to +27 % with K <= 2 and 5 % with
   K = 4. On MC data the too-shallow wall raises chi2/n from 2.58 to 4.88 (K = 2), so chi2 can flag it; on exact-model
   data less clearly (1.37 to 1.69), and the too-deep wall is absorbed by K = 3, 4 (chi2/n 1.26 at K = 4, below the
   truth's 1.23 + projection error).
5. chi2 still cannot choose K on MC data; across K it now also mixes changes of kappa, since each K converges to its
   own kappa.

Caveats: exact-model tests only for the out-of-family profiles (no MC run of them; model C's physics error comes on
top); one realisation of each; the d1800 kernel's projection (family basis) differs from the 2 mm runs' (splines), so the
chi2 of the two wall assumptions differ also by that (the 2 mm basis is exact for K <= 2, 1.6e-4 and 7.5e-4 for K = 3, 4).

## MC data with a static backdrop (`--case static`, 3 Dec 2026)

Gated MC data of the Poiseuille channel with blood at rest below it (`results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15`).
Kernel from the static model-C library (`results_modelC/case_static`, 2^22 chains, medium to 3 mm;
`kernel_closure.py --case static --moments` -> `results_kernel/kc_n26_static_moments.npz`, 73 blocks in 680 s, identity
check 1.6e-12); Delta, reference kappa and W0 from the static model-C runs; n = 1 EHF in the 3 mm medium. kappa from
the true profile as reference, then iterated at the estimate (`--kappa ref --outer 3`). Logs
`logs/fitp_static_mc_true_ref_z{3000,2000}_o3.log`; figure `kernel_param_static.png` (`plot_kernel_param_static.py`).

| gates to | K | chi2/n (true profile) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | v_max (true 5000 um/s) | s (true 0) |
|---|---|---|---|---|---|---|---|---|
| 3 mm | 1 | 3.99 (8.19) | -1.1 | -2.3 | -2.3 | -1.1 | 4875 +- 7 | |
| | 2 | 3.75 | +0.4 | -1.7 | -4.6 | -3.5 | 4839 +- 7 | +0.064 +- 0.005 |
| | 3 | 3.82 | +0.2 | -1.8 | -6.3 | -5.9 | 4807 +- 16 | +0.099 +- 0.020 |
| | 4 | 3.23 | -0.1 | -1.6 | -5.0 | +2.1 | 4784 +- 13 | +0.099 +- 0.022 |
| 2 mm | 1 | 3.67 (8.56) | -0.5 | -1.1 | -1.1 | -0.5 | 4941 +- 7 | |
| | 2 | 3.52 | +0.3 | -0.8 | -2.5 | -2.0 | 4913 +- 8 | +0.037 +- 0.005 |
| | 3 | 3.52 | +0.1 | -0.9 | -5.7 | -6.6 | 4860 +- 16 | +0.105 +- 0.021 |
| | 4 | 3.39 | -0.0 | -1.1 | -3.3 | +1.3 | 4855 +- 18 | +0.062 +- 0.039 |
| matched backdrop, 3 mm (above) | 1 / 2 / 3 / 4 | 2.2-2.6 (2.98) | -0.3 / +0.4 / +0.3 / -0.0 | -0.6 / -0.2 / -0.3 / -0.5 | -0.6 / -1.4 / -2.4 / +3.0 | -0.3 / -1.2 / -2.6 / +14.1 | | |

Errors are band medians, % of v_max.

1. Usable: K = 1, 2 stay within 5 % of v_max in every band, K = 3, 4 within 7 %. This compares with -10.1 % at
   1-1.5 mm and +29 % at 1.9 mm for the best model-C fit with free B-splines of the same data (generic start,
   `results_modelC/fits/SUMMARY_invert_cases.md`).
2. But the kernel model describes these data worse than the matched ones: the true profile scores chi2/n 8.2-8.6
   against 3.2-4.0 at the estimates (matched: 2.98 against 2.2-2.6). The excess is a model error inherited from model C
   with the static backdrop (its separate run at the true profile scores 7.22; it decorrelates faster than the MC at
   the gates below the channel, rate data / model 0.85-0.99 at 1.95-2.95 mm).
3. The sign follows: every K estimates the velocity low (v_max -2.5 % with K = 1, gates to 3 mm), and K = 2 invents
   a skew of 0.06 for a symmetric profile. Gates to 2 mm halve the K = 1, 2 errors, but the true profile's chi2/n is as
   high there (8.56), so the model error is not confined to light from below the channel.
4. As on the other data sets, K = 3, 4 make the 1-2 mm bands worse, and chi2 cannot choose K.

Findings 2 and 3 are superseded for the gates to 2 mm by the next section: there the excess was the static library's
chain noise, not physics.

## Pooled kernels: the static fit's error at gates to 2 mm is chain noise of one library (3 Dec 2026, evening)

The static library is 31 % high in <Q> at 1.5-2 mm because of a single chain (`results_kernel/mus/SUMMARY_mus.md`). At
gates shallower than 2 mm the backdrop does not enter the model (a path reaching depth z has Z_g >= z), and the static
and matched MC data are practically the same photons there (difference 0.0-0.2 of the combined noise in chi2/n); Delta
and n = 1 are identical in the two setups, W0 differs by +-3-7 % chain noise. So those gate bins can be pooled over the
static library and the five matched ones (seeds 2, 4-7; 6 x 2^22 chains): `--moments ... --pool-below 1990`. kappa from
the true profile (`--kappa own`, no outer iteration: the kappa passes over pooled libraries are not implemented), so the
kernel is the only difference between the runs of a pair. Logs `logs/fitp_*_own_z*[_pool6|_pool5].log`.

| data, gates to | kernel | K | chi2/n (true profile) | 0-0.5 | 0.5-1 | 1-1.5 | 1.5-2 mm | v_max |
|---|---|---|---|---|---|---|---|---|
| static, 2 mm | static library | 1 | 3.66 (3.89) | -0.5 | -1.1 | -1.1 | -0.5 | 4941 |
| | | 2 | 3.45 | +0.3 | -0.9 | -2.7 | -2.1 | 4907 |
| | | 3 / 4 | 3.38 / 3.29 | +0.1 / 0.0 | -0.9 / -1.2 | -5.8 / -3.3 | -6.7 / +1.7 | 4857 / 4847 |
| static, 2 mm | six pooled | 1 | 1.43 (1.49) | +0.3 | +0.6 | +0.6 | +0.3 | 5031 |
| | | 2 | 1.43 | +0.4 | +0.6 | +0.4 | +0.0 | 5026 |
| | | 3 / 4 | 1.39 / 1.39 | +0.2 / +0.2 | +0.6 / +0.6 | -2.3 / -2.9 | -3.8 / -5.4 | 4980 / 4978 |
| static, 3 mm | static library | 1 | 3.98 (4.90) | -1.1 | -2.3 | -2.3 | -1.1 | 4875 |
| | | 2 | 3.56 | +0.4 | -1.8 | -4.6 | -3.5 | 4835 |
| | | 3 / 4 | 3.53 / 3.11 | +0.2 / 0.0 | -1.8 / -1.7 | -6.4 / -5.2 | -6.1 / +2.0 | 4806 / 4775 |
| static, 3 mm | six pooled below 2 mm | 1 | 3.10 (3.31) | -0.5 | -1.1 | -1.1 | -0.5 | 4940 |
| | | 2 | 2.90 | +0.5 | -0.7 | -2.7 | -2.2 | 4912 |
| | | 3 / 4 | 2.89 / 2.38 | +0.4 / +0.1 | -0.8 / -0.7 | -4.0 / -2.8 | -4.0 / +5.0 | 4890 / 4856 |
| matched, 3 mm | seed 2 | 1 | 2.62 (2.68) | -0.3 | -0.6 | -0.6 | -0.3 | 4968 |
| | | 2 | 2.54 | +0.4 | -0.3 | -1.6 | -1.3 | 4950 |
| | | 3 / 4 | 2.53 / 2.06 | +0.3 / 0.0 | -0.3 / -0.6 | -2.6 / +3.0 | -2.8 / +14.4 | 4933 / 4958 |
| matched, 3 mm | five pooled | 1 | 2.39 (2.45) | -0.3 | -0.6 | -0.6 | -0.3 | 4967 |
| | | 2 | 2.29 | +0.4 | -0.3 | -1.7 | -1.5 | 4945 |
| | | 3 / 4 | 2.29 / 1.77 | +0.5 / +0.2 | -0.3 / -0.5 | -1.2 / +2.0 | -0.7 / +12.7 | 4955 / 4942 |

1. Gates to 2 mm: the static fit's deficit was the static library's chain noise. Pooled, the true profile's chi2/n drops
   from 3.89 to 1.49 and the K = 1, 2 errors stay within +0.6 % of v_max (v_max 5026-5031 um/s), as good as the matched
   data with gates to 2 mm (+0.2 / +0.6 / +0.9 / +0.5, K = 2). Light from below the channel cannot reach these gates.
2. Gates to 3 mm: pooling the shallow bins removes about half the static error (K = 2: -4.6 / -3.5 -> -2.7 / -2.2 % at
   1-1.5 / 1.5-2 mm; true chi2/n 4.90 -> 3.31). The rest comes with the 2-3 mm gates, which only the single static
   library describes. Whether it is chain noise there too, or model C's physics with the static backdrop (finding 2 of
   the previous section), the five static libraries of seeds 8-12 (queued, `run_lib_static_seeds.bat`) will show.
3. Matched data: the seed-2 library was not an unlucky one. Pooling five lowers the true chi2/n from 2.68 to 2.45 and
   moves K = 1, 2 by 0.2 % at most; K = 3 improves (-2.6 / -2.8 -> -1.2 / -0.7). K = 4 with gates to 3 mm overshoots at
   1.5-2 mm in both (+14.4, +12.7), so that is not chain noise.
4. Even pooled, the true profile scores chi2/n 1.5 (static data, gates to 2 mm) and 2.5 (matched, 3 mm), not 1: model
   error remains (closure, W0's chain noise, model C's physics) and grows with the deeper gates.
5. Single-library kernels should not carry conclusions at 1-2 mm. The mu_s fits (`kernel_param_mu.py --pool`) pool by
   default from now on.

## Options

- kappa as a function of the parameters: <Q> = a^T K a is quadratic in a, and <R> is a homogeneous quartic in v (C_s
  quadratic, D_s and P_s^4 quartic in the leg velocity differences), so in the family basis <R> = T_ijkl a_i a_j a_k a_l
  with 35 independent entries per (class, gate) for K = 4: one library pass (estimated 30-60 min on CPU, like
  `--basis-dfit`). Then kappa(a) costs nothing, chi2(a; kappa(a)) can be minimized directly (removes the fixed-point
  bias of blunt3 and tube18, to be tested), and chi2 is comparable across K.
- A closure for steep profiles (skewexp): see the closure test above; candidates are Pade per class of the deepest
  vertex (the class mixture is already 10 times better in chi2 than Pade there; the fourth-cumulant variants are worse),
  or a closure from more than two moments of the path Doppler variance.
- Wall position as a parameter: on the MC Poiseuille data, walls assumed at 1.8 mm raise chi2/n from 2.58 to 4.88
  (K = 2), on exact-model data from 1.37 to 1.69; a scan of D_fit (family-basis kernel per D_fit, 15 min each on CPU)
  would show whether chi2 locates the far wall, tested on tube18 (in the K = 1 family at D_fit = 1.8 mm) and the MC data.
- An MC run of an out-of-family profile (skewexp or blunt3; GPU, about 1.6 h, after the queue), to measure model C's
  physics error there, as for skew 0.8.
- Step 2 (kernel and closure from the gated MC): removes model C's physics error, the dominant term for in-family
  profiles (+5 to +6 % for skew 0.8 at 1-2 mm with K = 2). With K <= 2 the data carry ample information, so accuracy
  is set by the model.

## Reproduce

```
python kernel_param.py --fisher
python kernel_param.py --data DATA --kappa ref|own [--zfit 2000] [--noisy] [--outer 3] [--dfit 1800] --threads 3
python kernel_closure.py --case static --moments           (static-backdrop kernel moments)
python kernel_param.py --case static --data mc_true --kappa ref --outer 3 [--zfit 2000]
python kernel_param.py --case static --data mc_true --kappa own [--zfit 2000] [--moments results_kernel/kc_n26_static_moments.npz,
       results_kernel/kc_n26_moments.npz,results_kernel/kc_n26s{4,5,6,7}_moments.npz --pool-below 1990 --mtag pool6]
python kernel_param.py --data mc_true --kappa own --moments results_kernel/kc_n26_moments.npz,results_kernel/kc_n26s{4,5,6,7}_moments.npz --mtag pool5
       (DATA = ex_true, ex_skew, mc_true, mc_skew, ex_skewexp, ex_blunt3, ex_tube18)
python kernel_closure.py --exact skewexp|blunt3|tube18 --bfix   (exact-model data of the out-of-family profiles)
python kernel_closure.py --check-scalar                         (scalar_moments against the saved moments)
python kernel_closure.py --basis-dfit 1800                      (kernel in the family basis, walls at 0 and 1.8 mm)
python param_misspec_check.py --threads 6                        -> misspec_check.md / .npz
python plot_kernel_param.py    -> kernel_param.png
python plot_kernel_param2.py   -> kernel_param2.png
python plot_kernel_param_static.py -> kernel_param_static.png
```
CPU, 7 jobs in parallel: 14 fits (K = 1..4 each) in 50 min; Fisher 1 min. With `--outer 3`: 4-6 parallel jobs (2-3
threads each), 1-2 h per data set (kappa costs 1-3 min per update).
