# Doppler-variance kernel of model C: step 1 of the deterministic alternative (CPU, 2 Dec 2026)

Agreed with Gijs on 2 Dec 2026 (models doc, section 12, "A deterministic alternative to model C"). Question: is
model C's g(Z_g, tau) described well enough by the second moment of the path Doppler phase, a kernel K(Z_g) that does
not depend on v (so that <Omega^2>(Z_g) = c^T K(Z_g) c is quadratic in the profile coefficients c), plus a small shape
correction, to retrieve the profile; and how many profile parameters do the gates support? CPU only, on the existing
2^22-chain library of the 3 mm fits (`results_modelC/deep_blood/paths/paths_blood_th20_n26.npz`, seed 2).

## Method (`kernel_closure.py`, `kernel_analyse.py`)

- Per score s of the library (weight W_s, gate Z_g), model C's factor cos(K0 tau P_s) gamma_end gamma_end Prod gamma_mid
  is expanded to tau^4: f_s = 1 - tau^2 Q_s / 2 + tau^4 R_s, with Q_s = (K0 P_s)^2 + 2 C_s (C_s from the curvature c_b
  of the narrow kernel b_c and the transit term), R_s from the fourth-order terms (formulas in the docstring).
  K(Z_g) = Sum W_s M_s / Sum W_s with Q_s = c^T M_s c in the fits' 12-coefficient B-spline basis.
- Exact reference: the library's own evaluation (PathEval, CPU) at five test profiles: true (Poiseuille), skew 0.8,
  1 mm channel, and the estimates of the smoothed 2^22 fits of the MC data (`mcfit`) and of the exact-model test (`synfit`).
- Closure models of the wide part: Gaussian exp(-tau^2 <Q> / 2); fourth cumulant; Pade
  exp(-y / (1 + kappa y)) with y = tau^2 <Q> / 2 and kappa = 4 (<R> - <Q>^2 / 8) / <Q>^2 (same tau^2 and tau^4 terms,
  bounded at long lags); mixture of Gaussians over classes of the deepest vertex (250 um).
- Checks: c^T K c = Sum W Q / Sum W to 3e-12 (full library) and 1e-11 (halves); -ln g at the first lag (2 us) equals
  tau^2 <Q> / 2 to 1e-4 at 0.5-3 mm; the series c_b rho^2 - d_b rho^4 matches the b_c table to 1e-4 up to 0.3 um.

Found on the way: model C's b_c table is interpolated linearly in rho (step 0.05 um), so b0 - b(rho) grows like rho,
not rho^2, below 0.05 um. That adds a decay linear in tau at short lags (at 2 us, -ln g is up to 7 times its tau^2
value). Effect on the 1/e rates of the true profile: +0.1 to +0.4 % (table over series, 0.5-3 mm). Negligible for the
fits; model_c_path is unchanged. The closure test uses the series (`--bfix`).

## Closure error (`closure.md`, `halves.md`)

1/e rate of the wide part, closure over exact, true profile, smoothed over gates as the fits (w1 = 200 um from 1 mm):

| closure | 0.5 | 0.75 | 1 | 1.25 | 1.5 | 1.75 | 2 | 2.25 | 2.5 | 2.75 | 3 mm |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Gaussian | 1.018 | 1.032 | 1.021 | 1.009 | 1.012 | 1.045 | 1.036 | 1.002 | 0.966 | 0.990 | 1.047 |
| Pade | 1.001 | 1.005 | 0.998 | 1.000 | 1.005 | 1.010 | 1.012 | 1.001 | 0.986 | 0.993 | 1.020 |

The fourth cumulant alone gives the same 1/e rates as Pade but fails beyond 1/e (truncated series); the deepest-vertex
mixture is not better than the single Gaussian. Over the five test profiles, Pade (smoothed) is within 1-2 % at
1-3 mm except single gates; the Gaussian is 5-13 % too fast at 0.5-0.75 mm for the skewed profile and the 1 mm channel.

Systematic part against chain noise, from the two halves of the library (gid even / odd): chi2 per band (MC data noise,
26 lags, 10 gates per band) of the systematic closure error (mean of the halves minus half their difference) and of
the chain noise of the full library's shape (half the difference), smoothed:

| | 0.5-1 | 1-1.5 | 1.5-2 | 2-2.5 | 2.5-3 mm |
|---|---|---|---|---|---|
| Gaussian, systematic | 327 | 162 | 480 | -17 | 569 |
| Pade, systematic | 83 | 78 | 7 | 76 | 429 |
| Pade, chain noise of the 2^22 library | 268 | 73 | 84 | 109 | 268 |

Correction of an earlier statement in the chat: the 2-3 % excess of the Gaussian rate at 0.5-0.75 mm is not clearly
systematic; the halves give 0.997 / 0.989 and 1.040 / 1.064, so chain noise in the shape is large even there.

The shape parameter kappa(Z_g) (smoothed) is +0.03 to +0.05 at 0.5-2 mm for the true profile and both fit estimates
(those differ from the true profile by up to 0.03), larger where the shear near the probe is steep (skew 0.08-0.23,
1 mm channel 0.10-0.21), and noise-dominated beyond 2 mm (+-0.05). Holding kappa at the current estimate during an
LM pass (as Delta_k) is therefore reasonable.

## Information in the gates (`fisher.md`)

Fisher matrix of the 12 B-spline coefficients at the true profile (kernel model, MC data noise, no penalty). With gates
to 3 mm, every eigen-profile, including those peaking at 1.6-1.94 mm, has a 1-sigma amplitude of at most 2.6 % of
v_max; with gates to 2 mm the two nearest the far wall are lost (12.6 and 72 %). But a 10 % amplitude of the far-half
eigen-profiles (peaks 1.3-1.94 mm) changes the 1/e rates by only 0.3-1.8 % at the 1-2 mm gates and 0.5-2.2 % at
2-3 mm, worth 15-480 in chi2. The model must be right to well below that.

## Fits with the kernel model (`logs/fit_*.log`)

LM with the fits' B-spline basis, penalty and EHF start; n = 1 by the EHF plus the Delta of the smoothed MC fit (held
fixed); kernel, kappa and (for the exact-model data) the data smoothed as the fits. Exact-model data: the library's
exact evaluation at the true profile, noise-free unless stated. Error in % of v_max, median (rms).

| fit | gates | chi2/n (true) | 0-0.5 | 0.5-1 | 1-1.5 | 1.5-2 mm |
|---|---|---|---|---|---|---|
| exact-model data, Gaussian | 3 mm | 2.13 (3.17) | -1.9 (1.9) | -2.4 (2.6) | -9.0 (11.2) | +68.1 (88.8) |
| exact-model data, Pade, kappa from the true profile | 3 mm | 1.16 (1.39) | -0.2 (0.2) | -0.2 (0.5) | -9.0 (11.1) | +70.3 (84.2) |
| exact-model data, Pade, kappa from `mcfit` | 3 mm | 1.33 (1.59) | -0.2 (0.3) | -0.2 (0.5) | -9.6 (12.0) | +66.3 (79.4) |
| same, MC-level noise (seed 1) | 3 mm | 2.33 (2.61) | -0.1 (0.3) | -0.2 (0.7) | -8.4 (10.8) | +66.5 (80.9) |
| same, noise-free | 2.5 mm | 0.74 (1.07) | -0.2 (0.3) | -0.3 (1.0) | +3.4 (6.8) | +78.8 (96.5) |
| same, noise-free | 2 mm | 0.65 (0.77) | -0.2 (0.3) | -0.3 (1.0) | +3.2 (6.5) | +72.8 (83.9) |
| MC data, Gaussian | 3 mm | 1.26 (3.26) | -1.6 (1.7) | -1.7 (4.0) | +2.6 (11.0) | +33.1 (32.9) |
| MC data, Pade | 3 mm | 1.48 (2.98) | +0.1 (0.3) | +0.8 (2.6) | +5.4 (13.6) | +44.5 (52.6) |
| MC data, Pade | 2.5 mm | 1.44 (2.58) | +0.1 (0.3) | +1.0 (2.4) | +9.2 (11.7) | +43.9 (50.5) |
| MC data, Pade | 2 mm | 1.43 (1.99) | +0.1 (0.2) | +0.9 (2.9) | +11.5 (16.7) | +45.0 (47.7) |

For comparison, the model-C library fits of the MC data, smoothed: gates to 3 mm +0.3, +1.8, -13.6, +28.9; gates to
6 mm +0.2, +1.1, +0.9, +13.2 (`results_modelC/fits/SUMMARY_smooth.md`).

## Conclusions

1. The kernel reproduces model C exactly at order tau^2, and with the Pade shape correction its 1/e rates to about 1 %
   (systematic part, 0.5-2.5 mm). The forward model is then deterministic and costs microseconds per profile apart
   from the n = 1 EHF; the near half is retrieved to -0.2 % of v_max in the exact-model test, as well as with the
   library and without any chain noise in the v-dependence.
2. The far half is not retrieved: +66 to +79 % at 1.5-2 mm in the exact-model test, with gates to 2, 2.5 or 3 mm and
   with or without noise. The residual closure error (systematic, about 80 in chi2 per band at 0.5-2.5 mm) plus the
   2^22 library's chain noise in the shape (70-270 per band) exceed the chi2 that the far-wall eigen-profiles carry
   (15-480 for 10 % of v_max at 3 mm gates; under 1 at 2 mm gates for the last two). With a free 12-coefficient
   B-spline, the last two to four coefficients follow any error of the model at the 1 % level.
3. On the MC data the model-C kernel removes the dip at 1.1 mm of the library fits but overshoots the far wall
   (+33 to +45 %); the true profile is still rejected (chi2/n 3.0 against 1.5), as with the library: the physics
   error of model C against the MC remains, whatever the representation.
4. So the kernel solves the stochastic-noise problem of model C (deterministic, exact derivatives, cheap), but not
   the far-wall problem of a free profile: that needs either a model whose shape is right to well below 1 % at the
   1-3 mm gates or fewer free parameters at the far wall.

## Options (for Gijs to decide)

- Parametric profiles with the kernel model (CPU, cheap): e.g. v_max and wall position(s), or v_max and skew, fitted to
  the same exact-model data and the MC data; Fisher analysis of each family. The far wall is then tied to the near
  half, where the kernel model is already accurate. This is the test that decides whether step 2 is worth it.
- Shape from the estimate instead of a fixed analytic family: g = F_Z(tau^2 <Q> / 2) with F_Z taken from a full
  evaluation at v_k each outer iteration (as Delta_k); the closure error is then second order in v - v_k.
- Step 2 as planned (kernel tally in the gated MC, GPU code about 1-2 days and a long run): removes model C's physics
  error. Not before the parametric test, and not while the seed ensemble occupies the GPU (about 20 h from 13:35, 2 Dec).

## Reproduce

```
python kernel_closure.py --moments
python kernel_closure.py --exact true
python kernel_closure.py --exact NAME --bfix          (NAME = true, skew, tube1, mcfit, synfit)
python kernel_closure.py --moments --half H ; python kernel_closure.py --exact true --bfix --half H   (H = 0, 1)
python kernel_analyse.py --closure ; python kernel_analyse.py --halves ; python kernel_analyse.py --fisher
python kernel_analyse.py --fit CASE [--zfit 2000|2500]   (CASE = closure_gauss, closure_pade, closure_pade_k, closure_pade_k_noisy, mc_gauss, mc_pade)
python plot_kernel.py                                 -> kernel_test.png
```
CPU times with 6-7 jobs in parallel: moments 27 min, exact evaluation 20-26 min per profile, a fit 17-37 min.
