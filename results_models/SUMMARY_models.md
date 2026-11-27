# Large-angle candidates A, B, C: forward runs and inversions (Claude, 26-27 Nov 2026)

Reference: the 12 mm coherence-gated MC (`results_mcG12`, files `mcC_GX_<medium>_zg6000_cap15.npz`, 15 deg cap).
The earlier 4 mm run (`results_mcG`) under-samples the far end of the channel for blood and PS 10/mm. It is shown in
`models_forward.png` for completeness only; use `models_forward_mcG12.png`.
Media: PS 4 um Mie at 5/mm and 10/mm, blood (GK alpha 0.49, 35/mm). Errors are given as median (rms) of v_est - v_true in % of
v_max, per depth band 0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm.

## Models as implemented

- **A, path delay** (`ehf_delay.py`, `run_model_a.py` -> `results_modelA`). This is the paraxial EHF with the real phase function. On each
  leg it adds the small-angle path delay sigma = 1/2 int theta_s^2 dz, so the coherence gate selects on
  L = 2 z_m + 2 sigma instead of a fixed turnaround depth.
  - For each start separation xi, the mean and variance of theta^2(z) come from the generating function of the
    Rytov exponent: <theta^2> = -(1/k^2) [tr H + |G1|^2], where G1 and H are mu_s dz times the summed gradient and Hessian of b.
  - The delay distribution is taken as Gaussian with these cumulants (`kind='real'`). An exact version exists for a
    quadratic structure function: a backward Riccati recursion plus an FFT in sigma (`spectrum_exact`).
  - Gate: G(Z_g) = int dz_m D(z_m, Z_g - z_m), convolved with the source coherence function.
- **B, wide events** (`model_b.py`, `run_model_b.py` -> `results_modelB`). The phase function is split at 60 deg.
  - n = 1 is model A with the forward kernel b_<60.
  - n = 2 and n = 3 wide events (> 60 deg) are integrated by QMC (Sobol). Between events the legs are paraxially dressed:
    the intensity in transverse Fourier space is attenuated by exp(-mu_s int [1 - b_f]).
  - At the wide events the Doppler phase is k tau sum (s_i,x - s_{i-1},x) v(z_i). Each leg carries a decorrelation
    factor gamma from its forward scattering, and the beam carries a transit factor.
  - Normalisation: in the single-scattering limit, n = 1 equals the EHF C(Z,0) = int I^2 d^2rho (K = 1.0002).
- **C, slab CTE** (`model_c.py`, class `SlabCTE`). Discrete-ordinates transport in transverse Fourier kappa and
  path-length Fourier omega. The peak is dressed through endpoint-velocity nodes, and flights use step characteristics. **Paused, see below.**

## Validation checks

| check | result |
|---|---|
| A: zero-delay weights vs EHFfast | identical |
| A: cumulant mean/variance vs exact (quadratic b) | agree to 1e-4 (finite-difference step 1e-5; 1e-3 was too coarse) |
| A: near-ballistic delay vs analytic | agrees |
| A: Gaussian-cumulant vs exact gated G (quadratic b) | rate within 2-4.5 %; power 6-7 % low deep (xi with negative mean delay dropped) |
| A: delay deposit (log-binned FFT) vs direct Gaussian sum | 0.1 % |
| B: normalisation n = 1 vs EHF | K = 1.0002 (needed a sinh kappa grid, kfine 2e-5, nk 900) |
| B: QMC n = 2 vs deterministic quadrature | 1e-5 |
| B: QMC n = 3 convergence | a few % |
| B: power fractions n = 1/2/3 vs MC tallies, PS 5 at 300/1000/1700 um | B 0.993/0.006/0.000, 0.956/0.040/0.004, 0.875/0.106/0.019; MC 0.992/0.008/0.000, 0.938/0.056/0.005, 0.805/0.159/0.030 (+0.005 for >= 4) |
| B: series convergence in blood | not convergent: G3/G1 about G2/G1, 1.2-1.6 deep |
| C: n = 1 vs EHF | 1.05-1.09 (after band-limit window and Lper 12000 with damping) |
| C: n = 2 vs B | fails: slab/B 3.9/10.3/11.7 at nphi 16, 0.61/1.57/2.37 at nphi 96 (Z_g 500/1000/1700 um); not converging in nphi |

## Forward comparison (`models_forward_mcG12.png/.md`)

Rate 1/e of |g|, model / gated MC:

| medium | Z_g (um) | EHF | A | B |
|---|---|---|---|---|
| PS 5 | 1000 / 1600 / 1900 | 1.03 / 1.18 / 1.63 | 0.99 / 0.98 / 1.11 | 1.01 / 1.00 / 1.11 |
| PS 10 | 700 / 1000 / 1300 / 1900 | 1.07 / 1.06 / 0.90 / 2.17 | 1.13 / 1.20 / 1.11 / 1.10 | 1.13 / 1.20 / 1.09 / 1.07 |
| blood | 1000 / 1600 / 1900 | 1.37 / 1.21 / 2.72 | 1.49 / 1.50 / 1.41 | 1.38 / 1.24 / 1.31 |

Signal G(Z_g, 0), with one scale for all models (MC / EHF over 100-200 um), model / MC:

| medium | Z_g (um) | EHF | A | B |
|---|---|---|---|---|
| PS 5 | 1000 / 1900 | 1.12 / 1.00 | 0.96 / 0.86 | 0.97 / 0.91 |
| PS 10 | 1000 / 1900 | 0.89 / 0.51 | 0.81 / 0.59 | 0.85 / 0.60 |
| blood | 1000 / 1900 | 0.38 / 0.13 | 0.44 / 0.22 | 0.67 / 0.31 |

Reading of the forward runs:

- **Far wall.** The path delay (A) removes the EHF rate excess there, which comes from the fixed turnaround depth. For
  PS 5 the 1.5-2 mm rate goes from 1.2-1.6 to 1.0-1.1. B adds little over A in PS.
- **Mid-channel, PS 10 and blood.** A and B raise the rate above the EHF and above the MC (by 1.1-1.5). This also
  happens with the exact quadratic delay, so it is model-A physics and not the cumulant approximation.
- **Signal deficit.** Neither A nor B recovers the signal in PS 10 and blood. In blood, B reaches 0.67 of the MC at 1 mm
  and 0.31 at 1.9 mm. Both lack the weight of large-angle multiple scattering: B under-weights multi-wide paths by
  about 30 % in PS 5 at 1.7 mm, and its series diverges in blood.

## Inversions (`model_fits.png/.md`)

Method (`iterate_model.py`):

- Start from the plain-EHF global fit (`invert_global.py`). At the current estimate, compute the additive correction
  D = |g_model| - |g_EHF| on gate depths every 100 um.
- Fit the data |g| - D with the plain EHF, then repeat with the new estimate. Two iterations were run per model and medium.
- The true profile is used only for scoring.

| medium | model | 0-0.5 | 0.5-1 | 1-1.5 | 1.5-2 mm | chi2/n fit | chi2/n true |
|---|---|---|---|---|---|---|---|
| blood | plain EHF | -3.4 (4.9) | -18.0 (17.4) | -13.3 (13.9) | +29.0 (37.7) | 26.4 | 228 |
| blood | A | -2.6 (4.7) | -21.5 (20.3) | -23.9 (25.6) | +7.7 (25.8) | 46.0 | 429 |
| blood | B | -2.7 (4.7) | -17.6 (17.0) | -33.3 (35.9) | +21.7 (31.7) | 23.2 | 264 |
| PS 5 | plain EHF | -9.4 (9.1) | -12.1 (12.0) | -6.1 (7.5) | +49.2 (57.8) | 23.9 | 68.2 |
| PS 5 | EHF + lobe | -4.4 (4.2) | -4.7 (4.7) | -5.0 (5.5) | +8.5 (14.3) | 12.5 | 68.5 |
| PS 5 | A | -9.0 (8.7) | -10.7 (10.6) | -8.0 (9.2) | +55.9 (62.0) | 22.2 | 44.1 |
| PS 5 | B | -8.8 (8.5) | -10.7 (10.6) | -8.6 (9.4) | +56.6 (63.2) | 22.1 | 38.4 |
| PS 10 (fit to 1.3 mm) | plain EHF | -6.2 (6.1) | -10.3 (10.0) | -7.1 (7.1) | - | 2.51 | 13.7 |
| PS 10 | EHF + lobe | -1.8 (2.2) | -7.8 (7.4) | -4.3 (4.7) | - | 2.96 | 12.1 |
| PS 10 | A | -5.4 (5.2) | -11.8 (11.3) | -12.4 (11.9) | - | 2.28 | 24.5 |
| PS 10 | B | -5.2 (5.1) | -11.8 (11.4) | -11.6 (11.3) | - | 2.04 | 23.5 |

The EHF + lobe rows are the existing `iterate_lobe.py` fits (`results_mcG12/fits`, GXL1), shown for comparison.

**Conclusion.** Neither A nor B improves the retrieval. In PS the EHF + backscatter lobe remains the best model.

- **PS 5.** A and B lower chi2/n of the true profile (68 -> 44 / 38), so they describe the data at the true profile
  better. The retrieved profile is not better, though, because the far-wall band is not converged.
- **PS 10 and blood.** The mid-channel rate excess of A and B shows up as a larger under-estimate at 1-1.5 mm.
- **What is missing.** The large-angle physics behind the signal deficit is absent from both.

## Caveats

- **PS 5 iteration does not converge at the far wall.** The 1.5-2 mm median goes -12 % (it1) -> +56 % (it2). The fixed-D
  iteration oscillates there; a damped update or more iterations were not tried.
- **Ratio correction.** The first attempt used a ratio correction |g_model|/|g_EHF|, as in `iterate_lobe.py`. It hit the clip
  value 10 in blood and was replaced by the additive form. The one finished ratio fit is kept as
  `results_modelfits/invg_ps10_..._GXA1_..._z1300_ratio.npz`, with logs in `results_modelfits/logs/ratio_attempt`; it is not used.
- **A approximations.** The delay distribution per xi is Gaussian. Against the exact quadratic case this costs 2-4.5 % in rate
  and 6-7 % in deep power.
- **B truncation.** B stops at n = 3 wide events. That is adequate in PS 5 to about 1 mm, but deep it misses about 30 % of the
  multi-wide weight, and in blood the series does not converge.
- **C paused (Gijs, 26 Nov).** Order n = 2 depends on the azimuth count (ray effects). The CTE kernel couples kappa to
  s_perp through e^{-i kappa . s_perp l}, and with kappa l ~ 200 a discrete azimuth set does not reproduce the J0
  cancellation. Each azimuth acts as a spoke that carries spurious power. Options not pursued: a P_N (spherical-harmonics) solver in
  azimuth, or a QMC path integral to all orders.
- `models_forward_Aonly.*` and `model_fits_interim.*` are intermediate versions, before B was finished and before the
  second iterations; superseded by the files above.
- The corrected data files (`results_mcG12_A`, `results_mcG12_B`, 26 MB each) are reproducible with `iterate_model.py`
  and are not committed.

## Reproduce

```
python run_model_a.py --jobs 3            # -> results_modelA
python run_model_b.py                     # -> results_modelB
python plot_models_fwd.py --ref results_mcG12 --suffix _zg6000_cap15 --out results_models/models_forward_mcG12
python iterate_model.py A blood results_mcG12/fits/invg_blood_zg6000_cap15_GX_real_results_mcG12_0.49_z2000.npz 2 --src results_mcG12 --tag blood_zg6000_cap15
   (likewise B, ps5 to 2000 um, ps10 with --zfit 1300)
python plot_model_fits.py --it 2
```
