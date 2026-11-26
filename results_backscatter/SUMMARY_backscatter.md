# EHF with angle-dependent backscatter (Claude, 26 Nov 2026)

Code: `ehf_backscatter.py` (model), `test_backscatter_forward.py` (forward test), `iterate_lobe.py` (inversion).

## Model
The EHF treats the probed layer as a delta-correlated reflector: every pair of incoming and outgoing directions is
backscattered with p(180 deg). A point scatterer with amplitude f(delta), delta = k (s_in,perp + s_out,perp), gives
i_j = Int d2y F(y) U_in(p_j + y) U_LO(p_j + y) (F = Fourier transform of f). Summing over independent scatterers:

    G(tau) = Int d2Delta P(Delta) J(x_d + Delta; tau),   P = 2D Fourier transform of p(pi - psi)/p(pi),

with J the existing EHF integral, the separation at the backscattering plane x_d = -v(Z) tau replaced by the 2D
separation x_d + Delta (in u = k s/Z, the lever term s z_l/Z and the centre of the xi grids). Flat lobe: P = delta,
the original EHF. Physically, G is the average of p(pi - psi)/p(pi) over the deviation from exact backscatter of the
light that reaches and leaves the layer.

4 um PS (Mie): the lobe is 1 at 180 deg, 0.70 at 5 deg off, 1.04 at 15, 0.37 at 20 deg; the radial kernel P(|Delta|)
oscillates (its running integral swings +-0.35 before settling at 0.245), so it needs Gauss-Legendre panels of 1 um
up to 16 um (2-4 angles, 3-4 nodes per panel: 100-260 evaluations of J, ~100x the plain EHF). Cheaper descriptions
failed: a signed multi-Gaussian fit of the lobe was ill-conditioned (power ratio > 1), a two-term fit (flat + glory
peak) over-corrected by 6-14 %, and sinh-spaced grids undersampled the oscillations (kernel integral 0.20 or 0.59
instead of 0.245). Blood (GK, alpha 0.49): lobe flat within 1 % up to 10 deg, no correction needed.

## Forward test: decorrelation rate, gated MC / EHF (forward_test.log)
| case | Z (um) | MC/EHF | MC/(EHF + lobe) |
|---|---|---|---|
| PS 1/mm | 200, 500, 1000, 1500 | 0.964, 0.954, 0.993, 0.945 | 1.002, 1.000, 1.009, 1.003 |
| PS 5/mm | 200, 500, 700, 1000 | 0.755, 0.930, 0.938, 0.969 | 1.008, 1.025, 1.049, 1.009 |
| PS 5/mm | 1300, 1600 | 1.038, 0.843 | 1.030, 0.820 |
| PS 10/mm | 100, 200, 500 | 0.762, 0.920, 0.956 | 0.987, 0.998, 0.973 |
| PS 10/mm | 700, 1000, 1300 | 0.941, 0.953, 1.096 | 0.910, 0.924, 1.084 |
Signal power with the lobe: 0.90 (PS 1/mm) to 0.69 (PS 5-10/mm deep) of the plain EHF.
Where the gate has not yet moved light in depth the lobe removes the discrepancy; deeper (PS 10/mm beyond 0.5 mm,
PS 5/mm beyond 1.3 mm) the remaining error is the gate and is not touched by the lobe.

## Inversion (global fit, iterated correction, one iteration)
C(Z, tau) = |g_lobe|/|g_EHF| computed with the plain-EHF velocity estimate (not the true profile), on planes every
100 um; data divided by C and refitted with the plain EHF. C depends little on the profile: at 350, 750 um C(tau)
from the true profile, the plain estimate and the iteration-1 estimate agree within 1 %; at 1250 um within 1 % except
the longest delays (1.19 vs 1.11 vs 1.20). A second iteration would change little.

Error in % of v_max, median (rms) per band:
| case | method | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm |
|---|---|---|---|---|---|
| PS 1/mm | EHF | -2.7 (3.0) | -4.9 (4.7) | -5.2 (5.1) | -2.5 (3.2) |
| PS 1/mm | EHF + lobe | -0.0 (0.1) | +0.1 (0.3) | +1.9 (1.9) | +3.1 (3.7) |
| PS 5/mm | EHF | -10.2 (9.9) | -12.8 (12.7) | -8.0 (8.5) | +41.4 (43.7) |
| PS 5/mm | EHF + lobe | -4.5 (4.4) | -4.7 (4.8) | -5.7 (6.4) | +7.6 (14.6) |
| PS 5/mm | EHF on MC with p = p(180) | -3.9 (4.0) | -5.5 (5.5) | -2.6 (3.0) | +9.0 (15.0) |
| PS 10/mm (to 1.3 mm) | EHF | -6.2 (6.1) | -10.1 (9.9) | -6.9 (6.9) | - |
| PS 10/mm (to 1.3 mm) | EHF + lobe | -1.7 (2.2) | -7.6 (7.2) | -4.1 (4.5) | - |
The lobe-corrected EHF on the real data does as well as the plain EHF on MC data without the angular dependence
(PS 5/mm): the backscatter part of the bias is removed. What remains (about -5 % at PS 5/mm, -4 to -8 % at PS 10/mm,
and the deep errors) is the coherence gate: oblique paths with excess length assigned too deep.

## Next
- Path-length (gate) correction of the small-angle model (model A) for the remaining -5 %.
- A faster lobe quadrature if the lobe EHF is to be used directly inside the fit (the iterated correction works).
