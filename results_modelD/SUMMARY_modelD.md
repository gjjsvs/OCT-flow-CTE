# Model D: path-length-resolved correlation diffusion (Claude, 1 Dec 2026)

Asked by Gijs: a model with less stochastic noise for the deep gates, as the deep part of a hybrid with A/B/C. Model D
is deterministic (no chains), so it has no chain noise. Code `model_d.py` (class `CorrDiff`), checks
`test_model_d.py` (log `test_model_d.log`), comparison `compare_model_d.py` (`compare_d.png`, `compare_d.md`),
diagnostics in `checks/`.

## Model

- Transport: diffusion in path length s, D = 1 / (3 mu_s'), mu_s' = mu_s (1 - g) = 1.40/mm for blood (l* = 714 um),
  extrapolated boundaries (index-matched, z_b = 2 D = 480 um) at the top and, with the matched backdrop, at the
  channel bottom; with the static backdrop the medium continues at rest. Source and detection on the beam axis
  (transverse factor 1 / (4 pi D sigma), sigma = diffusive path length, clamped at l*); first and last reduced
  scattering at depth z with density mu_s' exp(-mu_s' z), reached straight along the axis. G(Z_g, tau) = R(s = 2 Z_g).
  Solved by eigenvectors of the tridiagonal operator in z (10 um) and an FFT over the path offsets; 2 min for
  three cases and 27 lags on the CPU.
- Decorrelation: the Doppler phase of a path, K0 tau Sum (s_out - s_in)_x v, summed by parts is
  -K0 tau Int s_x s_z v'(z) ds (in and out directions along z), so only the shear v' = dv/dz enters. For a diffuse
  direction process s_x s_z has variance 1/15 and correlation exp(-|s - s'| / l2), l2 = 1 / (mu_s (1 - g2)) = 366 um
  (g2 = 0.922 for the blood GK). With a Gaussian phase this is an absorption mu_dec(z, tau) = K0^2 tau^2 l2 v'(z)^2 / 15
  per unit path: the shear-flow result of diffusing-wave spectroscopy (Wu et al., JOSA B 7, 15 (1990),
  doi:10.1364/JOSAB.7.000015) with the local shear rate and the real phase function; the correlation diffusion
  equation of Boas & Yodh (JOSA A 14, 192 (1997)) with this term. Beam transit at the ends is neglected (about 1 % at
  deep gates). No fitted parameter.

## Checks (`test_model_d.py`)

1. Numerics: R(s) at tau = 0 in a semi-infinite medium against the image solution with the same source and clamp:
   ratio 1.006 / 1.001 / 1.0002 / 1.00003 / 1.00001 at s = 2 / 4 / 6 / 8 / 12 mm.
2. Decorrelation coefficient: Monte Carlo of the bulk Doppler phase -a Sum_legs s_x s_z l of walkers with the blood
   phase function in uniform shear (40 000 walkers, 30 mm): <phi^2> per um = 1.010 times 2 a^2 l2 / 15.
   Two errors in my first versions of this test, both fixed: the walkers' random end directions added the end term
   [s_x z] (about 4 times the bulk term; in OCT it is zero because s_in and s_out are along z), and recording when the
   slowest walker passed each mark biased the slope by about +7 %.

## Against the gated MC at the true profile (`compare_d.md`)

Rate (1/e point of |g|), model / MC, geometric band means:

| case | model | 1-1.5 mm | 1.5-2 mm | 2-2.5 mm | 2.5-3 mm | 3-4 mm | 4-5 mm | 5-6 mm |
|---|---|---|---|---|---|---|---|---|
| matched | D | 0.50 | 0.69 | 0.89 | 1.00 | 1.12 | 1.21 | 1.27 |
| matched | C (theta_c 20, 2^26) | 0.99 | 1.02 | 1.07 | 1.07 | 1.08 | 1.12 | 1.00 |
| static | D | 0.50 | 0.68 | 0.84 | 0.91 | 0.97 | 1.02 | 1.05 |
| static | C (to 3 mm) | 1.00 | 1.03 | 1.09 | 1.11 | - | - | - |
| skew 0.8 | D | 0.65 | 0.80 | 0.95 | 1.05 | 1.15 | 1.23 | 1.30 |
| skew 0.8 | C (to 3 mm) | 0.99 | 1.06 | 1.09 | 1.08 | - | - | - |

Signal G(Z_g, 0), model D times one factor (fitted at 3-4 mm, matched) / MC P0: matched 1.13 / 1.27 / 1.11 / 1.02 /
1.00 / 0.99 / 1.00; static 1.13 / 1.30 / 1.28 / 1.23 / 1.18 / 1.14 / 1.13 (same bands). So model D gets the depth
dependence of the matched signal from 2.5 mm on, but overestimates the extra signal from the static medium by 13-28 %.

Reading:
- Below 2 mm model D is not usable (rate 0.5-0.7 of the MC): paths of 3-6 l*, and the in/out legs, which carry the
  decorrelation of short paths, are straight and phase-free in model D. Model C is right there.
- With the static backdrop (the realistic case: tissue behind the vessel) model D's rate is within 3-5 % of the MC (but see the update at the end: a cancellation of errors)
  from 3 mm on, without any fitted parameter, and 9-16 % low at 2-3 mm.
- With the matched backdrop (and the skewed profile, also matched) model D decorrelates too fast at deep gates, by 12-27
  % (3-6 mm), growing with depth. In the MC the rate grows 1.22 times from 3 to 6 mm, model D 1.41 times (the
  sqrt(s) law of paths confined to the shear layer).

## Why model D is too fast in the matched slab: two hypotheses ruled out, cause open

- Direction distribution (`checks/slab_angles.py`, 400 000 walkers, blood GK): photons trapped in the 2 mm slab have
  15 <(s_x s_z)^2> = 0.97-0.98 at 4-12 mm path (semi-infinite: 0.99-1.00). A 3 % shortfall cannot explain a 12-27 %
  rate excess (+25-60 % in the exponent).
- Depth distribution (`checks/slab_mode.py`, 10^6 walkers): the depth profile of trapped photons at 6 and 9 mm path
  equals model D's slowest slab mode within a few % (wall / centre 0.45 against 0.51), and the shear exposure
  <v'^2> weighted by phi^2 agrees within 1.0-1.4 %. The decay rate of trapped photons agrees within 4 %.
- The MC's junction cap (15 deg) removes 7-12 % of the weight at deep gates, about equally with both backdrops
  (`checks/caplost.py`), so it is an unlikely cause of a difference that appears only with the matched backdrop.
- Not yet tested: the narrow-beam detection (paths that return to the axis in the normal direction) in a thin slab,
  the Gaussian-phase and local-shear approximations for paths that cross the channel many times. A slab MC with
  Poiseuille flow and broad detection (all photons leaving the top) would separate transport from detection.

## Consequence for the hybrid

The far half of the channel is seen by gates of about 1.5-3 mm, where model D alone is 9-50 % low; a depth split
(A/B/C to 1 mm, D below) does not work there. A hybrid in path space (model C chains for the first wide events, a
model-D remainder; Wang & Jacques, JOSA A 10, 1746 (1993), for reflectance) remains the candidate, but the matched-slab
excess has to be understood first, because the remainder would sit in the same 2 mm shear layer.

## Update (1 Dec 2026, evening): the static agreement is a cancellation of errors; model D as built is not reliable

1. Simple slab MC with broad detection (`checks/slab_doppler_mc.py`, 10^6 photons, no beam, no gate estimator, no cap;
   bulk Doppler phase as in OCT, `slab_doppler_mc.log`): model D for the same detection is too fast in the matched
   slab as against the gated MC (rate D / MC 1.10 / 1.16 / 1.23 at path 7.9 / 9.9 / 11.9 mm, static 1.01 / 1.03 /
   1.03). So the excess is in model D, not in the narrow-beam detection or the gated estimator. The phase is Gaussian
   (kurtosis 2.7-3.0), and model D overestimates the phase variance <Omega^2> itself: 1.29 / 1.40 / 1.57 (matched),
   1.10 / 1.16 / 1.08 (static).
2. Where (`checks/slab_phase_by_depth.py`, `slab_phase_by_depth_<backdrop>.log`, detected photons with path 8-12 mm):
   Var(Omega) = Sum over 100 um depth bins of Cov(Omega, Omega_bin), exactly. Model D's local formula
   2 K0^2 l2 v'^2 / 15 times the MC's own path length per bin, divided by the MC's covariance: 2.4-2.6 in the bin at the
   top wall, 1.2-1.3 at 600-700 um, 1.4-1.9 at 1.3-1.4 mm, 2.2 (static) and 4.7 (matched) in the bin at the bottom
   wall; in total 1.82 (matched) and 1.61 (static). The local shear formula overestimates the phase accumulation of
   detected photons throughout the channel, most at the walls, with both backdrops. It was exact for free walkers in
   uniform shear (check 2 above, 1.010): the conditioning on detection (in at the top, out at the top after path s)
   is what it misses. The wall hypothesis of the previous version (absorbing wall only) is therefore not the whole
   story: the effect is present at a non-absorbing wall too.
3. Consequence: in the static case model D's total <Omega^2> is only 1.08-1.16 times the MC's although its local
   formula is 1.6 times too large, so model D must put correspondingly less of the detected path into the channel
   than the MC. The 3-5 % rate agreement with the static gated MC from 3 mm (table above) is a cancellation of two
   errors of 30-60 %, not a validation. Model D as built should not be used as the deep remainder. A remainder would
   need the phase accumulation of detected paths at transport level (for example from conditioned walks), which is
   not a diffusion-equation term.
