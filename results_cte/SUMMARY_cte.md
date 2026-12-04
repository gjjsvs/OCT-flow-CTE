# Correlation transfer without chains, first step: laterally integrated slab (3 Dec 2026, CPU)

Models doc section 12b. Code: `cte_slab.py` (solver), `test_cte_slab.py`, `test_cte_adjoint.py` (checks),
`cte_slab_mc.py` (reference MC), `compare_cte_slab.py` (solve and report). Full tables: `compare_slab.md`; figure:
`compare_slab.png`.

## What it is

A deterministic solution of the correlation transfer equation for the moments of the path Doppler frequency Omega of
the detected light, resolved in path length l, for a slab with flow v(z) along x. The Doppler phase is moved from the
scattering event to the flight (rate -K0 s_x s_z v'(z) per unit path, only the shear enters), the lag is expanded, and
each order is a plane-parallel transport problem in depth and polar angle: six solves per Laplace variable give
G0(l), <Omega^2>(l) and <Omega^4>(l). Discrete ordinates (N per hemisphere), delta-M truncation of the forward peak,
exact eigenmodes in depth, path length by Fourier-series inversion of the Laplace transform. No chains, no split
angle, no diffusion approximation.

It is laterally integrated: a plane wave enters straight down and all light leaving through the top is detected
(transverse wavenumber 0). There is no 30 um beam, no confocal selection and no transit-time term yet, so these
numbers are not comparable with the gated MC. The reference is the broad-detection slab MC that tested model D.

## Checks (logs: test_cte_slab.log, test_cte_adjoint.log)

| check | result |
|---|---|
| P_m W Y_l = g_l Y_l | 1e-12 to 1e-15 |
| Sum w a (1 - P_1 W)^-1 a against (4/15) / (1 - g_2) | ratio 1.00000000 |
| path-length inversion on analytic pairs (650 points) | ratio 1.00000000 |
| isotropic, semi-infinite: reflectance against 1 - sqrt(1 - w) H(1), albedo 0.5 to 0.999 | 1e-12 |
| conservation without absorption (p = 1e-9 /um) | 0.9999993 to 0.9999996 |
| G0 from last collisions against the flux at the top | 1.0e-5 (blood run: 7.5e-7 at 1-12 mm) |
| exactly two collisions against direct quadrature (N 128, step 0.5 um) | G0 2.5e-6 to 3.6e-6, M2 2e-7, M4 4e-7; fourth order in the step |
| all orders against a small MC (1e6 photons, slab 300 um, HG 0.8), solver / MC | G0 0.9983 +- 0.0011 / 0.9989 +- 0.0012 (matched / static); M2 and M4 within 1.9 standard errors (0.14-0.63 %) |
| depth density: Int C_late dz, Int C_early dz against M2 | 1e-7 to 6e-5, falls with the step |
| kernel in a profile basis: c^T K c against M2, three profiles, one K | 1e-6 to 1e-5 |

## Blood slab against the MC

Blood (GK alpha 0.49, g 0.960, g_2 0.9220), mu_s 35/mm, Poiseuille channel 2 mm, 5 mm/s, backdrop matched (light
lost below the channel) or static (same medium at rest, semi-infinite). MC: 12 million photons per backdrop (6 seeds
of 2 million). CTE: N = 96, grid 2.5 um refined to 0.1 um at the walls (812 cells), 866 points on the Bromwich line
(T = 32 mm, smoothing 40 um rms). Path lengths 1-12 mm, 28 bins of 400 um; x: exit leg without phase (the MC's
tally in results_modelD), i: exit leg with phase.

| CTE / MC - 1, weighted mean (chi2 per bin) | matched | static |
|---|---|---|
| G0 (detected light per unit path) | +0.057 +- 0.041 % (0.97) | +0.021 +- 0.040 % (1.38) |
| <Omega^2> x | -0.081 +- 0.055 % (1.91) | -0.003 +- 0.053 % (0.77) |
| <Omega^2> i | -0.067 +- 0.054 % (1.89) | -0.004 +- 0.052 % (0.76) |
| <Omega^2> x in the MC's 100 um bins: chi2 for 110 bins | 142.4 | 109.7 |
| 1/e rate, Pade shape with the CTE's kurtosis / MC: mean (range) | 0.9970 (0.9907-1.0092) | 0.9983 (0.9933-1.0042) |
| 1/e rate, Gaussian shape / MC: mean | 0.9845 | 0.9871 |

- Kurtosis of Omega: CTE and MC agree within 0.04 at every path length from 0.4 mm, which is the MC's own error at the
  long paths (for example 2.747 against 2.745 at
  1.2-1.6 mm, 2.680 against 2.672 at 2.8-3.2 mm, 3.028 against 3.010 at 11.6-12 mm, matched).
- Model D for the same quantity: <Omega^2> 1.29 / 1.40 / 1.57 times too large at 7.9 / 9.9 / 11.9 mm (matched), and
  0.61 at 2.9 mm (results_modelD/checks/slab_doppler_mc.log).

Depth density of the phase variance, Cov(Omega, part of Omega picked up in a depth band), in % of the MC's <Omega^2>
of the path window:

| path window (mm) | backdrop | CTE - MC, total | largest band difference (250 um bands) | model D's local term - MC, total |
|---|---|---|---|---|
| 1-2 | matched / static | -0.23 +- 0.12 / -0.16 +- 0.12 | 0.13 / 0.10 | +139 / +139 |
| 2-4 | matched / static | +0.06 +- 0.10 / +0.02 +- 0.10 | 0.03 / 0.02 | +75 / +74 |
| 4-6 | matched / static | -0.27 +- 0.13 / -0.08 +- 0.13 | 0.14 / 0.04 | +65 / +65 |
| 6-8 | matched / static | -0.09 +- 0.17 / -0.04 +- 0.16 | 0.06 / 0.08 | +73 / +66 |
| 8-12 | matched / static | +0.02 +- 0.18 / +0.20 +- 0.15 | 0.02 / 0.07 | +83 / +64 |

Where the variance is picked up (MC, paths of 8-12 mm, share per 250 um band from the top wall): matched 29.8 / 32.6 /
16.0 / 2.7 / 0.9 / 5.8 / 8.5 / 3.8 %; static 23.7 / 25.0 / 12.0 / 2.0 / 1.1 / 7.2 / 14.0 / 14.9 %. The near half of the
channel carries 81 % (matched) and 63 % (static). Model D's local term is too large everywhere and most of all in
the first 250 um (+36 and +27 % of the total for paths of 8-12 mm) and at the far wall (three times too large with
the matched backdrop).

## Convergence and cost

- Ordinates (checks/blood_probe.py, .log): at five values of the Laplace variable, N 64 -> 128 changes M2 (x) by 4e-4 and N 96 -> 128 by 3e-5
  (low frequencies) to 4e-4 (highest tested); G0 and M2 (i) change by less than 1e-6 at low frequencies. The x
  detection is the more sensitive one because delta-M moves the last collision.
- Grid: 2.5 -> 1.25 um changes M2 by 6e-7 to 3e-5.
- A coarse run, N = 32 (delta-M fraction 8 %), grid 10 um, 174 points (smoothing 200 um): G0 +0.5 to +0.6 %, <Omega^2> x
  -1.3 to -1.4 %, i -0.8 to -0.9 %, rate (Pade) / MC 0.992-0.993 at 1-12 mm; below 1 mm its kurtosis is wrong (3.5
  against 2.9). Report: compare_slab_N32.md.
- Cost: N = 96, 812 cells: about 32 s per point on one core with the machine loaded, 7.6 core-hours per backdrop
  for 866 points. N = 32, 218 cells: 2 s per point, 6 min for 174 points on one core.

## Caveats

- Broad detection only. The path-length gate is in it (Z_g = l / 2 for the geometric path length l of the solver;
  an earlier version of this file said l / 2n, which was wrong); the selection of light returning to the
  single-mode beam and the transit-time decorrelation (which comes from the angular spread of the mode through the
  same shear term) are not. In lateral Fourier space the streaming term i k.s couples the azimuthal orders, and the
  first attempt (models doc section 9) failed there on ray effects with k l up to about 200. Exact azimuthal orders
  have no ray effects but need about as many orders. This is the open problem of the next step.
- The transfer equation is the ladder physics of the MC: independent scatterers, no reciprocal paths. Agreement with
  the MC says nothing about blood beyond what the MC says.
- The matched comparison has more scatter than the MC errors predict (chi2 142 for 110 bins of 100 um, 2.2 standard
  deviations high; 53.6 for 28 bins of 400 um starting at 0.8 mm, 34.4 for bins starting at 1.0 mm). The CTE curve
  is smooth (relative second differences below 1e-4 per 100 um beyond 8 mm) and the six seeds scatter as expected,
  so the outliers (10.9 mm: +5.0 +- 1.4 %; 4.3 mm) are in the MC; the mean deviation shows no trend with path
  length. The static comparison has chi2 109.7 for 110.
- Errors of the depth bands add the MC's 50 um bins in quadrature and neglect their correlations, so they are
  somewhat too small; the totals use the fourth moment and are right.
- With the static backdrop, G0 from the last collisions (the check G0x) neglects first collisions of the beam below
  the channel; G0 itself (flux at the top) and all moments are exact.
- `kernel_basis` (kernel of <Omega^2> in a basis of the profile) is checked on a small slab only; it has not been
  run on the blood slab or used in a fit.
- Two errors of mine on the way, neither in the solver: the first test MC launched photons exactly along z (9 % in
  G0), and the first depth integration was second order (0.05-0.4 %), now cubic.
- The 24 CPU processes of these runs slowed the GPU queue of the main checkout about six times for an hour (see
  CLAUDE.md, Environment). The solve stage now continues from a `.partial` file after each batch.

## Second step (4 Dec 2026, CPU): light in and out along the normal against the gated MC

Question: how much does the lateral selection by the 30 um beam change the Doppler statistics of a gate, and can a
factorised model (laterally integrated shear moments times a beam part) work? Answer: the selection changes
<Omega^2> by 10-36 % from 0.5 mm, in a way that depends on the flow profile within the channel. A factorised model
does not work there. Report: compare_gate.md / .png (`compare_cte_gate.py`); checks: test_cte_dir.log,
checks/dir_probe.log.

What was added
- `SlabCTE.moments(muo=, pdf=)`: detected light, <Omega^2> and <Omega^4> per unit direction cosine of the exit
  direction (last-collision integral into single directions; `rows_dir`, `detect_dir`, `detect_beam_dir`). With
  the plane wave in along the normal and exit along the normal (muo = 1) this is the transverse wavenumber 0 of the
  OCT geometry: direction of the mode and path-length gate, but all lateral positions.
- The truncated Legendre series of the blood phase function rings at single backward angles (series / exact at
  exact backscatter: -8.6 at N = 32, -0.55 at 64, 0.81 at 96, 0.98 at 128). Sums over the ordinates do not see
  this; emission into one direction does. For light travelling downwards before the last collision, and for the
  single scattering of the beam, the exact phase function (azimuthal mean, divided by 1 - f) is used; the delta-M
  peak has no weight there. Upward light keeps the series.
- `cte_slab_mc.py --cones` (tallies per exit cone), `--wlat` (Gaussian lateral weights exp(-rho^2 / w^2) on the
  distance rho of the last collision from the point of entry), `--profile` (skewexp, blunt3, skew<s>). Defaults
  leave all earlier tallies bit-identical.
- Gate relation: Z_g = l / 2 with the geometric path length l (as mc_gated.py).

Checks
- Identities (test_cte_dir.log): the ordinate sum of the direction-resolved detection reproduces the earlier
  detection to 2e-15; at the ordinates it equals mu f_0(0, -mu) to 3e-6 (cosine above 0.5; 4e-4 to 6e-4 at
  grazing ordinates); continuity at the normal.
- Small MC, HG 0.8 slab of 300 um, 4 million photons per backdrop: cones with direction cosine above 0, 0.9, 0.98:
  solver / MC within 2.0 standard errors for G0, <Omega^2>, <Omega^4> (largest: static, all directions,
  <Omega^2> +0.18 %, 2.0 standard errors).
- Blood slab, 6 million photons per backdrop (seeds 201-202), paths 0.8-12 mm, N = 96, grid 2.5 um: <Omega^2> of
  the CTE against the MC: cone 0.9 +0.18 +- 0.18 % (matched), +0.07 +- 0.17 % (static); cone 0.98 +0.72 +- 0.39 %,
  -0.23 +- 0.38 %; cone 0.995 +1.08 +- 0.79 %, -1.19 +- 0.75 %; all directions -0.13 +- 0.08 %, +0.10 +- 0.07 %.
- Other profiles (the factor F below rests on them): CTE at N = 64, grid 5 um against slab MCs with the same
  profile, paths 0.8-2 mm (gates 0.4-1 mm): skewexp all directions +0.01 +- 0.14 %, cone 0.9 +0.17 +- 0.37 %;
  blunt3 +0.07 +- 0.17 %, -0.12 +- 0.43 %. One bin group is high in chi2 (skewexp, 2-4 mm, all directions:
  -0.25 +- 0.13 %, chi2 2.6 per bin).
- Convergence for exit along the normal (checks/dir_probe.log, points on the Bromwich line to k = 200): M2d, M4d
  change by 1e-6 from N = 48 to 64 (3e-3 at k = 200); G0d by 3e-4 to 2.7e-2 from 64 to 96, 1.5e-5 to 1.2e-3 from
  96 to 128. In path length the slow part sits at short paths: <Omega^2> per gate at N = 64, grid 5 um against
  N = 96, grid 2.5 um agrees to 2e-7 from 0.3 mm and to 3e-4 in the mean over 0.1-0.5 mm.
- Cost: N = 96, grid 2.5 um, 22 exit directions: about 10 s per point, 2.4 core-hours per backdrop; N = 64,
  grid 5 um: 2.5 s per point, 40 min on one core.

Results (Poiseuille 2 mm, 5 mm/s; gated MC: results_mcG12 and results_mcG12_cases, 1e7 photons; <Omega^2> of the
gated MC from the first lags of g(tau), 1 - g < 0.08)
- Exit along the normal against all exit directions (CTE): <Omega^2> 0.63 at 0.5 mm path, 0.70-0.71 at 1-4 mm,
  rising to 0.84 (matched) and 0.87 (static) at 12 mm. Kurtosis 2.91-3.18 (all directions: 2.6-3.0).
- <Omega^2>, CTE normal / gated MC, matched: 2.59 at Z_g = 100 um, 2.10 at 200, 1.45 at 300, 0.884 at 500, 0.746
  at 700, 0.735 at 1000, 0.791 at 1300, 0.838 at 1600, 0.867 at 1900, 0.846 at 2500, 0.860 at 3000, 0.890 at 4000,
  0.916 at 5000, 0.911 at 5900. Band means 0.1-0.5 / 0.5-1 / 1-2 / 2-4 / 4-6 mm: 1.80, 0.774, 0.808, 0.862, 0.905;
  static: 1.81, 0.774, 0.808, 0.842, 0.886. So the beam-selected light has 9-36 % more phase variance than the
  laterally integrated light of the same direction and path length from 0.5 mm, and much less at gates shallower
  than 0.4 mm.
- All exit directions / gated MC: 1.09, 1.15, 1.15, 1.11 in the bands from 0.5 mm (matched). This is closer, but
  by cancellation of the exit-direction effect (0.70) against the lateral effect (1.2-1.4).
- 1/e rate from the CTE normal moments (Pade) / gated MC: 0.877, 0.895, 0.928, 0.951 in the bands from 0.5 mm;
  1.49 in 0.1-0.5 mm. Kurtosis CTE normal - MC: +0.06 to +0.12 beyond 0.5 mm.
- Model C's part with two or more wide events (share of the gate's signal 0.90 at 0.5 mm, 0.975 at 0.7 mm, 0.996
  at 1 mm), <Omega^2> from the pooled kernel moments / gated MC: 1.02, 0.98, 1.03, 1.01 at 0.5-1.3 mm, 1.06-1.16
  at 1.6-3 mm (static, one library: 0.94-1.26). Model C has the beam, and agrees where its chain noise allows.
- Attribution, slab MC with lateral weights (30 million photons, matched): <Omega^2> with the weight relative to
  without, all exit directions, at w = 960 / 480 / 240 / 120 / 60 / 30 um: Z_g = 1 mm: 1.171, 1.326, 1.387, 1.408,
  1.411 +- 0.024, 1.38 +- 0.05, against gated MC / CTE normal = 1.355; 1.5 mm: 1.162, 1.224, 1.253, 1.279, 1.27
  +- 0.03, 1.25 +- 0.07, against 1.215; 2 mm: 1.121, 1.147, 1.155, 1.152, 1.17 +- 0.05, 1.19 +- 0.09, against
  1.156; 3 mm: 1.109, 1.128, 1.148, 1.175 +- 0.035, .., against 1.166. The lateral weight alone reproduces the
  difference between the gated MC and the laterally integrated CTE to 0-4 % from 1 mm.
- The lateral selection saturates: from Z_g = 0.5 mm the weighted <Omega^2> stops changing at w of about 120-240 um
  (0.5 mm: 1.365, 1.409, 1.418, 1.431 at 240, 120, 60, 30 um). The 30 um radius of the beam does not matter
  there; what matters is that the light returns to within about 100 um of the axis. At 0.3 mm it does not
  saturate (cone 0.9: 1.035, 0.983, 0.902, 0.846 at 240..30 um).
- The first lateral moment does not describe it: at w = 960 um the weight has made 40-45 % of the full change at
  1 mm and 80 % at 2 mm, and the change per 1/w^2 falls by a factor 2 already from 960 to 480 um (1 mm: +0.17,
  then +0.33 where linear growth in 1/w^2 would give +0.68).
- Is the factor F(Z_g) = gated MC / CTE normal the same for other flow profiles (each with its own CTE solve)?
  No. F relative to Poiseuille, band means 0.1-0.5 / 0.5-1 / 1-2 / 2-4 / 4-6 mm:
  blunt3 (matched) 0.950, 0.870, 0.915, 0.975, 0.996; (static) 0.950, 0.869, 0.914, 0.994, 1.005;
  skew0.8 (matched) 0.950, 0.844, 0.902, 1.018, 1.006;
  skewexp (matched) 0.797, 0.602, 0.872, 1.017, 1.004; (static) 0.798, 0.601, 0.870, 0.998, 0.982;
  Poiseuille in a 1 mm channel at 10 mm/s (matched) 0.923, 0.723, 1.128, 1.025, 0.986.
  Within the channel the factor differs by 9-40 %; for gates below the channel (2-6 mm) it is the same to 2.5 %.
  The beam selection therefore changes the depth weighting of the shear, not only its size.

Caveats of the second step
- The lateral weight in the slab MC was scanned with all exit directions and the cone 0.9, not along the normal
  (too few photons). At 0.5 mm the two differ (1.43 and 1.33 at w = 30 um, gated MC / CTE normal 1.14), so there
  the direction and the lateral position do not separate; from 1 mm they agree within the errors, apart from
  the cone at 2 mm, which falls with w (1.13, 1.07, 1.01, 0.86 +- 0.11 at 240..30 um; the points share their
  photons, 77 effective at 30 um; taken as a fluctuation, not confirmed).
- The lateral weight uses the last collision's position, the gated MC the overlap with the Gaussian mode at the
  focus depth; the two agree only in so far as the result does not depend on w, which holds from 0.5 mm.
- Below 0.5 mm the gate's signal is mostly light with fewer than two wide events (65 % at 100 um, 32 % at 300 um
  in model C); the comparison there says only that the laterally integrated light is a different population.
- The transit-time term (2 v^2 / w0^2 = 5.6e4 rad^2/s^2 at 5 mm/s) is in the gated MC and not in the CTE; it is
  below 0.2 % of <Omega^2> from 0.5 mm.
- <Omega^2> of the gated MC comes from a two-term fit of the first lags; the same fit is used for every profile.
- The gated MC runs of skewexp, blunt3 (both backdrops) and the 1 mm channel are read from the main checkout
  (they were made after this branch left master).
- test_cte_slab.log as committed with the first step was stale: it came from just before the last change of that
  step, and its last-collision checks differ from the committed solver's in the sixth digit (1.2e-5 where the
  solver gives 1.0e-5; two-collision G0 4e-6 to 6e-6 where it gives 2.5e-6 to 3.6e-6). Found when rerunning the
  test as a regression check of this step; the committed solver and the present one give the same log (apart from
  round-off at 1e-13), which now replaces the stale one, and the two table rows above are corrected.
- Eight of my CPU processes ran for a few minutes at one point (four MC runs ending while four solves started),
  above the six of CLAUDE.md; another session's job held the GPU memory then, at 1 % utilisation. All were at Idle
  priority; the later runs were queued at six at most.

## Next

1. The lateral selection has to be in the transport solution: the full problem in the transverse wavenumber with
   coupled azimuthal orders (route 3 of the models doc). The scan above relaxes it: the result does not depend on
   w below about 120 um from 0.5 mm, so the beam can be replaced by a lateral weight of 100-120 um. By my estimate
   (wavenumbers up to about 3 / w) that needs k below about 0.03 /um (k / mu_s below 1) instead of 0.1 /um for the
   30 um beam; not tested.
2. Lateral moments (route 2) are not enough: the dependence on w is far from its first term at every w that
   matters.
3. Cheaper diagnostics before that: the depth density of <Omega^2> for exit along the normal (adjoint with the
   direction-resolved detector) against model C's kernel, to see where the beam moves the weight; the kernel K(l)
   in the parametric basis for gates below the channel, where F is the same for all profiles tested.
