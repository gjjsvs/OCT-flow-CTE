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

## Third step (4 Dec 2026, CPU): the transverse wavenumber, first attempt with a limited range

Files: `cte_beam.py` (class `BeamCTE`, `lateral_weight`), `test_cte_beam.py` -> test_cte_beam.log,
`compare_cte_beam.py` -> compare_beam.md / .png, results in `results_cte/beam/`.

What it is. The transport equation at a transverse wavenumber k,
(mu d/dz + c + i k sin(theta) cos(phi')) f = mu_s Int p f' + Q, phi' the azimuth counted from the direction of k.
The lateral term couples the azimuthal orders m and m +- 1. The orders 0..M (cosine series; sine series 1..M for
the sector that flow across k needs) are stacked into one discrete-ordinate system of (M + 1) 2N unknowns and
solved exactly in z by its eigenmodes with the routines of SlabCTE; no discrete azimuths, so no ray effects (the
failure of the first attempt, models doc section 9). The second moment is the mean over the direction of k of two
hierarchies: flow along k (even -> even -> even) and flow across k (even -> odd -> even). A lateral weight
exp(-rho^2 / w^2) on the distance rho between entry and last collision is Int_0^inf exp(-u) Gh(2 sqrt(u) / w) du
over the solutions Gh(k): wavenumbers up to about 5 / w. Matched backdrop, Poiseuille, second moment only.

Limited range: k = 0 and 2.5e-4 .. 0.0202 /um (k / mu_s to 0.58), which serves w = 960, 480 and 240 um (weight
left at the last wavenumber 2e-41, 7e-11, 3e-3). Not yet the beam (w = 30 um would need k to about 0.15 /um).
N = 32 ordinates per hemisphere, grid 10 um, M = 4 + 700 k (6 to 20), 174 points on the Bromwich line (smoothing
200 um rms in path length), 21 wavenumbers (ratio 1.26) and 20 more between them as a refinement.

Checks (test_cte_beam.log)

| check | result |
|---|---|
| 12 k = 0 against SlabCTE: light and second moment, all exit directions and single directions, flow along and across k | within 1.3e-12 |
| 13 unscattered flights at k > 0 against Bessel functions (source in order 0 or 1, both sectors; J0, -2i J1, J0 - J2, J0 + J2, -i (J1 + J3)) | k D = 0.9, 3: 4e-12 from M = 8; k D = 9: 4e-4 to 4e-3 at M = 4, 1e-7 to 2e-6 at M = 8, 5e-12 at M = 16 |
| 14 blood slab, azimuthal orders (three Laplace variables; change of the light and of <Omega^2>, exit along z and all directions) | k = 0.0025 /um: 1e-5 from M 4 to 8; k = 0.01: 1.4e-4 (4.5e-4 all directions) from 8 to 12, 1e-7 from 12 to 16; k = 0.02: 7e-5 (1.4e-3) from 12 to 16, 2e-7 (4e-6) from 16 to 24. The orders used (12 at 0.01, 20 at 0.02) are converged to 4e-6 or better |
| 15 blood slab, ordinates and grid at the orders used (quantities at k relative to k = 0) | grid 10 -> 5 um: 7e-5 or less. N 32 -> 48 -> 64: second moment along z 2e-3, 1e-4 (all directions 1e-2, 3e-3); light along z 4-6 %, 1-2 % (all directions 0.4-2 %, 0.1-0.5 %) |

Against the slab MC with lateral weights (30 million photons, weight at the last collision; compare_beam.md
section 1). Share of the light inside the weight and <Omega^2> with the weight relative to without, paths within
200 um of 2 Z_g, for all exit directions and for the cone with direction cosine above 0.9:

| Z_g (um) | share, w = 480 um: CTE | MC as tallied | MC smoothed | <Omega^2> ratio, w = 480 um: CTE | MC as tallied | MC smoothed | <Omega^2> ratio, w = 240 um: CTE | MC as tallied | MC smoothed |
|---|---|---|---|---|---|---|---|---|---|
| 500 | 0.4034 | 0.3790 | 0.4021 | 1.111 | 1.209 | 1.112 | 1.168 | 1.365 | 1.170 +- 0.003 |
| 700 | 0.2416 | 0.2257 | 0.2411 | 1.242 | 1.312 | 1.244 | 1.353 | 1.443 | 1.356 +- 0.005 |
| 1000 | 0.1348 | 0.1293 | 0.1349 | 1.308 | 1.326 | 1.305 | 1.377 | 1.387 | 1.371 +- 0.006 |
| 1500 | 0.0777 | 0.0763 | 0.0777 | 1.224 | 1.224 | 1.224 | 1.243 | 1.253 | 1.248 +- 0.008 |
| 2000 | 0.0568 | 0.0562 | 0.0568 | 1.148 | 1.147 | 1.147 | 1.155 | 1.155 | 1.155 +- 0.011 |
| 3000 | 0.0367 | 0.0366 | 0.0369 | 1.126 | 1.128 | 1.126 | 1.130 | 1.148 | 1.141 +- 0.017 |

(all exit directions; standard errors of the share 0.0002.) Against the MC as tallied the CTE is off at the
shallow depths: by 2-18 % in the share and 2-14 % in <Omega^2> at 0.5-1 mm, within the errors from 1.5 mm. That
is the path-length smoothing of the Laplace inversion, not the transport solution: 200 um rms is too coarse where
the share falls by a factor 3 over 400 um of path. With the MC's path-length histograms smoothed by the same
Gaussian, from 0.5 mm: <Omega^2> ratios within 0.3 % (w = 960 and 480 um) and 0.9 % (240 um) for all exit
directions, all within one standard error; shares within 0.1-0.6 % (all directions; up to 7 standard errors of
0.02 %) and 0.6-0.9 % (cone 0.9, within the errors; its <Omega^2> ratio within 0.9 %, and 3.2 % at 3 mm where the
error is 3.6 %). So the wavenumber solution and the weight integral are right, and the shallow gates need a
smoothing of about 40-50 um (five times the points on the Bromwich line).

Light in and out along z against the coherence-gated MC (30 um beam; compare_beam.md section 2).
<Omega^2> of the CTE / gated MC, band means (range over the gates of the band); gated MC smoothed over the gates
as the CTE is, so that the smoothing does not enter:

| Z_g band (mm) | 0.5-1 | 1-2 | 2-4 | 4-6 |
|---|---|---|---|---|
| laterally integrated (k = 0) | 0.932 (0.757-1.298) | 0.811 (0.753-0.861) | 0.863 (0.849-0.886) | 0.905 (0.888-0.917) |
| w = 960 um | 0.977 (0.827-1.317) | 0.909 (0.835-0.957) | 0.968 (0.955-0.983) | 0.990 (0.984-0.999) |
| w = 480 um | 1.038 (0.916-1.338) | 0.967 (0.926-0.985) | 0.987 (0.982-0.993) | 0.996 (0.992-1.005) |
| w = 240 um | 1.067 (0.974-1.304) | 0.990 (0.977-0.994) | 0.992 (0.990-0.995) | 0.998 (0.993-1.006) |

Per gate at w = 240 um: 2.88 (300 um), 1.30 (500), 1.00 (700), 0.977 (1000), 0.991 (1300), 0.994 (1600 and 1900),
0.991 (2500), 0.992 (3000), 0.996 (4000), 1.006 (5000), 0.997 (5900). Against the gated MC as it is (not
smoothed) the same run gives 0.886, 0.979, 0.988, 0.995 in the four bands at w = 240 um, and 0.765, 0.802, 0.859,
0.903 at k = 0 (N = 96 with 40 um smoothing gave 0.774, 0.808, 0.862, 0.905).

Reading
- The lateral weight closes the gap of the second step. The laterally integrated solution along z was 10-25 %
  below the gated MC from 0.5 mm; with a lateral weight of 240 um it is within 1 % from 1.3 mm to 6 mm and within
  2.5 % from 0.7 mm, with no free parameter. The approach to the gated MC with falling w is monotonic and has
  nearly stopped at 240 um below the channel (480 -> 240 um changes 0.5 % at 2-4 mm), as the slab MC's scan said
  it would.
- Flow along k and flow across k differ: their ratio at w = 240 um is 0.73-0.78 at 0.5-0.7 mm, 0.91 at 1 mm and
  1.05-1.07 from 1.6 mm. Both sectors are needed.
- Below about 0.6 mm the CTE along z stays far above the gated MC (1.3 at 500 um, 2.9 at 300 um against the
  smoothed MC; 1.31 at 300 um against the MC as it is, 1.57 at k = 0). The lateral weight lowers it there but does
  not cure it. Those gates are mostly light with fewer than two wide events, and the comparison with a smoothing
  of 100 um in gate depth is not meaningful at 300 um; open.

Caveats of the third step
- N = 32 is a first setting. The orders, the grid in z, the wavenumber grid (21 against 41 points: 5e-4 at
  w = 240 um, 1e-4 at 480) and the range (cut at half: 5.5e-3 at w = 240 um from 0.5 mm, 1.2e-3 from 1 mm) are
  converged; the number of ordinates is not shown to be for the exit along z. In the Laplace domain the light
  along z at k > 0 relative to k = 0 changes by 4-6 % from N = 32 to 48 and 1-2 % from 48 to 64 (complex values;
  the moduli by up to 5 %, the largest at k = 0.02 /um and at the Laplace frequencies that the 200 um smoothing
  suppresses), the second moment by 2e-3 or less. The slab MC checks at N = 32 (all directions
  and the cone 0.9) pass at the 0.3-0.9 % level, but there is no MC along z with lateral weights. At k = 0 the
  N = 32 run is 0.2-1.6 % below the N = 96 run of the second step (ordinates and smoothing together). The 1 % agreement with the gated MC therefore
  carries an uncertainty of up to a few per cent until N = 48 or 64 is run.
- w = 240 um is not the beam. In the slab MC <Omega^2> still rose by 1-3 % from w = 240 to 120 um at 0.5-1.5 mm
  (all directions), so the agreement within 1 % at 1-1.5 mm may partly be a cancellation with the N error.
- The smoothing of 200 um rms in path length biases the shallow gates (shown above); the comparison with the
  gated MC was made with the MC smoothed alike, which tests the model but does not give the model's unsmoothed
  values at 0.5-1 mm.
- The weight is on the position of the last collision with the exit along z; the gated MC detects into the
  Gaussian mode (direction spread 5 mrad, beam radius 30-32 um in the channel). Same remark as in the second step.
- One profile (Poiseuille), matched backdrop, second moment only. The profile dependence of the beam factor F in
  the channel (0.60 for skewexp at 0.5-1 mm) is the decisive test and has not been run.
- The MC standard errors in the smoothed comparison are those of the unsmoothed tallies (too large), so chi2 per
  depth of 0.1-0.6 there is not a measure of fit.

Cost. 4.2 s of one core per (p, k) on average at N = 32 (two eigen-decompositions of up to 1344 x 1344 complex,
five solves): 43 minutes with six processes for 174 x 21 points. The eigen-decomposition scales as (N (M + 1))^3:
N = 64 costs 8 times more; a smoothing of 40 um 5 times more; w = 120 um needs k to 0.04 /um and M to 32 (about
twice the run), w = 60 um k to 0.08 and M to 60 (matrix 3900 at N = 32, about 25 times the cost per point of
k = 0.02), w = 30 um is out of reach this way. Not yet used: the reduction of the eigenproblem to half size (the
system has the mu -> -mu structure of the plane problem; a factor of about 4-8).

## Fourth step (4-5 Dec 2026, CPU): profiles, backdrops, fourth moment, convergence, and the radius of the weight

Asked by Gijs: run the three items of the previous "Next" list, then look at whether the 30 um of the beam is
needed (his expectation: EHF for the shallow gates and high k, CTE for the deep gates and small k; no
extrapolation in w). Files: `cte_beam.py` (rewritten), `test_cte_beam.py` (tests 16, 17) -> test_cte_beam.log,
`run_cte_beam.py` (solve stage for several cases at once), `report_cte_beam.py` -> compare_beam2.md / .png,
results `results_cte/beam/m_*.npz`. The first attempt (compare_cte_beam.py, compare_beam.md, k_*.npz) is kept.

What changed in the solver
- Half-size eigenproblem. The stacked system has the mu -> -mu structure of the plane problem,
  A = [[a, b], [-b, -a]]; (a - b)(a + b) s = lambda^2 s gives the modes from one eigen-decomposition of half the
  size, and the boundary conditions reduce to half-size blocks. Agrees with the direct decomposition to 1.3e-11.
- Static backdrop (decaying modes below the channel, with the emission from below it), the fourth moment (three
  directions of k: M4 = M4(0) / 4 + M4(90) / 4 + M4(45) / 2), several profiles per solve, and modes shared between
  channel depths and backdrops (the modes depend on the medium, the Laplace variable and k only).
- Azimuthal orders above k = 0.02 /um: the need grows with log k, not with k (test 17: with 28 orders at
  0.04 /um, 36 at 0.08 and 44 at 0.16 the second moment along z differs from the next orders tested, 34, 44 and
  56, by 1e-7, 9e-7 and 3e-6; for all directions by 5e-8, 1e-6 and 5e-5). `run_cte_beam.Mk`: 4 + 700 k to
  0.02 /um, 20 + 8 log2(k / 0.02) above (30, 38, 46 at these wavenumbers).
- Report: per path length, the wavenumbers from the first one where the light and the second moment are both
  below 1e-4 of their value at k = 0 are set to zero. At the deep gates the solution at k > 0.005 /um is below the
  round-off of the Laplace inversion (relative to k = 0: about 1e-6 at N = 32, up to 8e-5 at N = 48), and without
  the cut the ratio of the N = 32 and N = 48 runs at w = 60 um scattered between 0.78 and 1.17 over the gates at
  4-6 mm. The cut changes the N = 32 result by
  2e-4 to 3e-3 (w = 960 to 60 um); a floor of 3e-4 or 1e-3 instead changes it by 5e-4 to 1e-2.

Checks added (test_cte_beam.log)

| check | result |
|---|---|
| 16 k = 0 against SlabCTE with the half-size modes, matched and static, including the fourth moment | within 4e-13 |
| 16 half-size against direct decomposition at k = 0.004 and 0.02 /um, matched and static, second and fourth moment | within 1.3e-11 |
| 16 three profiles in one call against single calls; modes of a 300 um slab used for a 180 um slab | 1e-16; 2e-12 |
| 16 blood slab at k = 0.04 /um, orders 24 -> 32 -> 40 | second moment 7e-8, 2e-7 along z (2e-6, 5e-7 all directions); fourth 3e-6, 8e-7 (7e-6, 3e-7) |
| 17 blood slab, orders at k = 0.04, 0.08, 0.16 /um | see above |
| fourth moment against the slab MC with lateral weights (all exit directions, MC smoothed alike; compare_beam2.md section 3) | kurtosis within 0.015 at 0.7-1.5 mm for w = inf to 60 um (e.g. 1 mm: 2.741 / 2.741 at k = 0, 2.581 / 2.588 at 480 um, 2.580 / 2.575 at 60 um); within 0.04 at 0.5 mm; at 2-3 mm within 0.011 for w from 480 um, the MC noisier for smaller w |

Runs. Blood (GK alpha 0.49, g 0.96, 35/mm), N = 32, grid 10 um, k = 0 and 2.5e-4 .. 0.0403 /um (24 wavenumbers,
orders to 34), 174 points on the Bromwich line (smoothing 200 um rms in path length): matched 2 mm channel with
Poiseuille, skew0.8, skewexp, blunt3; static backdrop with Poiseuille, skewexp, blunt3; matched 1 mm channel with
10 mm/s. For convergence a lean set (matched Poiseuille and skewexp, static Poiseuille): N = 48 to 0.04 /um,
N = 64 to 0.02 /um, the Bromwich line extended to 693 points (smoothing 50 um) at N = 32, and the wavenumbers
extended to 0.0806 /um (orders to 38) on both lines.

1. Profiles and backdrops (item 1 and the static part of item 3). <Omega^2> of the CTE along z / gated MC with
the same profile and backdrop, band means; smoothing 200 um, gated MC smoothed alike:

| backdrop | profile | weight | 0.5-0.7 mm | 0.7-1 | 1-2 | 2-4 | 4-6 |
|---|---|---|---|---|---|---|---|
| matched | Poiseuille | k = 0 | 1.139 | 0.793 | 0.811 | 0.863 | 0.905 |
| matched | Poiseuille | w = 120 um | 1.117 | 0.996 | 0.996 | 0.993 | 0.998 |
| matched | Poiseuille | w = 60 um | 1.036 | 0.997 | 0.998 | 0.994 | 0.998 |
| matched | skew0.8 | k = 0 | 1.249 | 0.932 | 0.900 | 0.848 | 0.900 |
| matched | skew0.8 | w = 120 um | 1.127 | 1.009 | 1.001 | 0.992 | 0.997 |
| matched | skew0.8 | w = 60 um | 1.041 | 1.005 | 1.002 | 0.993 | 0.997 |
| matched | skewexp | k = 0 | 1.622 | 1.251 | 0.950 | 0.848 | 0.902 |
| matched | skewexp | w = 120 um | 1.154 | 1.022 | 0.997 | 0.993 | 0.998 |
| matched | skewexp | w = 60 um | 1.052 | 1.012 | 0.998 | 0.994 | 0.998 |
| matched | blunt3 | k = 0 | 1.239 | 0.902 | 0.886 | 0.885 | 0.909 |
| matched | blunt3 | w = 120 um | 1.126 | 1.004 | 0.999 | 0.994 | 0.994 |
| matched | blunt3 | w = 60 um | 1.040 | 1.001 | 1.000 | 0.995 | 0.994 |
| static | Poiseuille | k = 0 | 1.139 | 0.793 | 0.811 | 0.843 | 0.887 |
| static | Poiseuille | w = 120 um | 1.117 | 0.996 | 0.996 | 0.991 | 0.993 |
| static | Poiseuille | w = 60 um | 1.037 | 0.996 | 0.998 | 0.992 | 0.994 |
| static | skewexp | k = 0 | 1.621 | 1.251 | 0.952 | 0.844 | 0.903 |
| static | skewexp | w = 120 um | 1.153 | 1.023 | 1.000 | 0.994 | 0.994 |
| static | skewexp | w = 60 um | 1.051 | 1.012 | 1.001 | 0.994 | 0.994 |
| static | blunt3 | k = 0 | 1.240 | 0.902 | 0.886 | 0.849 | 0.882 |
| static | blunt3 | w = 120 um | 1.127 | 1.004 | 0.999 | 0.989 | 0.998 |
| static | blunt3 | w = 60 um | 1.041 | 1.001 | 1.000 | 0.990 | 0.998 |
| matched, 1 mm channel, 10 mm/s | Poiseuille | k = 0 | 1.362 | 1.062 | 0.737 | 0.843 | 0.918 |
| matched, 1 mm channel, 10 mm/s | Poiseuille | w = 120 um | 1.138 | 1.015 | 0.990 | 1.008 | 1.022 |
| matched, 1 mm channel, 10 mm/s | Poiseuille | w = 60 um | 1.046 | 1.008 | 0.993 | 1.008 | 1.022 |

The decisive test of the second step: F = gated MC / CTE along z of a profile relative to F of Poiseuille (1 = a
beam factor that does not depend on the profile). Laterally integrated, skewexp had 0.70, 0.64, 0.87 in the bands
0.5-0.7, 0.7-1, 1-2 mm (skew0.8: 0.91, 0.85, 0.90; blunt3: 0.92, 0.88, 0.92). With w = 60 um: skewexp 0.985,
0.985, 1.000; skew0.8 0.996, 0.992, 0.996; blunt3 0.996, 0.995, 0.998; all 0.996-1.004 below the channel; the
static cases the same within 0.003. The wavenumber solution carries the profile dependence of the lateral
selection.

2. Convergence (item 2).
- Ordinates. In the path-length domain N = 32, 48 and 64 agree to 6e-5 per gate from 0.5 mm for every case and
  weight compared (w = inf, 240, 120 um against N = 64 on the wavenumbers to 0.02 /um; w = 60 um against N = 48:
  2e-5). The 4-6 % change of the light along z between N = 32 and 48 in the Laplace domain (test 15) sits at the
  Laplace frequencies that the smoothing removes and does not reach the gates. The caveat of the third step
  ("an uncertainty of up to a few per cent until N = 48 or 64 is run") is lifted from 0.5 mm. It is not lifted
  for the gates above 0.4 mm depth: at w = 60 um, N = 32 is 4.1 % (100 um), 1.8 % (200 um), 0.4 % (300 um) and
  0.04 % (400 um) below N = 48.
- Range of k, with the solution taken constant beyond the last wavenumber: about 2.4 / w is enough. Cutting the
  range at 0.0202 /um changes w = 240 um by 5e-5, w = 120 um by 7e-3 from 0.5 mm (3e-3 from 1 mm); cutting w = 60
  um at 0.0403 instead of 0.0806 /um changes it by 1.6 % at 300 um, 0.5 % at 500 um, 0.1 % from 600 um.
- Smoothing. With 50 um rms in path length (25 um in Z_g) the comparison no longer depends on smoothing the MC
  alike from 0.7 mm (the smoothed MC is within 0.7 % of the MC as it is; 1.2-1.8 % at 0.5-0.6 mm, 3-7 % at
  0.2-0.4 mm). Against the MC as it is, w = 60 um: 0.980, 0.989, 0.998, 0.993, 0.998 in the five bands.

3. Fourth moment (item 3). Kurtosis <Omega^4> / <Omega^2>^2 along z per gate, Poiseuille, against the gated MC
(smoothing 200 um, MC smoothed alike; the MC value from a four-term fit of (1 - g) / tau^2 over the lags with
1 - g < 0.5):

| Z_g (um) | 300 | 500 | 600 | 700 | 800 | 1000 | 1300 | 1900 | 2500 | 3000 | 4000 | 5000 | 5900 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| gated MC, matched | 8.98 | 4.25 | 3.43 | 3.07 | 2.91 | 2.81 | 2.84 | 2.93 | 2.98 | 3.07 | 3.13 | 3.15 | 3.14 |
| CTE k = 0 | 3.88 | 3.22 | 3.11 | 3.05 | 3.01 | 2.96 | 2.92 | 2.93 | 2.99 | 3.07 | 3.15 | 3.17 | 3.18 |
| CTE w = 120 um | 5.18 | 3.65 | 3.26 | 3.03 | 2.89 | 2.81 | 2.83 | 2.91 | 2.97 | 3.07 | 3.14 | 3.16 | 3.17 |
| CTE w = 60 um | 6.96 | 4.01 | 3.37 | 3.06 | 2.90 | 2.81 | 2.84 | 2.91 | 2.97 | 3.07 | 3.14 | 3.16 | 3.17 |
| gated MC, static | 8.99 | 4.26 | 3.43 | 3.07 | 2.91 | 2.81 | 2.84 | 2.91 | 2.98 | 3.10 | 3.11 | 3.07 | 3.03 |
| CTE w = 60 um, static | 6.96 | 4.01 | 3.37 | 3.06 | 2.90 | 2.81 | 2.84 | 2.91 | 2.98 | 3.10 | 3.12 | 3.07 | 3.04 |

Within 0.01-0.03 from 0.7 mm to 6 mm for both backdrops (standard error of the MC 0.00-0.03), including the dip
to 2.81 at 1 mm and the difference between the backdrops below the channel. Above 0.7 mm depth the CTE is below
the MC and still rising as w falls; the fourth moment was not run with the wavenumbers to 0.08 /um.

4. The radius of the weight: is the 30 um of the beam needed?
Which w corresponds to the beam: the gated MC launches from the Gaussian mode and detects into the same mode. For
light in and out along z the entry point r_1 and the last collision r_2 are then weighted by the mode's intensity
at the two depths, exp(-2 r_1^2 / w_1^2) exp(-2 r_2^2 / w_2^2), which for the separation rho = r_2 - r_1 is
exp(-rho^2 / w^2) with w^2 = (w_1^2 + w_2^2) / 2: w = 30-32 um in the channel (w0 = 30 um at 1 mm, Rayleigh range
2.9 mm). The mode's spread in direction (10 mrad) adds the transit term 2 v^2 / w^2 to <Omega^2>, which the CTE
along z does not have; it is 1.8e3 to 5.6e4 /s^2 at 0.1 to 1 mm, 0.06-0.3 % of the MC's <Omega^2> there.

CTE along z / gated MC per gate, Poiseuille, matched; smoothing 50 um, gated MC smoothed alike (25 um in Z_g):

| Z_g (um) | 100 | 200 | 300 | 400 | 500 | 600 | 700 | 800 | 1000 | 1300 | 1900 | 3000 | 5000 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| k = 0 | 2.703 | 2.269 | 1.526 | 1.103 | 0.900 | 0.798 | 0.751 | 0.731 | 0.736 | 0.791 | 0.865 | 0.860 | 0.915 |
| w = 240 um | 2.520 | 2.125 | 1.502 | 1.168 | 1.031 | 0.979 | 0.966 | 0.967 | 0.977 | 0.993 | 0.997 | 0.994 | 1.007 |
| w = 120 um | 2.141 | 1.800 | 1.331 | 1.100 | 1.019 | 0.993 | 0.989 | 0.988 | 0.991 | 0.998 | 1.000 | 0.996 | 1.008 |
| w = 60 um | 1.496 | 1.333 | 1.117 | 1.022 | 0.998 | 0.992 | 0.994 | 0.993 | 0.994 | 0.999 | 1.001 | 0.996 | 1.008 |
| w = 40 um | 1.109 | 1.088 | 1.022 | 0.995 | 0.992 | 0.991 | 0.995 | 0.994 | 0.994 | 1.000 | 1.001 | 0.996 | 1.008 |
| w = 30 um | 0.868 | 0.933 | 0.971 | 0.983 | 0.990 | 0.991 | 0.996 | 0.994 | 0.994 | 1.000 | 1.002 | 0.996 | 1.008 |
| w = 30 um, skewexp | 0.878 | 0.944 | 0.981 | 0.996 | 1.001 | 1.004 | 1.010 | 1.008 | 1.001 | 1.000 | 0.988 | 0.994 | 0.993 |
| w = 30 um, static | 0.871 | 0.934 | 0.971 | 0.984 | 0.990 | 0.991 | 0.995 | 0.993 | 0.995 | 0.998 | 0.999 | 0.985 | 0.995 |

(Weight exp(-u) left at 0.0806 /um: 0.23 for w = 30 um, 0.07 for 40 um; by the w = 60 um case above the cut costs
about 1.5 % at 200-400 um and 0.5 % or less from 500 um.)

Reading
- From 1 mm any weight up to 120 um gives the same <Omega^2> within 0.3 %, and 240 um within 2 %; from 0.6 mm
  any weight up to 60 um within 0.2 % (120 um within 0.7 % from 0.7 mm). For the gates from 0.6-0.7 mm to 6 mm
  the 30 um of the beam is not needed: w = 60 um (k to 0.04 /um) or even 120 um (k to 0.02 /um) is the same model
  there, within about 1 % of the gated MC for all four profiles and both backdrops (largest band deviation
  1.2 %; 1 mm channel: 1-2 %).
- Above 0.5 mm depth the weight matters, and more the shallower: at 300 um the ratio goes 1.50, 1.33, 1.12, 1.02,
  0.97 for w = 240, 120, 60, 40, 30 um; at 100 um 2.52, 2.14, 1.50, 1.11, 0.87. With the beam's own radius the
  CTE along z is within 1 % of the gated MC from 0.5 mm, 2-3 % low at 0.3-0.4 mm, 7 % at 0.2 mm, 13 % at 0.1 mm.
  Part of that deficit is the number of ordinates (N = 48 is 4 % and 2 % higher at 0.1 and 0.2 mm for w = 60 um
  on the 200 um line), and the
  result there is steep in w (30 -> 40 um: +28 % at 100 um, +5 % at 300 um), so it depends on the shape of the
  weight, on the beam's radius at each depth and on the widening of the beam by forward scattering before the
  first and after the last wide event. That is where the beam character of the in and out legs enters, as Gijs
  expected, and where the EHF (single backscattering with the dressed beam) is the natural model.
- So the split asked for is supported by the numbers, with a wide overlap: CTE with a lateral weight of 30-60 um
  from about 0.4-0.5 mm down, the EHF above; no extrapolation in w is needed because w = 30 um could be run.
- The fourth moment follows the gated MC from 0.7 mm at any w up to 120 um; the Doppler frequency of a gate is
  not Gaussian (kurtosis 2.8 to 3.2), and the CTE gets that right for both backdrops.

Own errors in this step and the previous one
- Third step, cost paragraph: "w = 60 um [needs] k to 0.08 and M to 60 ..., w = 30 um is out of reach this way",
  and "w = 30 um would need k to about 0.15 /um". Both wrong. I took 5 / w for the range and 4 + 700 k for the
  orders; about 2.4 / w is enough with the constant tail, and the orders needed grow with log k above 0.02 /um
  (38 at 0.08 /um). The extension to 0.08 /um cost 55 minutes on the 200 um line.
- The first kurtosis of the gated MC in this step came from a "three-term" fit in tau^2 with the lags in seconds
  and unscaled columns, which the least squares reduced to two terms: 7-10 % low, which looked like a
  disagreement with the CTE. Found by fitting Gaussian and two-Gaussian shapes on the same lags; the fit now
  scales tau^2 and uses four terms (kurtosis of the test shapes within 0.2 %).
- Run time: I estimated 1 hour for the first run and it took 3.4: nine solver processes run 2.6 times slower
  each than one alone on this machine (memory bandwidth), so nine give about 3.5 times one process.

Caveats
- Smoothing in path length remains part of the method: 200 um for the tables of items 1 and 3, 50 um for item 4
  (the lean set only). The model's values at 0.5-1 mm should be taken from the 50 um line.
- The gates above 0.4 mm: N = 32 is not converged there, the range of k for w = 30 um is cut at 2.4 / w, and
  below 0.5 mm even 25 um of smoothing in Z_g changes the MC by 2-7 %. The numbers at 0.1-0.4 mm are indicative.
- The weight is Gaussian in the separation of entry and last collision with one radius for all depths; the
  gated MC's beam has w(z) from 30 to 32 um in the channel and 60 um at 6 mm (no effect seen from 0.6 mm, where
  the result does not depend on w up to 60-120 um).
- The cap of the gated MC's junction estimator (15 degrees) and its lateral binning are part of the reference,
  not of this comparison's error budget.
- The 1 mm channel is 1-2 % high below the channel with fluctuations to 5 % at 5 mm, larger than in the other
  cases; not looked into (its MC run is shorter).
- The noise floor in k (1e-4) is a setting of the report: its effect is 3e-3 or less at N = 32.
- Three independent checks of the static solver exist (identity at k = 0, half-size against direct, gated MC);
  a static slab MC with lateral weights was not run.

Cost (14 cores; nine processes at Idle priority, GPU idle). N = 32, k to 0.04 /um, 174 points, eight cases with
the fourth moment for two: 165 s of one core per Laplace point (3.4 h with nine processes). Lean set: N = 48
3.7 h, N = 64 to 0.02 /um about 3 h, k from 0.04 to 0.08 /um 55 minutes (174 points) and 1.5 h (519 points),
the 519 extra points to 0.04 /um 3.1 h. The solves, not the eigen-decomposition, now dominate.

## Fifth step (5-6 Dec 2026, CPU): the shallow gates, the plain EHF against the CTE

Gijs (5 Dec): explore both routes to the shallow gates and compare, as alternatives for the inversion: (a) the EHF
above about 0.4-0.5 mm joined to the CTE below, (b) the CTE pushed up. Files: `compare_cte_shallow.py` (stages ehf,
report) -> `compare_shallow.md` / `.png`; `run_cte_beam.py --set shallow`; `test_cte_shallow.py`; EHF curves in
`shallow/ehf_<profile>.npz`. Profiles: Poiseuille and skewexp (steep at the near wall), matched backdrop (the
backdrop does not enter above 0.9 mm).

### A correction first: the gate bins of the MC were 2.5 um too deep (my error, all earlier steps of this branch)

The Z of the gated MC files are the centres of its coherence gates, 5 um apart (mc_gated.py: G(Z_p) is the fine
histogram under the Gaussian gate centred at Z_p). The bins `(Z > zc - h) & (Z <= zc + h)` of compare_cte_gate.py,
compare_cte_beam.py and report_cte_beam.py hold the gates zc - h + 5 .. zc + h and are centred at zc + 2.5 um, while
the CTE's bins in path length are centred at zc. Where <Omega^2> rises steeply with depth the MC then came out too
high by its logarithmic slope times 2.5 um / Z_g: 6 % at 100 um, 3 % at 200 um, 1.2 % at 0.5 mm, 0.3 % at 1 mm,
below 0.1 % from 2 mm. Now a trapezoid over [zc - h, zc + h] (`--oldbins` in report_cte_beam.py reproduces
compare_beam2.md exactly; that file is kept as the fourth step cites it). The corrected tables of the fourth step are
in `compare_beam2_centred.md` / `.png`. What changes there:

- Band means of CTE along z / gated MC at w = 60 um (0.5-0.7 | 0.7-1 | 1-2 | 2-4 | 4-6 mm), Poiseuille matched:
  1.051 1.002 0.999 0.994 0.998 (was 1.036 0.997 0.998 0.994 0.998); the other profiles and backdrops move alike
  (+0.007 to +0.015 in the first band, +0.002 to +0.005 in the second, +0.001 to +0.002 in the third).
- The statements of the fourth step stand (within about 1 % from 0.7 mm at w = 60-120 um; the weight matters above
  0.5 mm depth), but the numbers for w = 30 um at the shallow gates do not: "2-3 % low at 0.3-0.4 mm, 7-13 % low at
  0.1-0.2 mm" was mostly the bin offset (1.5-6 % there) and the rest the radius (30 against 31.5 um, below) and N.
- The EHF / MC and MC / MC comparisons are not affected (same bins on both sides). The kernel/EHF thread compares
  model C and the MC at single gates, not bins (checked by that session, 6 Dec).

### Set-up of the CTE for the shallow gates

- Thin slab: a path of length l goes no deeper than l / 2, so the first 900 um of the channel (light lost below)
  give the gates above 0.8 mm exactly for either backdrop, with the Bromwich period T = 8000 um: 174 points at 50 um
  smoothing instead of 693, 108 cells instead of about 220. Check (`test_cte_shallow.py`, k = 0): equal to the
  committed 2 mm / T = 32000 run to 1e-5 at 100 um and 1e-6 from 200 um in <Omega^2>, once compared at the centre
  l - sigma s^2 of the smoothing kernel (sigma = 12 / T differs between the runs; compared at the same nominal l
  the runs seem to differ by 3 % at 100 um). The MC is smoothed with the same tilt, so the comparisons with it
  already allowed for this.
- The beam's own weight at these depths is w = 31.5 um, not 30: w^2 = (w_1^2 + w_2^2) / 2 of the mode's radius at
  the entry (z = 0: 31.7 um) and at the last collision (0 to 0.8 mm: 31.7 to 30.1 um). Fixed before the comparison
  below was looked at with centred bins; 30 -> 31.5 um changes <Omega^2> by 3.9 % at 100 um, 2 % at 200 um, 0.7 %
  at 300 um, 0.1 % at 400 um.
- Runs (nine single-threaded processes): N = 32, k to 0.16 /um, 82 min; N = 48, k to 0.08, 115 min, and its
  extension to 0.16, 92 min; N = 64, k to 0.04 on the 100 um line (88 points), 53 min, for convergence only.
  My estimate of "about a day of CPU" for this route was far too high (the thin slab, and N^3 scaling that does
  not hold: N = 48 costs 2.5 times N = 32, not 3.4).

### Results (compare_shallow.md; gate bins of 50 um; CTE: N = 48, k to 0.16 /um, MC smoothed alike)

Second moment <Omega^2>, ratio to the gated MC (MC error 0.03-0.13 %; skewexp 0.06-0.34 %):

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| plain EHF, Poiseuille | 1.282 | 1.303 | 1.352 | 1.418 | 1.498 | 1.586 | 1.682 | 1.889 | 2.079 | 2.250 | 2.365 |
| plain EHF, skewexp | 1.239 | 1.231 | 1.236 | 1.238 | 1.236 | 1.221 | 1.191 | 1.096 | 0.972 | 0.869 | 0.836 |
| CTE w = 31.5 um, Poiseuille | 0.988 | 1.000 | 1.002 | 1.004 | 1.004 | 1.003 | 1.001 | 1.001 | 0.997 | 1.001 | 0.996 |
| CTE w = 31.5 um, skewexp | 0.988 | 1.000 | 1.003 | 1.004 | 1.005 | 1.006 | 1.006 | 1.007 | 1.005 | 1.013 | 1.010 |
| CTE w = 30 um, Poiseuille | 0.951 | 0.970 | 0.982 | 0.992 | 0.997 | 1.000 | 1.000 | 1.001 | 0.997 | 1.001 | 0.996 |
| CTE w = 40 um, Poiseuille | 1.184 | 1.159 | 1.113 | 1.071 | 1.041 | 1.022 | 1.011 | 1.003 | 0.998 | 1.001 | 0.996 |
| CTE w = 60 um, Poiseuille | 1.548 | 1.472 | 1.339 | 1.217 | 1.127 | 1.069 | 1.035 | 1.009 | 0.998 | 1.000 | 0.995 |

Kurtosis, Poiseuille: gated MC smoothed alike 7.28 6.05 5.36 4.75 4.23 3.82 3.51 3.14 2.94 2.84 2.80; CTE w = 31.5 um
7.48 6.12 5.38 4.75 4.22 3.81 3.51 3.14 2.94 2.83 2.80; plain EHF 8.43 7.82 8.01 7.12 6.64 6.16 5.72 5.06 4.62 4.37
4.19 (MC as it is: 5.77 5.23 4.84 4.41 4.01 3.67 3.41 3.10 2.92 2.83 2.79).

1/e rate of g, ratio to the gated MC, and the largest |g_model - g_MC| over the lags with g > 0.05 (MC noise of g per
gate bin 2e-4 to 7e-4):

| Z_g (um) | 100 | 150 | 200 | 250 | 300 | 350 | 400 | 500 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| rate, plain EHF, Poiseuille | 1.012 | 1.033 | 1.041 | 1.046 | 1.060 | 1.082 | 1.101 | 1.173 | 1.251 | 1.311 | 1.359 |
| rate, plain EHF, skewexp | 1.009 | 1.027 | 1.029 | 1.023 | 1.019 | 1.011 | 1.002 | 0.966 | 0.914 | 0.881 | 0.912 |
| rate, CTE + gamma mixture, Poiseuille | 0.951 | 0.966 | 0.997 | 1.024 | 1.035 | 1.032 | 1.018 | 1.012 | 1.004 | 1.005 | 0.995 |
| rate, CTE + Pade, Poiseuille | 0.727 | 0.887 | 0.957 | 1.004 | 1.026 | 1.029 | 1.016 | 1.012 | 1.004 | 1.005 | 0.995 |
| rate, gamma mixture on the MC's own moments, Poiseuille | 0.977 | 0.972 | 0.998 | 1.022 | 1.033 | 1.030 | 1.017 | 1.011 | 1.005 | 1.004 | 0.997 |
| rate, gamma mixture on the MC's own moments, skewexp | 0.988 | 0.952 | 0.963 | 0.980 | 0.998 | 1.004 | 1.011 | 1.018 | 1.018 | 1.017 | 1.014 |
| max dg, plain EHF, Poiseuille | 0.026 | 0.030 | 0.035 | 0.044 | 0.055 | 0.072 | 0.086 | 0.130 | 0.161 | 0.198 | 0.221 |
| max dg, plain EHF, skewexp | 0.021 | 0.023 | 0.022 | 0.021 | 0.021 | 0.019 | 0.017 | 0.020 | 0.046 | 0.066 | 0.053 |
| max dg, CTE + gamma mixture, Poiseuille | 0.023 | 0.034 | 0.023 | 0.012 | 0.025 | 0.033 | 0.031 | 0.019 | 0.015 | 0.004 | 0.002 |
| max dg, gamma mixture on the MC's own moments, skewexp | 0.006 | 0.042 | 0.050 | 0.035 | 0.025 | 0.017 | 0.008 | 0.006 | 0.008 | 0.010 | 0.008 |

Closures of g from the second moment and the kurtosis, y = tau^2 <Omega^2> / 2: Pade exp(-y / (1 + kappa y)),
kappa = (kurtosis - 3) / 6 (kernel_analyse.pade; plateau exp(-1 / kappa) at long lags), and the gamma mixture
(1 + c y)^(-1 / c), c = (kurtosis - 3) / 3: Gaussian phase statistics per path with a gamma-distributed variance
over the paths; same tau^4 term, no plateau; for a kurtosis below 3 the Pade form is kept. The CTE with closure was
made for Poiseuille only (the fourth moment was solved for that profile); for skewexp the closure is tested on the
MC's own moments.

Convergence of the CTE (<Omega^2> per gate, Poiseuille):
- Ordinates: N = 32 / 48 - 1 at w = 31.5 um, k to 0.16: -1.6 % at 100 um, +0.3 % at 150 um, +0.2 % at 200 um, below
  0.1 % from 250 um. N = 48 / 64 - 1 (100 um line, k to 0.04, which mixes more of the shallowest paths into each
  gate than the 50 um line): -1.2 % at 100 um, -0.4 % at 150 um, -0.07 % at 200 um, below 1e-4 from 250 to 400 um.
- Wavenumbers, w = 31.5 um: stopping at 0.081 instead of 0.161 /um changes 100-250 um by 0.5-1.5 %, 300 um by
  0.25 %, from 350 um by less than 0.1 %; stopping at 0.040: 2-15 % to 400 um. The step before, 0.04 -> 0.08, was
  about eight times larger, so the remainder beyond 0.16 /um is estimated at 0.2 % at 150-200 um (not run).
  For w = 20 um the range to 0.16 is not enough above 0.3 mm depth (2-9 % from the last doubling at 150-300 um).
- Noise floor of the report: no effect above 0.25 mm depth, at most 1.3e-3 below.

EHF checks:
- Lateral grid of EHFfast: its default nfine = 10 leaves the fitted <Omega^2> 2-12 % high (200 um: 4.61e6 against
  4.13e6 /s^2) and the kurtosis far off (19.5 against 7.7 at 200 um); nfine = 80 and 160 agree to six digits, and 20
  or 30 Gaussians in the kernel mixture to 3e-4. On g itself the default's error is at most 1.1e-3 (at g about
  0.97-0.98) and 0.1 % in the half-decay lag, so fits of whole curves made with it are hardly affected. All EHF
  numbers here are with nfine = 80.
- Where the EHF's excess comes from: the kernel b(rho) holds the whole forward hemisphere of the phase function,
  treated as small-angle scattering. With the kernel cut at an angle theta_c (light beyond it lost), <Omega^2> / MC
  at 100, 200, 300, 500, 800 um (single planes, Poiseuille): 90 deg 1.30 1.38 1.52 1.90 2.37; 60 deg 1.20 1.26 1.34
  1.59 1.92; 45 deg 1.10 1.14 1.18 1.34 1.57; 30 deg 0.91 0.94 0.93 0.99 1.11; 20 deg 0.67 0.71 0.67 0.67 0.73.
  No single cut matches all depths (and a cut removes power: G(0) at 500 um falls to 0.63 at 45 deg, 0.37 at
  30 deg of the full kernel's), which is the reason model C treats the wide events by a path integral.
- Model C's stored curves (results_modelC/modelC_blood_th*.npz) cannot be used for the moments: their first lags
  carry the 0.05 um interpolation of b_f (fits give ratios of 2-4 and negative values for n = 1); their half-decay
  rate at 100-800 um is within a few per cent of the MC (theta_c = 20 deg; looked at once, before the bins were
  centred). Not pursued here; that model belongs to the kernel/EHF thread.

### Reading

1. Forward accuracy. The CTE with the beam's own lateral weight reproduces the second moment of the gated MC within
   0.7 % from 150 um to 600 um (Poiseuille 0.4 %) and within 1.3 % at 100 um and 700-800 um, for both profiles, with
   no adjusted parameter; the kurtosis within 0.02 from 200 um (0.07 at 150 um, 0.2 at 100 um). The plain EHF is
   24-50 % high in the second moment at 100-300 um and its kurtosis is 7-8 against 4-6.
2. As a model of g(tau). The plain EHF gives g directly: 1/e rate 1-6 % high to 300 um for Poiseuille (17 % at
   500 um), within 3 % to 400 um for skewexp (then low: -9 to -12 % at 600-700 um), max dg 0.02-0.055 to 300 um. The
   CTE needs a closure. The Pade form fails where the kurtosis exceeds about 4.5 (above 250 um depth: 1/e rate 4-27 %
   low); the gamma mixture brings the CTE to within 5 % at 100 um, 3.5 % elsewhere, max dg 0.01-0.035: comparable to
   the plain EHF at 100-150 um and better from 200 um, for Poiseuille. Its error is the closure's, not the moments':
   the same closure on the MC's own moments leaves up to 3 % (Poiseuille) and 5 % (skewexp) in the rate and up to
   0.03 and 0.05 in g.
3. Both are far above the MC noise (2e-4 to 7e-4 in g per gate bin) between 100 and 500 um: tens to a few hundred
   standard errors.
   Neither is an exact model of g there. What the CTE gives exactly at these gates is the small-lag part of g (the
   second and fourth moments).
4. The split. Route (a), EHF above and CTE below, would be joined at about 0.25-0.3 mm rather than the 0.4-0.5 mm I
   proposed: the plain EHF degrades faster with depth than I assumed, and how fast depends on the profile. Route (b),
   the CTE at all gates, is affordable (the shallow part costs 3.5 h on nine processes at N = 48, 82 min at N = 32)
   and is the more accurate one in the moments; for whole curves it stands or falls with the closure above 0.4 mm
   depth.
5. For the inversion this suggests fitting, where the kurtosis is high, the small-lag part of the data (the second
   moment, 0.03-0.3 % statistical error in the MC) against the CTE's second moment, rather than whole curves against
   a closure. Where that is depends on the profile: for Poiseuille the kurtosis is below 3.5 from 0.4 mm and either
   closure then holds to 1-2 % in the rate; for skewexp it stays at 4.7-5 down to 0.8 mm (4.5 at 1 mm), where the
   gamma mixture holds to 1-2 % in the rate and 0.01 in g and the Pade form does not (0.04 in g).

### Own errors in this step

- The bin offset above (in all gate comparisons of this branch since 4 Dec).
- "w = 30 um" taken as the beam's weight at shallow gates, where my own rule gives 31.5 um.
- The estimates: "EHF above about 0.4-0.5 mm" (0.25-0.3 mm), "about a day of CPU" for the CTE route (3.5 h),
  N = 48 "about 7 hours" (1.9 h).
- A first comparison of the thin slab with the 2 mm run showed 3-5 % differences that were the two smoothing
  kernels' different centres, not the slab (found before anything was launched).

### Caveats

- CTE with closure and the fourth moment: Poiseuille only. Two profiles for the second moment and the EHF.
- At 100 um N = 48 is still about 1 % below N = 64, and the gate itself is 25 um rms of smoothing wide; gates
  shallower than 100 um were not looked at.
- The lateral weight is a Gaussian of one radius per run; the 30.1-31.7 um spread of the mode over the depths of the
  last collision is ignored (0.7 % at 200 um per 0.5 um).
- The EHF here is the plain one (no backscatter lobe, flat for blood; no path delay; no wide events). Model C, which
  adds the wide events to an EHF with a cut kernel, is not part of this comparison.
- The gamma mixture is a two-parameter shape chosen because it matches the tau^4 term and decays without a plateau;
  it was tested on two profiles only, and against the smoothed MC.

## Sixth step (6-7 Dec 2026, CPU): the kernel of <Omega^2> in the shear rate, and the inversion on both routes

Gijs's answer to item 2 of the previous "Next" (6 Dec): implement both, moments against the CTE at all gates and whole
curves against the plain EHF at the shallowest gates, and compare; the EHF is also wanted later for geometries with
less multiple scattering (capillaries, forward-scattering error to deeper static layers; not started here).

Code: `cte_slab.py` / `cte_beam.py` (closing step split into `_hom` / `amps_grid`, results unchanged;
`BeamCTE.kernel_basis`), `cte_kernel.py` (basis of the shear rate, `--stage solve` and `--stage gates`),
`test_cte_kernel.py`, `test_cte_kernel_dz.py`, `test_cte_kernel_gates.py` (logs: results_cte/test_cte_kernel*.log),
`invert_cte.py` (fits and `--report`). Results: results_cte/kernel (per-gate kernels `gates_*.npz`, logs),
results_cte/invert (fits, tables_n48.md, tables_n32.md, invert_spline_n48.png, invert_param_n48.png, logs).
The raw solves per Laplace point and wavenumber (`k_*.npz`, 190 MB, 27 files) are not in git; a copy is in
`D:\users\Gijs\Flow\cte_kernel_solves\`. Everything on the CPU.

### The kernel

With light in along z and detection along -z a uniform velocity gives no Doppler frequency (the phase increments
K0 ds_x v of the collisions telescope), so Omega = -K0 Int s_x v'(z) dz along the path and <Omega^2> is a quadratic
form in the shear rate v'(z), not in v. With v' = Sum_l s_l H_l(z):

    G0(Z_g) <Omega^2>(Z_g) = s^T K(Z_g) s

- Basis H_l: 25 clamped cubic B-splines on 0..2000 um, interior knots 50, 100, 200, 300, ..., 1800, 1900, 1950 um.
  Largest projection error of v' / max |v'|: Poiseuille 1.8e-15, skew0.8 1.2e-15, skewexp 6.7e-5, blunt3 7.8e-4.
- Per Laplace variable and transverse wavenumber: K_kl = 2 K0^2 Int dz H_k psi^T a C G[H_l a C F0], with F0 the
  zeroth-order solution, G the solution operator, a = sqrt(1 - mu^2), C = cos phi (flow along k) or sin phi (flow
  across k; through the odd sector); the kernel is the mean of the two (isotropic lateral weight), symmetrised.
- The adjoint field psi is a forward solve: the stacked operator X obeys X^T = Lambda X Lambda^-1 with
  Lambda = diag(n_m w_i), n_0 = 2, n_m = 1, and is unchanged under mu -> -mu (J), so psi = Lambda J G[J Lambda^-1 d]
  with d the detection (exit along -z, exact backward phase function at the last collision).
- Cost: H_l is a scalar function of z, so Vinv (a C F0 / mu) and V^T (C^T a psi) are formed once per (p, k) and each
  basis function costs a recursion in mode amplitudes. Nine single-thread processes: shallow set N = 32 65 min,
  N = 48 3.0 h; deep set (two backdrops) N = 32 2.1 h.
- Per gate (`--stage gates`): the same chain as the fourth and fifth steps (integral over k with the weight
  exp(-rho^2 / w^2), w = 31.5 um, the beam's own; Bromwich inversion; centred bins; noise-floor mask 1e-4).
  Shallow set: 900 um slab, T = 8000, smoothing s = 50 um (25 um rms in depth), k to 0.16 /um, gates 100..750 um
  every 50 (bins +-25 um). Deep set: 2 mm slab, matched and static backdrop, T = 32000, s = 200 um, k to 0.08 /um,
  N = 32, gates 900..5900 um every 200 (bins +-100 um).

### Checks of the kernel

| check | result |
|---|---|
| `moments()` after the refactor against the stored run of 5 Dec (single thread) | <= 5.5e-13 (with 6 MKL threads up to 1e-7 at k = 0.016 /um, from rounding in the eigenmodes) |
| s^T K s against `moments()` per point of the Bromwich line, thin slab | 9e-8 to 1e-3 at the points that carry the result; factors at the high-frequency end of the line (see below) |
| the same, 2 mm slab, both backdrops, three profiles | <= 4.7e-3 at all tested points |
| per gate, grid dz = 10 against 2.5 um, k = 0, 0.0101, 0.0403 /um | kernel - moments <= 1.1e-4 of the k = 0 contribution (skewexp at 100 um; Poiseuille 5e-6); kernel dz 10 - 2.5: <= 4.8e-5 |
| per-gate kernel against the direct runs of the fifth step, shallow, N = 32, w = 31.5 um | Poiseuille <= 2.6e-5; skewexp <= 6e-5 to 500 um, up to 5e-3 at 600-700 um (the direct runs mask the wavenumbers per profile) |
| the same, deep set | Poiseuille <= 5e-7 (both backdrops); skewexp <= 1.4e-3 |
| asymmetry of K before symmetrising | 2e-5 to 2e-3 at the points that carry the result |

The high-frequency end of the Bromwich line: there the kernel's pairing quadrature in z and `moments()` differ by
factors, and `moments()` itself changes by 7-60 % between dz = 10 and 5 um. These points are suppressed by the
Gaussian window of the inversion, which is why the test was redone per gate (`test_cte_kernel_dz.py`): at gate level
dz = 10 um is converged to 1e-4. I first read the per-point numbers as a failure of the kernel; they are not.

Sensitivity of the per-gate kernel (model <Omega^2> at the true profiles, N = 32):

| change | shallow set | deep set |
|---|---|---|
| noise floor of the wavenumber mask 1e-5 or 3e-4 instead of 1e-4 | 0.1-0.5 % at 550-750 um, less above | <= 0.17 % (1e-5) |
| floor 1e-3 | +0.3 to +0.8 % from 300 um (cuts signal) | up to 0.8 % |
| half the range of k (0.08 instead of 0.16 /um; deep 0.04 instead of 0.08) | -0.5 % at 100 um, -1.5 % at 150-200 um, -0.7 % at 250, -0.3 % at 300, <= 0.1 % from 350 um | <= 0.13 % |
| k to 0.12 instead of 0.16 /um | -0.24 % at 100 um, -0.39 % at 150, -0.26 % at 200, -0.1 % at 250, <= 0.04 % from 300 um | |

So the range k <= 0.16 /um leaves an estimated 0.2 % (model low) at 150-200 um, by the ratio of the two steps; at
100 um the steps do not shrink (0.29 %, 0.24 %), so that gate is not converged in k either.

### The model at the true profiles against the gated MC (no fit, nothing adjusted)

Model <Omega^2> / MC per gate, means over the gates of each band (results_cte/invert/forward_n48.md per gate;
MC error 0.04-0.8 % per gate; shallow kernel N = 48, deep kernel N = 32, w = 31.5 um):

| case | 100 um | 150 | 200-400 | 450-750 | 900-1900 | 2100-2900 | 3100-3900 | 4100-5500 | largest deviation from 150 um |
|---|---|---|---|---|---|---|---|---|---|
| pois matched | 0.989 | 1.000 | 1.003 | 1.000 | 0.999 | 0.995 | 0.994 | 0.999 | 0.8 % |
| pois static | 0.992 | 1.001 | 1.003 | 1.000 | 0.999 | 0.994 | 0.991 | 0.994 | 1.3 % |
| skew0.8 matched | 0.992 | 1.001 | 1.003 | 1.003 | 1.003 | 0.992 | 0.995 | 0.998 | 1.3 % |
| skewexp matched | 0.988 | 1.000 | 1.005 | 1.008 | 1.001 | 0.992 | 0.998 | 0.996 | 1.4 % |
| skewexp static | 0.990 | 1.001 | 1.004 | 1.007 | 1.003 | 0.994 | 0.997 | 0.994 | 1.2 % |
| blunt3 matched | 0.989 | 0.999 | 1.002 | 1.002 | 1.001 | 0.996 | 0.995 | 0.995 | 1.0 % |
| blunt3 static | 0.990 | 1.001 | 1.004 | 1.003 | 1.001 | 0.992 | 0.989 | 0.998 | 1.4 % |

With the N = 32 shallow kernel the 100 um gate is 2.5-2.8 % low and the rest within 0.3 % of this table
(forward_n32.md). So the kernel model holds to 1.4 % at every gate from 150 um to 5.5 mm for seven cases, and is about
1 % low at 100 um (not converged in N and k there).

### Fits (invert_cte.py)

- Data per gate: q = <Omega^2> from the fit (1 - g) / tau^2 = q / 2 - c tau^2 over the lags with 1 - g < 0.08
  (g = Re G / G(0)), of the MC smoothed in depth as the kernel is and summed over centred bins; error from the eight
  groups. Gates to 5.5 mm (the smoothing needs MC data 0.35 mm beyond the bin; the run ends at 6 mm): 38 gates.
- Residuals in the rms frequency, (sqrt(q_model) - sqrt(q)) / sigma, sigma from the MC error and a relative model
  error eps = 1 % of q. The moment part needs no transport solve (a fit takes less than a second).
- Routes: `cte` (moments at all gates from 100 um); `ehf` (whole curves |g(tau)| at single MC gates every 25 um
  from 25 um to z_ehf against the plain EHF, EHFfast with the real phase function, noise = MC groups and a floor
  sigma_f in quadrature; moments from the gate at z_ehf down); `deep` (moments from 300 um down only).
- Profile bases: `param` (walls known, v = (1 - u^2)(a0 + a1 u + a2 u^2 + a3 u^3), K = 1..4) and `spline` (v' a
  clamped cubic B-spline with knots every 200 um, a subspace of the kernel's basis; v by integration from the near
  wall, v = 0 at the far wall eliminated as a linear constraint; 12 parameters; penalty lam = 1 on the second
  differences of the coefficients of v' in 1/s, times the knot spacing in mm).
- Levenberg-Marquardt, analytic Jacobian for the moments. Five starts (skewed parabolas, amplitude by a line
  search) and the previous K; each start fitted on the moments, the best one on the full objective. The sign of v
  is free and set to v > 0 below the near wall.
- Scores: median (rms) of v_est - v_true in % of v_max per band 0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm. All tables:
  results_cte/invert/tables_n48.md (N = 48 shallow kernel; tables_n32.md the same with N = 32).

Gated MC, spline basis, gates to 5.5 mm (chi2 / n of the fit, of the true profile):

| case | cte: moments at all gates | ehf: curves to 300 um, floor 0.005 | ehf: curves to 200 um, floor 0.02 | deep: moments from 300 um |
|---|---|---|---|---|
| pois matched | +0.1 (0.1), +0.2 (0.2), +0.2 (0.5), -0.1 (0.9); 0.06, 0.16 | -0.3 (0.7), +0.2 (0.8), -8.3 (8.0), -7.7 (7.5); 3.99, 5.90 | +0.0 (0.1), +0.1 (0.2), -2.2 (2.6), -2.1 (2.6); 0.19, 0.24 | +0.3 (0.3), +0.3 (0.3), +0.2 (0.6), -0.0 (0.8) |
| skew0.8 matched | +0.1 (0.2), -0.2 (0.4), -2.0 (1.9), +0.1 (1.1); 0.11, 0.27 | -0.4 (0.9), -1.2 (2.8), -6.1 (5.7), -3.6 (3.8); 2.84, 4.96 | +0.0 (0.1), -0.3 (0.9), -2.7 (2.6), -0.8 (1.2); 0.19, 0.25 | +0.7 (0.8), +0.3 (0.4), -1.4 (1.4), +0.6 (1.1) |
| skewexp matched | +0.3 (0.4), +0.1 (0.1), -0.9 (0.8), +0.6 (0.8); 0.14, 0.40 | +0.6 (0.9), -2.0 (1.8), -1.5 (1.6), -1.4 (1.2); 1.26, 2.44 | +0.2 (0.3), +0.1 (0.2), -0.9 (0.9), +0.5 (0.7); 0.14, 0.20 | -0.4 (0.4), -0.6 (0.6), -1.6 (1.5), -0.0 (0.8) |
| blunt3 matched | +0.2 (0.2), +0.1 (0.2), -0.8 (1.3), -2.3 (2.1); 0.04, 0.18 | -0.2 (0.8), +0.2 (0.9), -12.3 (11.9), -12.3 (11.7); 3.07, 4.85 | +0.1 (0.1), +0.2 (0.2), -2.8 (3.3), -4.5 (4.3); 0.18, 0.23 | +0.9 (1.0), +0.9 (1.0), -0.1 (1.0), -1.4 (1.4) |
| pois static | +0.1 (0.1), +0.1 (0.1), +0.1 (0.2), -1.4 (1.3); 0.04, 0.31 | -0.4 (0.7), -0.0 (0.8), -4.4 (4.4), -9.0 (8.8); 3.92, 5.94 | -0.0 (0.1), +0.0 (0.2), -0.5 (0.6), -2.4 (2.4); 0.19, 0.27 | +0.4 (0.4), +0.4 (0.4), +0.1 (0.3), -1.3 (1.2) |
| skewexp static | +0.3 (0.3), +0.5 (0.5), -0.4 (0.4), +0.2 (0.2); 0.13, 0.37 | +0.6 (0.9), -1.8 (1.6), -1.2 (1.3), -2.2 (2.3); 1.26, 2.44 | +0.2 (0.2), +0.5 (0.6), -0.4 (0.4), +0.1 (0.1); 0.14, 0.20 | -0.1 (0.2), +0.2 (0.3), -0.7 (0.6), -0.4 (0.4) |
| blunt3 static | +0.1 (0.2), +0.2 (0.2), -0.4 (0.6), -3.2 (3.2); 0.05, 0.34 | -0.3 (0.8), +0.0 (0.4), -2.6 (2.6), -8.1 (8.0); 2.96, 4.98 | +0.1 (0.1), +0.1 (0.1), -0.6 (0.7), -3.6 (3.6); 0.18, 0.26 | +1.0 (1.0), +1.0 (1.0), -0.3 (0.8), -3.1 (3.0) |

Mean |median| (mean rms) per band over the seven cases:

| data | route, variant | basis | gates to | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 | worst band median |
|---|---|---|---|---|---|---|---|---|
| MC | cte | spl200 | 5.5 mm | 0.2 (0.2) | 0.2 (0.3) | 0.7 (0.8) | 1.1 (1.4) | -3.2 (blunt3 static, 1.5-2 mm) |
| MC | cte, first gate 150 um | spl200 | 5.5 | 0.1 (0.1) | 0.2 (0.2) | 0.7 (0.8) | 1.1 (1.4) | -3.2 |
| MC | cte, N = 32 shallow kernel | spl200 | 5.5 | 0.5 (0.6) | 0.5 (0.5) | 0.5 (0.7) | 1.2 (1.4) | -3.2 |
| MC | cte, eps = 0.3 % | spl200 | 5.5 | 0.2 (0.2) | 0.2 (0.3) | 0.6 (0.7) | 1.1 (1.5) | -3.6 |
| MC | cte, knots every 100 um | spl100 | 5.5 | 0.4 (0.4) | 0.6 (0.7) | 1.1 (1.2) | 1.5 (2.3) | -3.8 |
| MC | cte | spl200 | 3 mm | 0.2 (0.2) | 0.2 (0.2) | 0.7 (0.7) | 0.9 (1.0) | -2.1 |
| MC | cte | spl200 | 2 mm | 0.2 (0.2) | 0.2 (0.3) | 0.8 (0.8) | 0.6 (0.9) | -1.8 |
| MC | cte | spl200 | 0.75 mm | 0.2 (0.2) | 0.2 (0.7) | 5.8 (6.2) | 8.6 (7.9) | -21.6 |
| MC | deep | spl200 | 5.5 | 0.5 (0.6) | 0.5 (0.6) | 0.6 (0.9) | 1.0 (1.3) | -3.1 |
| MC | ehf, z_ehf 300 um, floor 0.005 | spl200 | 5.5 | 0.4 (0.8) | 0.8 (1.3) | 5.2 (5.1) | 6.3 (6.2) | -12.3 |
| MC | ehf, z_ehf 200 um, floor 0.005 | spl200 | 5.5 | 0.3 (0.6) | 0.6 (1.0) | 4.3 (4.1) | 5.3 (5.2) | -10.0 |
| MC | ehf, z_ehf 150 um, floor 0.005 | spl200 | 5.5 | 0.3 (0.5) | 0.5 (1.1) | 5.3 (5.0) | 5.9 (5.8) | -12.6 |
| MC | ehf, z_ehf 300 um, floor 0.01 | spl200 | 5.5 | 0.2 (0.7) | 0.6 (0.7) | 1.8 (1.9) | 2.3 (2.5) | -3.4 |
| MC | ehf, z_ehf 300 um, floor 0.02 | spl200 | 5.5 | 0.1 (0.5) | 0.3 (0.3) | 1.2 (1.3) | 1.5 (1.7) | -3.4 |
| MC | ehf, z_ehf 200 um, floor 0.01 | spl200 | 5.5 | 0.1 (0.3) | 0.3 (0.6) | 2.4 (2.4) | 3.1 (3.1) | -6.0 |
| MC | ehf, z_ehf 200 um, floor 0.02 | spl200 | 5.5 | 0.1 (0.2) | 0.2 (0.3) | 1.5 (1.6) | 2.0 (2.1) | -4.5 |
| exact | cte | spl200 | 5.5 | 0.0 (0.0) | 0.0 (0.1) | 0.3 (0.3) | 0.4 (0.4) | -2.1 (blunt3 matched) |
| exact | ehf | spl200 | 5.5 | 0.0 (0.0) | 0.0 (0.0) | 0.3 (0.3) | 0.4 (0.4) | -2.1 |
| exact | deep | spl200 | 5.5 | 0.5 (0.5) | 0.5 (0.5) | 0.3 (0.4) | 0.4 (0.5) | -1.1 |
| noisy | cte | spl200 | 5.5 | 0.0 (0.0) | 0.0 (0.1) | 0.5 (0.6) | 0.6 (0.6) | -2.7 |
| MC | cte | K4 | 5.5 | 0.5 (0.6) | 2.6 (2.5) | 2.2 (2.5) | 4.2 (4.2) | -9.3 (skewexp static) |
| MC | ehf, z_ehf 300 um, floor 0.005 | K4 | 5.5 | 1.7 (1.8) | 3.2 (3.5) | 4.0 (4.4) | 5.9 (5.9) | -11.6 |

Parametric family, profiles inside the family, gated MC (cte / ehf with z_ehf 300 um and floor 0.005 / ehf with
z_ehf 200 um and floor 0.02):

| case, K | cte | ehf, floor 0.005 | ehf, 200 um, floor 0.02 |
|---|---|---|---|
| pois matched, K = 1 | +0.0, +0.1, +0.1, +0.0 | -0.5, -1.1, -1.1, -0.5 | +0.0, +0.0, +0.0, +0.0 |
| pois static, K = 1 | +0.1, +0.1, +0.1, +0.1 | -0.5, -1.0, -1.0, -0.5 | +0.0, +0.1, +0.1, +0.0 |
| skew0.8 matched, K = 2 | +0.1, -0.2, -0.6, -0.5 | -1.3, +0.7, +4.7, +4.0 | +0.0, -0.1, -0.2, -0.1 |

Outside the family K = 4 leaves up to 9 % (skewexp) and up to 7 % (blunt3) in every route: the family error, as in
the kernel_param tests of results_kernel/param. The spline has no such error.

### The smoothness penalty is doing real work: two branches of the shear rate

Without the penalty the spline fits of the moments end, for some cases, at a profile that is wrong by tens of % in
the far half and fits the data as well as the right one (cte, N = 48, data chi2 of 38 gates; v_est - v_true in % of
v_max at 1.3 / 1.5 / 1.7 / 1.9 mm):

| case | lam = 0 | lam = 0.01 | lam = 1 | the true profile itself |
|---|---|---|---|---|
| skew0.8 matched | chi2 2.27: +58, +96, +144, +114 | 2.55: +56, +103, +137, +106 | 3.96: -2, -2, -0, +1 | 10.3 |
| skewexp matched | 1.76: +81, +105, +139, +139 | 2.07: +0, -1, -1, +4 | 2.19: -1, -1, +0, +1 | 15.1 |
| pois matched | 1.93: +8, +11, +1, +11 | 2.01: +4, +2, -0, +4 | 2.16: -0, -1, -1, +1 | 6.1 |

Mean |median| per band over the seven cases against lam (spl200, cte):

| lam | gates to 5.5 mm | gates to 2 mm |
|---|---|---|
| 0 | 0.2, 1.3, 20.7, 38.2 | 0.2, 2.0, 27.8, 68.4 |
| 0.01 | 0.2, 0.3, 7.6, 19.0 | 0.2, 1.2, 11.2, 18.5 |
| 0.1 | 0.2, 0.3, 0.6, 1.1 | 0.2, 0.3, 0.6, 1.3 |
| 1 (default) | 0.2, 0.2, 0.7, 1.1 | 0.2, 0.2, 0.8, 0.6 |
| 10 | 0.2, 0.2, 1.1, 1.3 | 0.2, 0.3, 1.8, 2.9 |

What happens: <Omega^2> is quadratic in v', so going down the gates each new depth interval's shear rate is the
root of a quadratic, and there are two. The roots meet where v' = 0, at the velocity maximum, and a fit can pass
onto the other branch there: the profile then keeps rising beyond the maximum (at a lower slope than the mirror
image, because the cross terms between the near and the far half are not small: flipping the sign of v' beyond the
maximum at fixed |v'| raises <Omega^2> by 10-14 % for Poiseuille, 3-6 % for blunt3 and 20-40 % for the skewed
profiles at the gates below the channel) and falls to zero in the last knot interval at the wall. The moments do not tell the two
apart at the 1 % level of the model error; the wrong branch has a kink of v' at the maximum and a steep fall at the
wall, which is what the penalty on the second differences of v' rejects. With lam from 0.1 to 10 (two decades) the
right branch has the lower objective in all 14 fits, and the multi-start finds both (e.g. skew0.8 matched at
lam = 1: 4.3 against 15.2). The parametric family cannot represent the wrong branch well; its K = 3 fits of skewexp
are its attempt (+80 to +100 % at the far wall).

This is a property of the moments, not of this code: any fit of |g| at small lag has it, and it needs prior
knowledge (smooth profile, one maximum, v = 0 at both walls) or a quantity that is odd in v.

### Reading

1. Moments against the CTE kernel recover all seven profiles from the gated MC: mean |median| error 0.2 % of v_max
   in the first millimetre, 0.7 % at 1-1.5 mm, 1.1 % at 1.5-2 mm; worst band -3.2 % (blunt3, static backdrop, far
   wall). No chains, no adjusted parameter, a fit in under a second once the kernel exists. The chi2 / n of the true
   profile is 0.16-0.40 with eps = 1 %, 2.2 with eps = 0.3 %: the model-MC difference is about 0.5 % rms, structured
   in depth, and larger than the MC's statistical error.
2. The errors of the MC fits are systematic, not noise: with the model's own data plus the MC's noise the same
   fits give 0.0, 0.0, 0.5, 0.6 %. The exact-model test itself leaves 0.3-0.4 % in the far half (the penalty, and
   for blunt3 the 200 um knots: -2.1 % at the far wall with the matched backdrop).
3. A-line depth: gates to 2 mm do as well as gates to 5.5 mm (0.2, 0.2, 0.8, 0.6) as long as the penalty is on;
   the formal sigma of the last half millimetre without deep gates is 8-19 % of v_max against 2-7 % with them, so with gates to
   2 mm the far half rests on the penalty and the wall condition more than on data. Gates to 0.75 mm leave the far
   half undetermined (6-9 %), the near half within 0.2 %.
4. What the shallow gates add: little to the errors (deep-only: 0.5, 0.5, 0.6, 1.0 against 0.2, 0.2, 0.7, 1.1), a
   lot to the formal precision of the first 0.5 mm (sigma 0.2-0.4 % against 1.9-2.7 %). The 100 um gate, 1 % low in
   the model, costs 0.1 % (first gate at 150 um: 0.1, 0.2, 0.7, 1.1).
5. The hybrid route (EHF curves at the shallowest gates): with the MC's own noise as weights (floor 0.005) the
   EHF's model error at 100-300 um (1-6 % high in the 1/e rate, fifth step) dominates the objective (chi2 / n of the
   true profile 2.4-5.9 with 312 curve points against 34 moments) and is paid for in the far half, which the data
   determine least: -4 to -12 % at 1-2 mm for Poiseuille and blunt3. The first 0.5 mm is within 0.3-0.6 % in the
   median but 0.7-0.9 % rms (a ripple of +-1 % over the EHF gates). With a floor that covers the EHF's model error
   (0.02, chi2 / n of the true profile 0.20-0.27) and curves to 200 um the hybrid gives 0.1, 0.2, 1.5, 2.0: the
   near half as good as the moments, the far half about twice worse. In the family, K = 1 or 2: 0.0-0.2 % with that
   floor, 0.5-1.3 % low at 0-1 mm (and +4-5 % in the far half for skew0.8) with the floor 0.005.
6. So for blood in this geometry the moments against the CTE are the better model at every gate from 150 um, and
   the EHF is not needed at the shallow gates; what it offers is the gates above 100 um (25-75 um), which the
   kernel does not reach, and whole curves rather than one number per gate. The route is in place and tested
   (exact-model test 0.0, 0.0, 0.3, 0.4) for the geometries with less multiple scattering that Gijs has in mind.

### Own errors in this step

- The first spline basis took v as a cubic spline; its derivative (quadratic, C1) is not in the cubic C2 basis of
  the kernel (projection errors 4-31 %). Fixed by making v' the spline and v its integral.
- I read the per-point differences between kernel and `moments()` at the high-frequency end of the Bromwich line as
  a failure (see above); the gate-level test showed they do not matter.
- The first multi-start-free runs ended on the wrong branch for skewexp matched (+70 to +110 % in the far half,
  chi2 / n 1.17 against 0.57 for the true profile) and I had the sign convention on the sum of v over the channel,
  which picked mirrored solutions; the convention is now the mean of v over the first 300 um.
- My notes of the first runs had the hybrid's moments start at 350 um; they start at the gate at z_ehf (300 um), so
  that gate enters both blocks.

### Caveats

- The walls (0 and 2 mm) and v = 0 at both are assumed known in both bases; mu_s and the phase function are those
  of the MC. One medium (blood, GK alpha 0.49, 35 /mm), one beam, one channel.
- The far half is selected by the smoothness penalty between two branches (previous subsection); lam = 0.1-10 all
  work here, but the profiles tested are all smooth with one maximum.
- Neighbouring gate bins overlap through the depth smoothing (25 um rms shallow, 100 um deep) and are treated as
  independent; chi2 / n is therefore not a calibrated statistic, and eps = 1 % is a chosen model error.
- Kernel numerics: 100 um gate not converged in N and k (1 % low); noise-floor mask +-0.3 % at 550-750 um; range of
  k 0.2 % low at 150-200 um; deep set N = 32 only (the fourth step found N = 32, 48, 64 to agree to 6e-5 from
  0.5 mm for the moments).
- The beam transit term 2 v^2 / w^2 is not in the model: <= 0.4 % of <Omega^2> at 100-300 um, 0.05 % at 1 mm here;
  it would matter where the shear is low.
- Only the second moment is used. The fourth moment's kernel (kurtosis, for whole curves by the gamma-mixture
  closure) is not built; it is quartic in v'.
- The EHF block uses nfine = 10 (0.2 s per evaluation); the fifth step found nfine = 80 necessary for small-lag
  moments of the EHF, not for its curves.

## Next

1. g(tau) itself, not only its curvature: the fourth moment's kernel (quartic in v') for the gamma-mixture closure,
   or the correlation transfer at finite lag (the phase function kernel times exp(i q . v tau), coupled azimuthal
   orders as at a transverse wavenumber). The moments use the lags with 1 - g < 0.08 only; the rest of each curve
   is unused so far.
2. A quantity that tells the two branches of the shear rate apart without a prior (odd in v, or the transit term).
3. mu_s other than 35 /mm and the two-layer case (mu_2 below the channel): the eigenmode solver takes them without
   change of method, and the kernel then depends on mu_1, mu_2 (to fit them, a small grid of kernels). This is
   where the paused kernel-mu thread of model C would continue.
4. Unknown walls (the knots and the wall condition assume 0 and 2 mm).
5. The EHF route for geometries with less multiple scattering (capillaries, forward-scattering error to deeper
   static layers), when Gijs gets to them.
