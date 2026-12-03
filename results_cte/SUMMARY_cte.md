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
| G0 from last collisions against the flux at the top | 1.2e-5 (blood run: 7.5e-7 at 1-12 mm) |
| exactly two collisions against direct quadrature (N 128, step 0.5 um) | G0 4e-6, M2 2e-7, M4 4e-7; fourth order in the step |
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

- Broad detection only. The path-length gate is in it (Z_g = l / 2n); the selection of light returning to the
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

## Next

1. A test that needs no new runs: the k = 0 moments for light leaving along z at l = 2 n Z_g, against the per-gate
   Doppler moments of model C's libraries and the gated MC. It measures how much the lateral selection by the beam
   changes the Doppler statistics, and so how far a factorised model (deterministic shear moments times a beam part
   from the EHF / model A) can go.
2. The kernel K(l) in the parametric basis of section 12a on the blood slab, for other channel depths and
   backdrops (minutes each at N = 32-64).
3. The narrow beam: lateral moments by the same expansion in the transverse wavenumber, or the full problem in
   azimuthal orders.
