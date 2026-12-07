# Other channel widths and backdrops: what the existing runs say (7 Dec 2026, CPU)

Gijs's question (7 Dec): fit the velocity profile in other geometries with minimal precomputation; channel width D
continuous from 0.5 to 3 mm, backdrop mu_s 2-15 /mm (the attenuation measured by OCT with a Lambert-Beer model), both
available as inputs. Gridded library, free parameters with a prior, or a parametrisation?

Checks here use only the existing gated MC runs and the per-gate kernels of the sixth step (no new solves).
Code: `check_backdrop_gates.py` (log: backdrop_gates.log), `invert_cte_width.py` (log: width_first.log).

## 1. Gates above the far wall see neither the width nor the backdrop

A path of length L = 2 n Z_g cannot reach deeper than Z_g. So the kernel of a gate with Z_g < D is the kernel of a
blood half-space; D enters only through the profile (v' = 0 beyond D), the backdrop not at all.

- MC, Poiseuille, 2 mm channel, <Omega^2> per gate with a static backdrop of 35 /mm and of 17.5 /mm against the run
  without backdrop ("matched"): equal within 0.3 % at every gate from 100 to 2300 um (MC error 0.1-0.3 % per run), except
  the 1700 um gate for 17.5 /mm (-0.45 %, 1.6 sigma of the two runs). Beyond the wall the backdrop adds 1.6 % (35 /mm)
  or 0.9 % (17.5 /mm) at 2.5 mm, 9 % or 5 % at 3.1 mm and 24-25 % or 16-18 % at 5-6 mm.
- The per-gate kernel of the 900 um slab (N = 48) at the true profile of the 1 mm channel (Poiseuille, 10 mm/s) against
  that channel's MC: 0.2-0.5 % high at 200-600 um, 0.8-1.0 % high at 650-750 um, 1.2 % low at 100 um, 0.0 % at 150 um
  (MC error 0.05-0.2 %). For the 2 mm channel the same kernel is within 0.4 % at 150-750 um. The 0.9 % at 650-750 um
  of the 1 mm channel is five MC sigma and not explained.

## 2. Fit of the 1 mm channel from its gates above the wall, width as an input

`invert_cte_width.py`: spline of v' on [0, D] with D / 10 knot spacing, v(0) = v(D) = 0, moments of the gates
100..750 um (14 gates; the thin-slab kernel has no deeper ones), multi-start as in invert_cte.py. Errors: median (rms)
of v_est - v_true in % of v_max per quarter of the channel.

| data | lam | 0-0.25 D | 0.25-0.5 D | 0.5-0.75 D | 0.75-1 D |
|---|---|---|---|---|---|
| gated MC, D = 1 mm | 0.1 | +0.3 (0.3) | +0.2 (0.2) | -1.0 (1.6) | -3.4 (3.0) |
| gated MC | 1 | +0.3 (0.3) | +0.2 (0.2) | -0.6 (0.8) | -1.5 (1.3) |
| gated MC | 10 | +0.2 (0.2) | +0.1 (0.1) | -0.5 (0.6) | -0.8 (0.7) |
| model's own data + MC noise, rms over 20 seeds | 0.1 | 0.0 | 0.0 | 0.9 | 2.4 |
| the same | 1 | 0.0 | 0.0 | 0.2 | 0.4 |

The last quarter has no gate (750 um is the deepest) and rests on the wall condition and the penalty.

Wrong width in the fit (gated MC, lam = 1; in brackets the model's own data): the first half does not move
(+0.3, +0.2), the third quarter by at most 0.6, the last quarter by -10.7 (-9.8) at D - 50 um, -6.0 (-4.8) at
D - 25 um, +2.6 (+4.2) at D + 25 um, +5.8 (+7.5) at D + 50 um. This is the displaced wall itself (v'(D) dD =
4 v_max dD / D at the wall), not an error that spreads.

0.5 mm channel, model's own data with the MC's relative noise (no MC run at this width; gates 100..450 um, 5 knot
intervals): Poiseuille 0.1 %, skew0.5 0.2-0.4 %, blunt3 0.6-1.3 % at lam 0.1-1; lam = 10 biases blunt3 by 2-5 %.

## 3. The backdrop below the wall: a fraction of the signal, with a moment that hardly depends on mu_2

The paths of the run without backdrop are those of the static run that never enter the backdrop, so exactly
G0_s = G0_m + G0_b and G0_s q_s = G0_m q_m + G0_b q_b (q = <Omega^2>; s static, m matched, b the part that visited
the backdrop). From the two static MC runs (backdrop with the blood's phase function):

| gate (um) | f_b = G0_b / G0_s, 35 /mm | 17.5 /mm | q_b / q_m, 35 /mm | 17.5 /mm |
|---|---|---|---|---|
| 2900 | 0.093 | 0.046 | 1.67 | 1.67 |
| 3500 | 0.213 | 0.114 | 1.63 | 1.70 |
| 4100 | 0.326 | 0.200 | 1.58 | 1.62 |
| 4900 | 0.468 | 0.330 | 1.50 | 1.48 |
| 5900 | 0.616 | 0.482 | 1.39 | 1.35 |

So halving mu_2 halves the backdrop's share of the signal near the wall, and leaves the Doppler moment of that share
within 1-5 % (noisier where f_b is small). Two values of mu_2 and one phase function only: a hypothesis for 2-15 /mm
and a tissue phase function, not a result.

Decay of G(0) below the channel in these runs (Lambert-Beer rate, confocal factor removed): 0.27-0.08 /mm (35 /mm)
and 0.32-0.12 /mm (17.5 /mm) from 2.2 to 5.5 mm, against mu_s (1 - g) = 1.4 and 0.7 /mm: behind 2 mm of blood the
light is diffuse and the decay says little about mu_2. The attenuation of a wall measured elsewhere (not through
blood) is a different quantity, and its relation to mu_s depends on the wall's phase function.

## Own errors

- The smoothness penalty of invert_cte.py (plain second differences of the spline coefficients of v') is not zero for
  a linear shear rate, because the end coefficients of a clamped spline are not equally spaced. At 2 mm with 200 um
  knots this may contribute to the 0.3-0.4 % far-half bias with exact data (not checked); at D = 0.5 mm it biased
  Poiseuille by 0.3-1.2 %.
  invert_cte_width.py uses second divided differences at the Greville abscissae (zero for linear v'; `--pen plain`
  for the old form). invert_cte.py is unchanged, its tables stand as computed.
- The penalty weight is not yet scaled with D and v_max, so lam = 1 means a different strength at each width.

## Caveats

- One MC run at another width (1 mm, Poiseuille), none at 0.5 or 3 mm, none with a tissue phase function below.
- Gates only to 750 um: the 1 mm test has no gate in its last quarter, and widths above 0.9 mm cannot use more.
- The kernel's basis has its knots on a fixed grid; the profile's knots must lie on it (D / 10 for D = 1 mm, D / 5 for
  0.5 mm). A width that is not a multiple of the grid needs a kernel on a basis that does not know D.
- Blood itself fixed: 35 /mm, GK alpha 0.49 (g = 0.96), as in all runs.

## Next (proposed, not started)

One kernel of a blood slab of 3 mm (plus margin), on a fine fixed basis in depth, with gates every 50 um to 3 mm:
that covers every width from 0.5 to 3 mm and every backdrop for the gates above the wall, with D an input. The gates
below the wall then enter, if wanted, through the split of section 3 (a second kernel per width for the part that
visited the backdrop, weighted with the measured intensity excess), which needs two-layer solves and MC runs with a
tissue backdrop to test.
