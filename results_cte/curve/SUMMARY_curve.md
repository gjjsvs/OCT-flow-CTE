# Whole curves g(Z_g, tau): correlation transfer at finite lag, and a model for fits at large decorrelation

7-8 Dec 2026 (Claude). Seventh step of the correlation transfer (models doc section 12b). Question: fast (coronary)
flows put the measured lags at moderate to large decorrelation, where the second moment <Omega^2> of the Doppler
frequency no longer describes the curve. This step builds the model of the whole curve and tests fits with it.

Symbols as in CLAUDE.md. y = <Omega^2> tau^2 / 2. All curves are at the MC's v_max = 5 mm/s; G depends on v and tau
through v tau only, so a flow F times faster at A-line rate f_A has the same curves at the lags n dtau, dtau = F / f_A
(v_max / f_A = 5 mm/s x dtau: 67 us is 0.33 um per A-line, e.g. 0.5 m/s at 1.5 MHz).

## 1. What the gated MC says about closures on the second moment (curve_shape_mc.py -> shape_mc.md)

- Gaussian closure exp(-y): the lag at g = 0.5 is 22 % short at 100 um, 9 % at 300 um, about 1 % from 0.75 mm for
  Poiseuille, but 11 % short at 0.5-0.75 mm for skewexp.
- Gamma closure (1 + c y)^(-1/c) with c fitted per gate reproduces the crossing lags within 0.3 % from 0.75 mm for
  Poiseuille and about 1 % for the skewed profiles, 1.5-3 % at 0.3-0.5 mm, 2-4 % at 150-200 um. c is nearly the same for
  all profiles up to 200 um (1.4 / 0.85 / 0.70 at 100 / 150 / 200 um), but depends on the profile between 0.3 and 1.5 mm
  (500 um: 0.15 Poiseuille, 0.63 skewexp); c = (kurtosis - 3) / 3 only from about 0.7 mm.
- So a model of the whole curve needs more than the second moment and a universal shape.

## 2. The exact model: correlation transfer at finite lag (cte_curve.py, test_cte_curve.py)

The transport equation at lag tau has the extra term -i tau R, R = -K0 v'(z) mu sin(theta) cos(phi' + phi_k) (the rate
of change of the Doppler frequency along a path). With G the solution operator at tau = 0 and A = G R the field is
F(tau) = (1 - i tau A)^-1 F0 = Sum_n (i tau)^n A^n F0 (the detected part of A^n F0 is G0 <Omega^n> / n!). `CurveCTE`
solves it in the Krylov space of A and F0 (Arnoldi, minimal residual, one space for all lags), one transport solve of
`BeamCTE` per Krylov vector and azimuthal sector, per Laplace variable p, transverse wavenumber k and direction
phi_k of k relative to the flow; the mean over phi_k is a midpoint rule on a quarter turn of [G(tau) + G(-tau)] / 2.

Checks (test_cte_curve.log, N = 16): second and fourth moments from the series equal BeamCTE.moments to 1e-14; the
Krylov solution equals the series at small lags (3e-6 at y = 0.12); residual 1.4e-5 with 16 vectors and 1.4e-8 with 24
at lags to 0.24 ms; two directions of k give the mean to 2e-7; the second moment read from the Krylov matrix equals
BeamCTE.moments to 1e-14.

Own errors found on the way: (a) the first version averaged over a quarter turn of phi_k without the tau -> -tau
partner; at k > 0 the odd orders in tau do not vanish at a single direction (they cancel between phi_k and pi - phi_k),
found by the first run of the test; (b) the Krylov tolerance 1e-5 is not enough where the Laplace inversion amplifies
(factor exp(12 L / T) with the path length L and the Bromwich period T): with tolerance 1e-5 and T = 8000 um the Poiseuille curves
at 1.7-2.3 mm came out at g = -0.006 .. -0.022 at 0.35 ms, where the MC is at 0 (amplification about 1000 at L = 4600 um);
with 1e-8 they are 0.001 / 0.000 / 0.000 / 0.000 and the crossing lags are unchanged to 0.01 % (curve_mid_N20_dz20.md
against curve_mid_N20_dz20t8.md). The N = 32 runs of section 3 were made with 1e-5 and not redone: the deep set
(T = 32000 um) shows the artefact only beyond 4.9 mm at its last lag (g = -0.001 .. -0.012), the shallow set at
550-750 um at 0.73 ms (-0.002 .. -0.004). The lean sets and the outer iteration use 1e-8. (c) A syntax error in
run_cte_curve.py (an unescaped quote in a help text) was committed in b146958 and repaired in f160dbb; the solve running
at the time had loaded the file before the edit.

Cost: the number of Krylov vectors grows linearly with the largest lag (about 16 at 0.24 ms, 24 at 0.35 ms, 36-48 at
0.73 ms, about 100 at 1.5 ms). Two directions of k suffice. Wall time with 11 single-thread
processes: deep set (N = 32, 174 Laplace points, 27 wavenumbers, lags to 0.24 ms) 3 h 20 min for two profiles, about
18 core-hours per profile; shallow set (N = 32, 30 wavenumbers to 0.16 /um, lags to 0.73 ms) 6.2 h for two profiles,
about 34 core-hours per profile. Lean sets for the outer iteration, one profile, lags to 0.35 ms, tolerance 1e-8:
`slean` (900 um slab, N = 24, cells 10 um, T = 3200 um, 71 Laplace points) 36 min, `mid` (2 mm slab, N = 20, cells 20 um,
T = 8000 um, 45 points, gates 0.9-2.3 mm) 19 min: 10 core-hours per profile for the gates 100 um - 2.3 mm.

## 3. Against the gated MC (run_cte_curve.py -> curve_deep_N32.md, curve_shallow_N32.md, curves.png)

Deep gates (2 mm slab, N = 32, k to 0.08 /um, lags to 0.24 ms, tolerance 1e-5), lag at which g crosses a level, CTE / MC - 1:

| gates | Poiseuille, levels 0.9-0.3 | level 0.1 | skewexp, levels 0.9-0.3 | level 0.1 |
|---|---|---|---|---|
| 0.9-1.5 mm | -0.08 .. +0.00 % | -0.13 .. -0.10 % | -0.54 .. +0.34 % | not reached |
| 1.7-2.3 mm | -0.21 .. +0.29 % | -0.76 .. +0.03 % | +0.22 .. +0.67 % | +0.80 .. +1.00 % |
| 2.5-3.9 mm | +0.19 .. +0.41 % | -0.31 .. +0.54 % | -0.30 .. +0.57 % | -0.10 .. +1.03 % |
| 4.1-5.9 mm | -0.24 .. +0.47 % | -0.16 .. +1.17 % | -0.52 .. +0.53 % | -0.79 .. +0.75 % |

(MC scatter of the crossing at 0.5: 0.04-0.14 % to 2.3 mm, 0.1-0.5 % below.)

Largest |g_CTE - g_MC|: 0.0005-0.004 to 4 mm (1-5 MC standard errors), 0.002-0.012 below (Poiseuille beyond 5 mm at
the last lag: the tolerance, see 2b).

Shallow gates (900 um slab, N = 32, k to 0.16 /um, lags to 0.73 ms, up to 36 Krylov vectors, tolerance 1e-5):

| gates | Poiseuille, levels 0.9-0.5 | level 0.3 | level 0.1 | skewexp, levels 0.9-0.5 | level 0.3 | level 0.1 |
|---|---|---|---|---|---|---|
| 100 um | +1.6 % (0.9 only) | - | - | +1.7 / +2.3 % (0.9 / 0.7) | - | - |
| 150-250 um | -0.41 .. -0.12 % | - | - | -0.64 .. -0.12 % | -1.5 .. -1.4 % | - |
| 300-500 um | -0.30 .. -0.07 % | -0.58 .. -0.15 % | -1.7 .. -0.6 % | -0.49 .. -0.27 % | -1.3 .. -0.6 % | -3.3 .. -2.0 % |
| 550-750 um | -0.12 .. +0.14 % | -0.21 .. +0.13 % | -0.5 .. +0.3 % | -0.66 .. -0.17 % | -0.75 .. -0.27 % | -1.8 .. -0.7 % |

(Levels not listed are not reached within 0.73 ms.) Largest |g_CTE - g_MC|: 0.0005-0.007 (Poiseuille), 0.004-0.012
(skewexp), at the longest lags. The 100 um gate is the known limit of N = 32 there (the kernel uses N = 48; this run's
second moment is 1.6 % below the kernel's at 100 um and within 0.26 % from 150 um).

The low levels at the shallow gates are the least converged part: 1-3 % in the lag at levels 0.3-0.1 at 150-500 um
for skewexp (Poiseuille up to 1.7 %), many MC standard errors. In the skewexp run 2.9 % of the points (p, k) did not
reach the tolerance within 36 vectors (largest residual 5.3e-4). A rerun with 48 vectors and tolerance 1e-8 on the lean
shallow set (curve_slean_N24_sk8.md: largest residual 2.2e-6, 23 core-hours) does not close the gap: its curves are
further from the MC at these levels (level 0.3: -3.4 % at 200 um; level 0.1: -5.6 / -4.6 / -3.8 % at 300 / 350 / 400 um),
and its shape function differs from the N = 32 run's by 1-4 % in y at g = 0.3-0.1 at 200-350 um while agreeing within
0.6 % from 450 um. So the truncated Krylov space is not the cause. Not separated: the angular resolution (N = 24 is
further off than N = 32; the second moment needed N = 48 at 100-200 um), the other lean settings, or the model of the
beam as a lateral Gaussian weight, which was validated on the second moment only. An N = 48 shallow run would tell
(about 10 h on 11 cores); not done. The fits use these gates mostly at g above 0.3.

The Gaussian closure on the same second moment gives a half-decay lag that is 12-17 % short at 150-750 um and still
2 % short at 2 mm for skewexp; for Poiseuille 12 % short at 250 um and within about 1 % from 0.5 mm (curves.png, middle
panel).

## 4. A model for fits: shape from a reference curve, rate from the kernel (curve_model.py)

g(Z, tau; v) = Phi_Z(y), y = <Omega^2>(Z; v) tau^2 / 2, with <Omega^2> = s^T K(Z) s / G0 from the kernel of the sixth step
(quadratic in the shear rate, any profile) and Phi_Z the curve of a reference profile as a function of y (monotone
interpolation of ln(-ln g) against ln y). Exact for the reference profile times any factor. Fits use only the part of
each gate's curve that the table covers (and g >= 0.1).

Fits of the gated MC (spline of v' with knots every 200 um, penalty 1; gates 100 um - 5.5 mm; errors in % of v_max,
median per band 0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm; fits_mc.md, fits_cte2.md):

| shape Phi_Z from | profile | MC lags | dtau 50 us | 100 us | 200 us |
|---|---|---|---|---|---|
| Gaussian closure | Poiseuille | -3.1 / -2.2 / -3.7 / -1.9 | -2.0 / -0.5 / -6.1 / +0.8 | -2.7 / -0.8 / -5.2 / +1.9 | -5.3 / -1.8 / -5.3 / -3.2 |
| Gaussian closure | skewexp | -8.0 / -9.6 / -12.6 / -9.9 | -11.9 / -18.3 / -21.7 / -16.6 | -19.5 / -23.2 / -28.3 / -25.9 | -23.7 / -32.4 / -33.4 / -25.3 |
| MC curve of Poiseuille | skew0.8 | -0.1 / -2.3 / -6.9 / -4.9 | -0.4 / -4.3 / -9.4 / -7.0 | -0.5 / -5.8 / -12.0 / -9.5 | -0.6 / -9.9 / -16.3 / -13.9 |
| MC curve of Poiseuille | blunt3 | -0.1 / -0.8 / -1.1 / -0.8 | -0.4 / -2.1 / -3.4 / -4.0 | -0.4 / -2.2 / -8.3 / -11.2 | -0.5 / -4.7 / -6.9 / -8.9 |
| MC curve of Poiseuille | skewexp | -0.5 / -5.6 / -7.5 / -6.5 | wrong branch (+70 .. +100 % in the far half) | wrong branch | wrong branch |
| exact CTE at the true profile from 0.9 mm (MC's own curve above) | Poiseuille | +0.0 / +0.0 / -0.3 / -0.7 | -0.1 / +0.0 / -0.6 / -1.0 | -0.1 / +0.0 / -0.4 / -0.7 | -0.2 / -0.1 / -0.9 / +0.2 |
| exact CTE at the true profile from 0.9 mm (MC's own curve above) | skewexp | +0.1 / +0.5 / -0.8 / +1.1 | -0.2 / +0.1 / -1.3 / +1.1 | -0.2 / -0.2 / -1.5 / +0.7 | -0.3 / -0.5 / -1.8 / +0.5 |
| exact CTE at the true profile, all gates (fits_cte3.md) | Poiseuille | +0.1 / +0.2 / -0.1 / -0.5 | +0.0 / +0.1 / -0.2 / -0.6 | +0.0 / +0.2 / -0.0 / -0.3 | +0.0 / +0.1 / -1.6 / -0.4 |
| exact CTE at the true profile, all gates | skewexp | +0.4 / +0.4 / -0.8 / +0.9 | +0.2 / +0.3 / -1.1 / +1.1 | +0.1 / +0.2 / -1.3 / +0.8 | -0.0 / +0.0 / -1.7 / +0.5 |
| the same, gates to 2.3 mm only (fits_cte3z23.md) | Poiseuille | +0.1 / +0.2 / +0.3 / -0.8 | +0.0 / +0.1 / +0.0 / -1.0 | +0.0 / +0.2 / -0.3 / -1.3 | +0.0 / +0.1 / -1.6 / -0.4 |
| the same, gates to 2.3 mm only | skewexp | +0.4 / +0.5 / -0.4 / -0.3 | +0.2 / +0.3 / -0.9 / -0.1 | +0.1 / +0.2 / -1.2 / -0.2 | -0.0 / -0.0 / -1.6 / -0.4 |

- With the right shape the profile comes back within 2 % at every lag spacing, also when the first lag is at g = 0.1 at
  the deep gates (200 us). The information is there; what limits the fit is the accuracy of the shape.
- The shape of another profile is not good enough: the shape function depends on the profile (section 1), and the far
  half of the channel is sensitive to 1 % errors of the rate at the deep gates. The Gaussian closure is worse still.
- Hence the outer iteration of section 5: the exact curves at the current estimate give the shapes for the next fit.

The rows 'exact CTE at the true profile' are not inversions a user could do (the shape is computed at the truth); they
show what the model allows when the shape is right: the MC's profile within 0.5 % in the near half and within 1.7 % in the
far half, at every lag spacing, with no MC curve in the model. chi2 / n is far below 1 in these fits (0.01-0.3) because
the weights contain a relative model floor of 2 % of g |ln g| next to the MC's noise; they are not a goodness-of-fit test.

## 5. Outer iteration (curve_outer.py -> outer_*.md)

The inversion a user can do: fit with the shapes of a start profile, compute the exact curves at the estimate (lean
sets, section 2), take the shapes from them, refit, repeat. Test: MC data of the skewed profile skew0.8 at lags
n x 67 us (0.33 um per A-line), gates 100 um - 2.3 mm, start from the Poiseuille shapes (outer_o1.md):

| iteration | shapes computed at | chi2 / n | of the true profile | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 | v_max est (um/s) | change of v (rms, % of v_max) |
|---|---|---|---|---|---|---|---|---|---|
| 0 | Poiseuille | 3.44 | 9.43 | -0.3 (0.9) | -4.2 (4.8) | -9.8 (9.6) | -7.0 (7.2) | 4826 | |
| 1 | estimate 0 | 0.02 | 0.07 | +0.2 (0.2) | +0.1 (0.1) | +0.7 (0.7) | -1.9 (1.8) | 5000 | 6.35 |
| 2 | estimate 1 | 0.05 | 0.20 | +0.1 (0.2) | -0.2 (0.4) | -2.1 (2.0) | -1.2 (1.3) | 4989 | 1.37 |
| 3 | estimate 2 | 0.05 | 0.19 | +0.1 (0.2) | -0.3 (0.4) | -1.4 (1.4) | -1.7 (1.6) | 4986 | 0.36 |

- The iteration converges by a factor of about 4 per round, in the estimate (6.4 / 1.4 / 0.4 % rms) and in the shapes
  (y at g = 0.5 at 0.9-2.3 mm: 2-6.5 % between Poiseuille's shapes and those of round 2, up to 1.0 % between rounds 1 and 2, up to
  0.27 % between rounds 2 and 3; at g = 0.1: 31 / 4.3 / 1.2 %). Two rounds are enough; each costs 55 min on 11 cores.
- The fixed point is +0.1 / -0.3 / -1.4 / -1.7 % of v_max: the far half about 1.5 % low. The good numbers of round 1 at
  1-1.5 mm are a coincidence of a shape still in error, not a better answer.
- With the shapes of round 3 the fits at other lag spacings give nearly the same: MC lags +0.2 / -0.1 / -1.0 / -1.5,
  25 us +0.2 / -0.2 / -1.5 / -1.8, 50 us +0.2 / -0.3 / -1.6 / -1.8, 100 us +0.1 / -0.4 / -1.7 / -1.9,
  200 us +0.1 / -0.8 / -2.1 / -0.2; the parametric family K = 4 at 67 us: -0.0 / -0.4 / -1.1 / -2.0 (fits_o1it3dt.md,
  fits_o1it3K4.md). So the remaining error does not come from the lag spacing or the basis. It has the size and sign of
  the exact-shape fits with gates to 2.3 mm above; the kernel's second moment at the gates 1.7-2.3 mm is 0.2-0.6 %
  under the MC's (sixth step), and the far wall, seen through few gates, amplifies such an offset.
  With the MC's own curves as shapes (circular; the well-posedness limit) the same data give -0.1 / -0.3 / -0.7 / -0.2.
- The lean sets were checked against the fine ones for Poiseuille: `mid` (N = 20, cells 20 um) against the N = 32 run:
  crossing lags equal within 0.03 % (0.1 % at level 0.1); `slean` against the N = 32 shallow run: shape function
  equal within 0.25 % in y from 200 um. The lean shallow set's own second moment is 0.5-3 % low (8 % at 100 um): its
  short Bromwich period (3200 um) tilts the 50 um smoothing window towards shallower depth by 4.7 um instead of 1.9 um,
  and the rate rises steeply with depth there. The fit model takes the rate from the kernel and only the shape from
  these curves, so this does not enter; the lean curves must not be used as absolute curves at the shallow gates.
- The lean sets end at 0.35 ms, so the shallow gates contribute only their part above g = 0.5-0.9 (83 points in the
  fit against 139 with the MC's own curves). Longer lags there cost more Krylov vectors (section 2).

## 6. How fast a flow can be measured (curve_fisher.py -> fisher_mc.md)

Formal precision of the profile (Poiseuille, gates 100 um - 2.3 mm, parametric family K = 4) for speckle noise with
Ns = 1000 independent realisations per gate and lag, sigma(|g|) = (1 - g^2) / sqrt(2 Ns), points with g >= 0.1, 16 lags;
sigma of v in % of v_max, median per band:

| dtau (us) | v_max / f_A (um) | g at lag 1 at 100 / 300 / 1100 / 1900 um | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 |
|---|---|---|---|---|---|---|
| 10 | 0.05 | 1.00 / 1.00 / 0.99 / 0.99 | 0.10 | 0.16 | 2.1 | 4.6 |
| 25 | 0.125 | 1.00 / 1.00 / 0.97 / 0.96 | 0.11 | 0.23 | 3.1 | 6.8 |
| 50 | 0.25 | 1.00 / 0.99 / 0.88 / 0.86 | 0.12 | 0.33 | 4.5 | 9.7 |
| 100 | 0.5 | 1.00 / 0.96 / 0.60 / 0.54 | 0.14 | 0.50 | 7.1 | 14.9 |
| 200 | 1 | 0.99 / 0.84 / 0.12 / 0.08 | 0.20 | 1.8 | 29 | 53 |
| 400 | 2 | 0.96 / 0.54 / 0.00 / 0.00 | 0.62 | 101 | - | - |

- The precision of the far half degrades slowly up to v_max / f_A = 0.5 um per A-line (g at the first lag about 0.55
  at the deep gates) and collapses between 0.5 and 1 um, where the first lag falls to g = 0.1 at the gates beyond 1 mm.
  Beyond 2 um only the first 0.5 mm are measured. With gates to 5.5 mm the far half is about twice as precise (fisher_mc.md).
- Rule: the far wall needs v_max / f_A below about 0.5 um; at 1.5 MHz that is v_max up to 0.75 m/s, at 100 kHz 50 mm/s.
- The numbers scale with 1 / sqrt(Ns) and treat the lags as independent (optimistic); an SNR of 40 dB at the first gate
  with the model's signal decay costs 10-25 % at the far half (fisher_mc.md). Bias of |g| at low g is avoided by the cut
  at g = 0.1, not modelled.

## Caveats

- One profile family member (skew0.8) and one lag spacing were run through the outer iteration; skewexp and blunt3,
  the static backdrop, and gates below 2.3 mm in the iteration (a lean deep set, about four times the cost of `mid`)
  are not done. The start from the Poiseuille shapes found the right branch here; the wrong-branch fits of skewexp
  with Poiseuille's MC shape (section 4) say that this is not guaranteed, and a start from the small-lag moments
  (sixth step) or from the shallow gates is the safer choice when the first lag still has g near 1 at the shallow gates.
- The MC is the reference at v_max = 5 mm/s; faster flows are the same curves at scaled lags only as long as nothing
  else decorrelates the signal: Brownian motion, shear-induced diffusion of the cells, the beam scan and transit through
  the focus along the flow direction are not in the model nor in the MC. For blood at 0.5 m/s these need a separate look.
- The Fisher numbers of section 6 are formal, for independent lags and 1000 realisations; they give the trend with the
  A-line period, not a guaranteed precision.
- Blood phase function: everything here is for the Gegenbauer kernel with alpha = 0.49, g = 0.96, 35 /mm, in the model
  and in the MC alike. The agreement tests the solver, not the phase function; the shape of the curve will depend on it
  as the kernel does (note from the EHF session of 8 Dec; no run made, Gijs decides).
- Curves at the deep gates were computed to 0.24 ms (g down to 0.05-0.3) and at the shallow gates to 0.73 ms; data
  beyond a table are masked in the fits, not extrapolated.
- The N = 32 reference runs used the Krylov tolerance 1e-5 (section 2b).
- The tail of g (levels 0.3-0.1) at the gates 150-500 um is not converged to better than 1-3 % in the lag (section 3).

## Files

cte_curve.py, test_cte_curve.py, run_cte_curve.py (solve / report; sets shallow, deep, mid, slean), curve_shape_mc.py,
curve_model.py, curve_fisher.py, curve_outer.py, plot_curve.py (curves.png); raw solves c_<set>_N<N>[_tag]_p*of*.npz, per-gate curves
curve_<set>_N<N>[_tag].npz / .md, fits in fits/, logs in logs/ (not in git).

## PS spheres of 5 um: whole curves against the gated MC (10-11 Dec 2026)

`run_cte_curve.py --pf mie:5 --mus 10|5 --cases pois:matched --nalpha 2 --batch 3` with the sets shallow and mid, N = 32,
standard wavenumber grid, reports with `--mc results_mcG12_d5/mcC_GX_ps<mu>_d5_zg6000_cap15.npz`
(`curve_<set>_mie5_mu<mu>_N32.md / .npz`; Poiseuille, 2 mm channel, 5 mm/s, no backdrop). Crossing lags, CTE / MC - 1:

| run | lags to | Krylov | levels 0.9 / 0.7 / 0.5 | level 0.3 | level 0.1 |
|---|---|---|---|---|---|
| 10 /mm, mid (900-2300 um) | 0.35 ms | converged (10-20 vectors) | within 0.44 % | within 0.74 % | within 0.7 % from 1300 um, -1.8 % at 1100 um |
| 10 /mm, shallow (100-750 um) | 1.05 ms | 9.3 % of the points above 10 tol (cap 36) | 0.9: within 0.52 %; 0.7: 0.82 %; 0.5: -0.3 to -2.2 % | -0.5 to -6.0 % | -5 to -15 % |
| 5 /mm, mid | 0.73 ms | converged (26-48 vectors, cap 48) | 0.9: within 0.74 %; 0.7: 0.97 %; 0.5: within 1.95 % from 1100 um, -4.8 % at 900 um | -0.1 to -6.8 % | -0.1 to -3.3 % from 1500 um |
| 5 /mm, shallow | 3.2 ms | not converged (residual 0.3-0.5, all points at the cap 36) | not usable | | |

- The 5 /mm shallow run is a failure of my settings, not of the model: the lag range (to 3.2 ms, chosen to reach
  g = 0.1 at 750 um) needs far more than 36 vectors, since the space grows linearly with the largest lag. The files
  `c_shallow_mie5_mu5_N32_p*` and `curve_shallow_mie5_mu5_N32.*` are kept but must not be used. Rerun with lags to
  1.3 ms and up to 64 vectors: tag `t13`.
- 10 /mm shallow: the low levels (0.3, 0.1) are off by several percent. Whether that is the unconverged 9 % of the
  points or the model is not known until the rerun with up to 56 vectors (tag `v56`) is in.
- Where the Krylov solution converged and g is above about 0.3, the crossing lags agree with the MC within 1 %,
  except the first gates of the 5 /mm mid set (900-1300 um, 2-7 % early at levels 0.5 and 0.3). The second moment at
  those gates is within 1 % (results_cte/pf), so this is in the curve shape at moderate decorrelation; not explained.
- Deviations are almost all negative (model decorrelates slightly faster than the MC), 0.1-0.5 % at level 0.9.

## Reruns, blood at GK alpha 1.7, and N = 48 at the shallow gates (11-12 Dec 2026)

Queue 8 (`curve_shallow_mie5_mu5_N32_t13`, `curve_shallow_mie5_mu10_N32_v56`, `curve_<set>_gk1.7_mu35_N32[_kxA|_kxM]`,
`curve_shallow_N48_n48`; all Poiseuille except the last, which is skewexp).

**PS shallow reruns.** 10 /mm with up to 56 vectors (1.1 % of the points above 10 tol against 9.3 %): the table is the
same as with 36 vectors to the last digit shown at every gate. 5 /mm with lags to 1.05 ms and up to 64 vectors
(2.1 % above 10 tol): crossings -0.3 to -1.1 % at level 0.9, -1.4 to -3.1 % at 0.7, -6.3 to -7.4 % at 0.5
(550-750 um). The levels 0.9-0.5 of the unconverged run of 10 Dec had the same values, so the Krylov space is not
the cause: the model's curves fall below the MC's at long lags. The difference g_CTE - g_MC stays below 0.005 up to
0.35 ms and grows to -0.01 at 0.5 ms and -0.023 to -0.026 at 0.7-1.05 ms, at every gate from 400 um where g is
still above 0.1, for both media and also in the 5 /mm mid set (900-1300 um). It follows the lag, not the amount of
decorrelation. In blood the curves have decayed before 0.5 ms, and the known 1-3 % at level 0.1 may be the start of
the same thing. Cause not known. Not the size of the Krylov space, not the ordinates (below). First candidate, and an
omission of mine: all runs of queues 7 and 8 used the default Krylov tolerance 1e-5, although section 1 (b) above
records that 1e-5 leaves artefacts of -0.006 .. -0.022 in g at the largest lags where the Laplace inversion amplifies,
and that the lean sets use 1e-8. The offsets here have that size and sign, and a larger space with the same tolerance
stops at the same residual, which is why the rerun with 56 vectors changed nothing. Rerun with `--tol 1e-8` (tag
`tol8`, queue 9) under way. Other candidates, not yet tested: the
number of directions of k (2 in all these runs; the direction average has an integrand that changes faster at large
lags), the wavenumber grid, and on the MC side anything that depends on the displacement v tau (3.6 um at 0.7 ms)
rather than on the shear.
Consequence for the PS experiments: at 5 /mm the shallow gates need lags beyond 0.5 ms to reach g = 0.5, so whole-curve
fits there would be biased by several percent in velocity until this is resolved; the second moment (small lags)
is not affected (results_cte/pf).

**Blood at alpha 1.7** against the gated MC of results_mcG12_a17. With the refined wavenumbers (shallow: A, 13 extra;
mid: M, 15 extra) the crossing lags agree within 0.5 % at all levels 0.9-0.3 at every gate from 100 to 2300 um
(largest +0.46 %), and within 1 % at level 0.1 where it is reached. On the standard grid the shallow set is off by up
to 2-3 % from 500 um with alternating sign (the jitter of results_cte/pf section 1), the mid set within 0.5 %.
All Krylov solutions converged (8-32 vectors).

**N = 48 against N = 32, skewexp, gates 100-750 um.** From 300 um the crossing lags agree within 0.05 % at levels
0.9-0.3 and 0.4 % at level 0.1 (N = 48: -2.9 % at 300 um, N = 32: -3.3 %). At 100-250 um N = 48 is closer to the MC:
100 um +0.69 % against +1.65 % at level 0.9, 200 um -0.13 against -0.26 %. So the 1-3 % at level 0.1 is not an
effect of the ordinates. 7 h on 9 processes with --batch 3.

## Krylov tolerance 1e-8 for the PS mid sets (12 Dec 2026): not the cause of the long-lag deficit

Queue 9 (`--tol 1e-8 --tag tol8`) finished the two mid sets (`curve_mid_mie5_mu<mu>_N32_tol8`) before Windows Update
restarted the machine on 12 Dec at 14:30 (event 1074, MoUsoCoreWorker); the 10 /mm shallow set was at 3 of 16 Laplace
points per process after 2.7 h with every space at the cap of 96 vectors (`.partial` files kept), the 5 /mm shallow
set never ran. Not restarted.

Against the runs with 1e-5: the crossing lags are the same to 0.01 % at every gate and level, except level 0.1 at
1100 um (10 /mm: -1.48 against -1.81 %) and 1500 um (5 /mm: -3.71 against -3.27 %). What the tolerance removes is the
offset at the last lags of the deepest gates (2300 um, 10 /mm: largest difference of g 0.0015 against 0.045;
5 /mm: 0.0012 against 0.021), as in section 1 (b). The deficit at 900-1300 um at 5 /mm (-4.8 % at level 0.5,
-5 to -7 % at 0.3; g_CTE - g_MC = -0.02 at 0.5-0.7 ms) is unchanged. So my first candidate of 12 Dec was wrong for
the gates that matter: the long-lag deficit is not the Krylov tolerance, not the size of the space and not the
ordinates. Still untested: the number of directions of k, the wavenumber grid, the MC side.

## Four directions of the transverse wavevector (14 Dec 2026): the long-lag deficit is the direction quadrature

Test on the PS 5 /mm mid set (gates 900-2300 um, lags to 0.73 ms, tol 1e-5, 48 vectors, standard wavenumber grid):
`--nalpha 4 --tag a4` against the run with two directions (`curve_mid_mie5_mu5_N32.md`). 5 h 20 min on 11 processes.

| gate (um) | max abs diff of g, 2 dir -> 4 dir | crossings 0.5 / 0.3 / 0.1 (%), 2 dir | 4 dir |
|---|---|---|---|
| 900 | 0.0206 -> 0.0018 | -4.77 / nan / nan | -0.49 / nan / nan |
| 1100 | 0.0186 -> 0.0041 | -1.95 / -6.80 / nan | -1.16 / -1.40 / nan |
| 1300 | 0.0174 -> 0.0071 | -1.88 / -4.95 / nan | -1.63 / -2.18 / nan |
| 1500 | 0.0097 -> 0.0031 | -0.68 / -1.45 / -3.27 | -0.61 / -0.75 / -1.09 |
| 1700 | 0.0052 -> 0.0025 | -0.43 / -0.63 / -1.93 | -0.41 / -0.46 / -0.42 |
| 1900 | 0.0060 -> 0.0033 | -0.14 / -0.13 / -0.42 | -0.14 / -0.11 / -0.03 |

Crossings at levels 0.9 and 0.7 are unchanged to 0.01 % except 0.7 at 900 um (-0.88 -> -0.61 %). The 2300 um gate keeps its
offset at the last lags (0.018; that one is the tolerance, see the previous section).

- The deficit that follows the lag (model below the MC by 0.01 at 0.5 ms and 0.02-0.026 beyond 0.7 ms) is mostly the mean
  over the direction of k with two directions. The statement "two directions suffice" (section on the solver, CLAUDE.md)
  was checked at lags to 0.24 ms only and does not hold beyond about 0.5 ms. My error: the check was not repeated when
  the lag range was extended for the PS media.
- Consistent with the symmetry argument (the symmetrised integrand has harmonics cos 2m phi only; n midpoint directions on
  the quarter turn miss m = 2n first, which enters at order tau^(4n)), but that argument is not verified beyond this one test.
- Remainder with four directions: -1.2 to -1.6 % at level 0.5 and -1.4 to -2.2 % at 0.3 at 1100-1300 um, largest
  difference in g 0.007 at 1300 um at the last lag. Not converged in the directions as far as this test shows (no run with
  eight); the refined wavenumber grid (M, two directions) is the second test of queue 10.
- Not redone with four directions: the PS shallow sets (lags to 1.05 ms, the largest deficits, 6-7 % at level 0.5), the
  10 /mm sets, blood. The 1-3 % tail at level 0.1 at the shallow gates in blood may have the same cause; untested.
- Consequence for runs: use `--nalpha 4` whenever the lags exceed about 0.25 ms at v_max = 5 mm/s (v tau above about
  1.2 um); cost doubles.

### Refined wavenumber grid (14 Dec 2026): no effect

Second test of queue 10: same set with two directions and the wavenumbers M added (6 per octave between 0.001 and
0.032 /um, 42 instead of 27; `--kadd M:0.001:0.032:g2`, report `--kuse M`; `curve_mid_mie5_mu5_N32_kxM.md`). 1.5 h.
Against the standard grid with two directions the crossing lags change by at most 0.06 % at levels 0.9-0.3 at
900-1500 um (0.5 at 900 um: -4.79 against -4.77 %; 0.3 at 1100 um: -6.77 against -6.80 %) and by 0.1-0.3 % at level 0.1;
the largest differences in g are the same to 0.0002 at 900-1500 um. The wavenumber grid is not a cause of the deficit
for this medium. Of the three quadratures of the gate signal, the directions were the error, the wavenumbers are
converged, the Bromwich integral is untested at long lags. The remainder with four directions (1-2 % at 1100-1300 um)
is therefore either the directions still (eight not run), the Bromwich integral, or the MC.

### Eight directions (15 Dec 2026): four are converged; the remainder is not the direction quadrature

Queue 11: same set with `--nalpha 8` (`curve_mid_mie5_mu5_N32_a8.md`; 10 h on 11 processes, twice the cost of four).
Crossing lags, CTE / MC - 1 in %, four -> eight directions:

| gate (um) | 0.5 | 0.3 | max abs diff of g |
|---|---|---|---|
| 900 | -0.49 -> -0.42 | not reached | 0.0018 -> 0.0018 |
| 1100 | -1.16 -> -1.16 | -1.40 -> -1.08 | 0.0041 |
| 1300 | -1.63 -> -1.63 | -2.18 -> -2.17 | 0.0066 |
| 1500 | -0.61 -> -0.61 | -0.75 -> -0.75 | 0.0031 |

Levels 0.9 and 0.7 are unchanged. Four directions are converged to 0.1 % at levels 0.9-0.5 and to 0.3 % at 0.3 for
lags to 0.73 ms at 5 mm/s (v tau to 3.6 um); eight are not needed. The remainder of 1-2 % at 1100-1300 um
(15-20 times the MC scatter of the crossing) is therefore not the directions, not the wavenumber grid and not the
Krylov tolerance (nor the ordinates, checked earlier); left are the Bromwich integral (untested at long lags) and the MC.
It is present already at level 0.9 (-0.6, -0.7 %), so it is in part a deficit of the rate and not only of the tail.

### PS shallow sets with four directions (16 Dec 2026)

Queue 12, first of three: PS 5 um at 5 /mm, shallow set, lags to 1.05 ms, `--nalpha 4 --tag a4 --nmax 64`
(`curve_shallow_mie5_mu5_N32_a4.md`; 16.7 h on 11 processes, part of it beside the tilted MC on the GPU) against the
same run with two directions (`..._t13.md`). Crossing lags, CTE / MC - 1 in %, two -> four directions:

| gate (um) | 0.9 | 0.7 | 0.5 | max abs diff of g |
|---|---|---|---|---|
| 150 | +0.42 -> +0.45 | not reached | | 0.0011 -> 0.0012 |
| 300 | -0.52 -> -0.48 | -1.57 -> -0.04 | | 0.0059 -> 0.0008 |
| 400 | -0.86 -> -0.84 | -2.59 -> -0.52 | | 0.0148 -> 0.0018 |
| 500 | -1.10 -> -1.09 | -3.13 -> -0.86 | | 0.0212 -> 0.0025 |
| 600 | -1.00 -> -1.00 | -2.55 -> -1.20 | -6.82 -> -1.13 | 0.0253 -> 0.0039 |
| 650 | -1.03 -> -1.03 | -2.50 -> -1.34 | -7.40 -> -1.32 | 0.0260 -> 0.0050 |
| 700 | -0.81 -> -0.81 | -1.95 -> -1.29 | -7.41 -> -1.21 | 0.0256 -> 0.0056 |
| 750 | -0.71 -> -0.71 | -1.37 -> -1.03 | -6.32 -> -1.10 | 0.0247 -> 0.0058 |

- The deficit of 6-7 % at level 0.5 was the direction quadrature here too; with four directions it is 1.1-1.3 %.
- What remains is the same at the three levels, -0.7 to -1.3 % at 450-750 um (MC scatter of the crossing 0.1-0.2 %):
  a deficit of the rate, as at 1100-1300 um in the mid set, not of the tail. Largest difference in g 0.006.
- Level 0.9 does not change (0.04 at most), as expected: two directions suffice at short lags.
- The Krylov spaces are at their limit of 64 vectors at most wavenumbers in both runs (largest residual 3.6e-4,
  2.1 % of the points above 10 times the tolerance); the two runs share this, so it does not enter the difference,
  but its effect on the remainder is not tested.

Queue 12, second of three: PS 5 um at 10 /mm, shallow set, same lags, `--nalpha 4 --tag a4 --nmax 56`
(`curve_shallow_mie5_mu10_N32_a4.md`) against the two-direction run with the same Krylov limit (`..._v56.md`).
Crossing lags, CTE / MC - 1 in %, two -> four directions (one value: unchanged):

| gate (um) | 0.7 | 0.5 | 0.3 | 0.1 | max abs diff of g |
|---|---|---|---|---|---|
| 200 | -0.47 -> -0.29 | not reached | | | 0.0024 -> 0.0010 |
| 300 | -0.82 -> -0.75 | -2.23 -> -0.65 | not reached | | 0.0134 -> 0.0027 |
| 400 | -0.58 -> -0.56 | -1.49 -> -0.87 | -6.02 -> -0.69 | not reached | 0.0267 -> 0.0029 |
| 500 | -0.24 -> -0.23 | -0.40 -> -0.34 | -3.33 -> -0.64 | not reached | 0.0269 -> 0.0020 |
| 600 | -0.27 | -0.36 -> -0.35 | -1.13 -> -0.87 | -14.97 -> -3.66 | 0.0258 -> 0.0074 |
| 650 | -0.22 | -0.32 -> -0.31 | -0.85 -> -0.70 | -11.74 -> -3.65 | 0.0267 -> 0.0105 |
| 700 | -0.31 | -0.45 -> -0.44 | -0.98 -> -0.91 | -7.74 -> -3.37 | 0.0237 -> 0.0109 |
| 750 | -0.24 | -0.30 | -0.49 -> -0.47 | -5.02 -> -1.81 | 0.0202 -> 0.0097 |

- Level 0.9 is unchanged at every gate (+0.30 at 100 um, -0.08 to -0.52 % from 150 um).
- With four directions the crossing lags at levels 0.9 to 0.3 are within 0.9 % of the MC at every gate (MC scatter
  of the 0.5 crossing 0.04-0.15 %). The two-direction deficits of 1.5-6 % at levels 0.5 and 0.3 were the direction
  quadrature, as at 5 /mm.
- What remains at those levels is -0.2 to -0.9 %, largest at 250-450 um; at 5 /mm it was -0.7 to -1.3 % at
  450-750 um. The largest difference in g up to 550 um is 0.004.
- Level 0.1 is reached at 600-750 um only: -1.8 to -3.7 % (two directions: -5 to -15 %), and the largest difference
  in g there, 0.007-0.011, sits at the last lag (1.0 ms). Four directions were shown converged against eight for lags
  to 0.73 ms only (section above); at 1.0 ms that is not tested, so this tail deficit is not assigned to a cause.
- Krylov: largest residual 1.8e-4, 1.1 % of the points above 10 times the tolerance, spaces to 56 vectors in both runs.

Queue 12, third of three: PS 5 um at 10 /mm, mid set (gates 900-2300 um, lags to 0.35 ms), `--nalpha 4 --tag a4`
(`curve_mid_mie5_mu10_N32_a4.md`) against the two-direction run (`curve_mid_mie5_mu10_N32.md`).

- At these lags the number of directions hardly matters, as expected from the 5 /mm test (the effect starts beyond
  about 0.5 ms): the crossing lags at levels 0.9 to 0.3 agree between two and four directions to 0.02 % at every gate.
  Level 0.1 moves at 1100 um only (-1.81 -> -1.54 %).
- With four directions the crossing lags are within 0.44 % of the MC at levels 0.9-0.5 and within 0.72 % at 0.3 at
  every gate (largest at 900 um); level 0.1 is -1.5 % at 1100 um and within 0.7 % elsewhere.
- Largest difference in g, 900-2100 um: 0.0013-0.0066 (two directions 0.0006-0.0079), at the last lag.
- The 2300 um gate keeps its offset of 0.05 in g at the last lag in both runs. That one is the Krylov tolerance of
  1e-5 (section of 12 Dec; `..._tol8.md`), not the directions.
