# One kernel for any channel width (8 Dec 2026)

Claude, 8 Dec 2026. CPU only. Scripts: `cte_kernel.py` (sets `wshallow`, `wide`), `test_cte_kernel_uni.py`,
`invert_cte_wide.py`, `plot_cte_wide.py`. Figure: `wide.png`. Tables: `forward.md`, `fit*.md`.

## What was built

The second moment of a gate is a quadratic form in the shear rate, G0 <Omega^2> = s^T K(Z_g) s (sixth step,
results_cte/SUMMARY_cte.md). Until now K lived on a basis tied to the 2 mm channel. Here the kernel is computed once,
for a blood slab of 3.5 mm (35 /mm, GK alpha 0.49 as in all runs), on a basis of the depth that does not know the
channel: clamped cubic B-splines on 0..3500 um with knots every 25 um to 1 mm and every 50 um below (93 functions,
basis `uni`). A channel of width D is then a profile with v(0) = v(D) = 0 and v' = 0 beyond D; the jump of v' at the
wall is projected on the splines by least squares.

- Gates above the far wall do not see what lies below it (a path of length 2 n Z_g cannot reach deeper than Z_g), so
  they hold for every width and every backdrop.
- Gates below the wall are those of blood at rest below the channel (the agreed first estimate of the backdrop).
  Default: used to D + 300 um when such a backdrop exists, to D - 50 um otherwise.
- Two solves: `wshallow` (900 um slab, N = 48, k to 0.16 /um, T = 8000, gates 100-850 um) and `wide` (3.5 mm slab,
  N = 32, k to 0.08 /um, T = 16000, gates 800-3300 um, used from 900 um), gates every 50 um, bins +-25 um, smoothing
  50 um in path length, lateral weight w = 31.5 um.
- Cost: `wide` 6.5 h and `wshallow` 2.7 h on 11 processes; the per-gate stage of `wide` 1.6 h on one core. One-off:
  a fit then takes seconds.

## Checks

1. Knot spacing (`results_cte/kernel/test_cte_kernel_uni.md`; laterally integrated problem, k = 0, whole Bromwich line,
   per gate): uniform knots of 50 um against 25 um differ by at most 0.11 % for a wall at 0.5 mm, 0.02 % at 1 mm, less
   from 2 mm; 100 um knots: 1.6 % and 0.1 %. At a single wavenumber k = 0.0101 /um the relative differences are
   larger at isolated gates (50 um knots: up to 6 % for walls at 0.5 mm, 1.4 % at 1 mm, 0.1-0.5 % for 2 mm). I have
   not separated how much of that is a real error and how much a small denominator (one Fourier component can pass
   through zero at a gate), so the basis was chosen on the safe side where it matters: 25 um knots down to 1 mm. For
   walls between 1 and 3 mm (50 um knots) the comparison with the MC at 2 mm (below) is the test; a wall between 1 and
   2 mm or at 3 mm has not been tested against an MC.
2. Same solver settings, old basis against new (thin slab, N = 48, gates 100-750 um; Poiseuille, skew0.8, skewexp,
   blunt3 in the 2 mm channel): <Omega^2> equal within 0.002 %, G0 to rounding.
3. Gates held by both solves (800, 850 um): the 3.5 mm slab (N = 32, k to 0.08) against the thin slab (N = 48, k to
   0.16) within 0.19 % for all eight cases.
4. Old sets (`shallow`, `deep`) after the refactoring of cte_kernel.py: stored per-gate kernels reproduced to rounding.

## Kernel at the true profiles against the gated MC (`forward.md`, upper panel of `wide.png`)

Eight MC runs: 2 mm channel without backdrop (Poiseuille, skew0.8, skewexp, blunt3), 2 mm channel with blood at rest
below (Poiseuille, skewexp, blunt3), 1 mm channel at 10 mm/s without backdrop. Kernel / MC - 1 in %:

| case | gates (um) | mean abs | largest |
|---|---|---|---|
| Poiseuille | 100-1950 | 0.25 | -1.15 at 100 |
| skew0.8 | 100-1950 | 0.38 | +1.05 at 1100 |
| skewexp | 100-1950 | 0.62 | +1.54 at 850 |
| blunt3 | 100-1950 | 0.23 | -1.10 at 100 |
| Poiseuille, blood at rest below | 100-3300 | 0.46 | -2.23 at 3100 |
| skewexp, blood at rest below | 100-3300 | 0.56 | +1.46 at 850 |
| blunt3, blood at rest below | 100-3300 | 0.55 | -2.16 at 3200 |
| 1 mm channel, 10 mm/s | 100-950 | 0.60 | +1.48 at 850 |

- 100 um: 0.9-1.2 % low in every case (known from the fifth step: not converged in N there).
- Across the wall at 2 mm with blood at rest below (gates 1950-2300 um): -0.9 to +0.3 %, no step at the wall.
- More than 0.5 mm below the wall the kernel drifts low: -0.7 to -1.3 % at 2.5 mm, -1.0 to -2.2 % at 3.1 mm (MC error
  0.3-0.8 % there; skewexp is back at 0.0 % at 3.3 mm, the other two are at -1.2 %). The slab ends at 3.5 mm while
  the MC's medium continues; I have not tested whether that is the cause. The default (gates to D + 300 um) stays
  out of this range.
- skewexp, skew0.8 and the 1 mm channel, the three profiles with their velocity maximum shallower than 0.75 mm, are
  0.3-1.5 % high at gates 0.6-1.1 mm (largest: +1.5 % at 800-850 um for skewexp and for the 1 mm channel; MC error
  0.1-0.4 %), where Poiseuille and blunt3 in the 2 mm channel are within 0.5 %. Significant, cause not found; the
  MC's small-lag fit is not it (limit on 1 - g from 0.04 to 0.3, two or three terms: 0.03 %). The thin-slab kernel
  on the old basis showed the same for the 1 mm channel at 650-750 um on 7 Dec.

## Fits of the MC, width given (`fit.md`, `fit_nk20.md`; lower panels of `wide.png`)

Spline of v' on [0, D] with nk knot intervals, v(D) = 0 imposed, second-difference penalty that vanishes for a linear
shear rate (lam = 1), multi-start, noise floor eps = 0.01 on <Omega^2>. Errors: median of v_est - v_true in % of
v_max per quarter of the channel (for D = 2 mm these are the usual bands 0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm).

| case | gates (um) | nk = 10 | nk = 20 |
|---|---|---|---|
| Poiseuille | 100-1950 | +0.1 / +0.1 / +0.9 / +0.1 | +0.1 / +0.2 / +2.6 / +3.1 |
| skew0.8 | 100-1950 | +0.0 / -0.3 / -1.5 / +0.8 | +0.1 / -0.1 / -1.0 / +2.4 |
| skewexp | 100-1950 | -1.0 / -1.9 / -2.4 / -2.2 | -0.1 / -1.3 / -1.3 / -5.3 |
| blunt3 | 100-1950 | +0.1 / +0.0 / +0.6 / +1.9 | +0.2 / +0.2 / +0.8 / +3.9 |
| Poiseuille, blood at rest below | 100-2300 | +0.1 / +0.1 / +0.6 / +0.2 | +0.1 / +0.2 / +0.7 / +0.7 |
| skewexp, blood at rest below | 100-2300 | -1.1 / -1.5 / -1.9 / -1.9 | -0.1 / -0.2 / -0.7 / -1.5 |
| blunt3, blood at rest below | 100-2300 | +0.0 / +0.1 / -1.1 / -2.8 | +0.1 / +0.2 / -0.0 / -2.2 |
| 1 mm channel, 10 mm/s | 100-950 | +0.3 / +0.2 / -0.3 / -0.3 | +0.4 / +0.3 / +0.1 / -0.8 |

- Mean abs over the seven 2 mm cases, nk = 10: 0.3 / 0.6 / 1.3 / 1.4 % (worst -2.8). The sixth step, with the 2 mm
  basis and the gates to 5.5 mm, had 0.2 / 0.2 / 0.7 / 1.1 (worst -3.2): the gates deep below the wall added
  information there, at the price of a kernel that knows the width and the whole backdrop.
- skewexp with nk = 10 is 1-1.2 % low already on exact data: knots every 200 um with this penalty cannot follow its
  rise over 200 um. With nk = 20 the exact-data error is 0.3-0.4 %, and the MC fit with gates below the wall is the
  best of the table. Without gates below the wall nk = 20 is noisier in the far half (to 5 %).
- 1 mm channel: within 0.3 % (0.8 % with nk = 20) in all quarters. The first check of 7 Dec (results_cte/width) had
  no gate deeper than 750 um and was 1.5 % low in the last quarter.
- Penalty weight (`fit_lam.md`): lam = 0.1 lets the fit of skewexp without backdrop jump to the other branch of the
  shear rate beyond the velocity maximum (far half 70-110 % high); lam = 10 flattens blunt3 (-4 to -7 % in the last
  quarter). lam = 1 as before. The weight is not yet scaled with D and v_max.
- Gates below the wall (`fit_below-50.md`, `fit_below1000.md`; nk = 10): none / to D + 300 um / to D + 1 mm give for
  Poiseuille +0.3, -0.6 / +0.6, +0.2 / +1.7, -0.2 in the far two quarters, for blunt3 -0.5, +0.2 / -1.1, -2.8 /
  +0.4, -1.4. On these data they neither help nor harm in a consistent way: the differences are of the size of the
  kernel's own 0.5-1 % deviations from the MC there.

## Wrong width (`fit_dfit.md`; nk = 10, lam = 1, MC data)

| case | D_fit - D (um) | error per quarter, median (rms) | chi2 / n |
|---|---|---|---|
| Poiseuille 2 mm | -100 / -50 / +50 / +100 | last quarter -7.9 (10.1) / -1.1 (4.2) / +0.4 (2.9) / +2.1 (5.5); third +0.5 / +1.9 / +0.2 / +0.2 | 0.05-0.06 |
| Poiseuille 2 mm, blood at rest below | same | last quarter -0.2 (8.8) / +0.5 (4.0) / -0.4 (2.4) / -0.6 (3.0); third +3.5 / +1.6 / +0.3 / +0.7 | 0.08 / 0.06 / 0.06 / 0.09 (true width 0.05) |
| 1 mm, 10 mm/s | same | last quarter -12.6 (18.2) / -3.2 (8.3) / -0.9 (3.2) / -0.9 (2.9); third within 0.4 | 0.61 / 0.11 / 0.29 / 0.58 (true width 0.05) |

A width wrong by 50-100 um (2.5-10 % of D) stays in the last quarter (and the third for the largest errors); the
near half does not move (0.3 % at most). The objective has its minimum at the true width in the 1 mm case and a
shallow one in the 2 mm case with a backdrop; I have not tried to fit D.

## Wrong backdrop in the fit (10 Dec 2026; `fit_bdx_b-50.md`, `fit_bdx_b300.md`, `fit_bdx_b1000.md`)

Asked by Gijs for the group-meeting deck: what the backdrop does to the retrieved profile and which gates are needed.
Poiseuille, 2 mm channel, three MC runs (nothing below, 17.5 /mm at rest below, 35 /mm at rest below), all fitted with
this kernel, which assumes blood at rest of 35 /mm below (`invert_cte_wide.py --stage fit --cases pois_static
pois_static17.5 pois_asblood --below b --tag _bdx_b<b>`; the last two cases are in `MCX`, by name only). nk = 10,
lam = 1. Median error in % of v_max in the third / fourth quarter (the near half is +0.05 to +0.13 in all nine fits):

| MC backdrop | gates to the wall (1950 um) | to D + 300 um | to D + 1 mm |
|---|---|---|---|
| 35 /mm (as assumed) | +0.3 / -0.6 | +0.6 / +0.2 | +1.7 / -0.2 |
| 17.5 /mm | -1.8 / -2.5 | -1.9 / -2.9 | -7.2 / -2.9 |
| nothing | +0.9 / +0.1 | +0.9 / -0.7 | -13.9 / +0.6 |

- Gates to D + 300 um: the wrong backdrop moves the far half by less than 1 %. Gates to D + 1 mm: 7-14 % in the
  third quarter (chi2 / n rises from 0.06 to 0.11 and 0.50, so the misfit is visible).
- The 17.5 /mm run is 2 % low in the far half already with the gates above the wall, where its moments equal those
  of the other two runs within 0.3-0.45 % (results_cte/width/backdrop_gates.log; largest at 1500-1700 um, 1.6 sigma).
  So this is the MC noise of one run amplified by the fit, not a backdrop effect; it sets the scale of what a single
  run can say about the far half (about 2 % of v_max). One run per backdrop: not a noise study.

## Other widths, synthetic data (`fit_syn_nk10.md`, `fit_syn_nk20.md`)

No MC exists at other widths. Data: the kernel's own moments at Poiseuille or skew0.5 for D = 0.5, 1, 1.5 and 3 mm,
exact or with the relative noise per gate of the 2 mm MC (20 seeds). This tests the conditioning of the fit and the
representation of the wall, not the kernel.

- Exact data: recovered within 0.2 % everywhere except skew0.5 at D = 3 mm with nk = 10 (+0.6 % in the last quarter).
- With the MC's noise, rms over seeds per quarter: below 0.4 % for D = 0.5 mm (8 gates without backdrop, 15 with),
  below 0.3 % at 1 mm, below 0.6 % at 1.5 mm (1.1 % in the last quarter without backdrop, nk = 20). At D = 3 mm the
  far half costs 1.8 / 2.8 % (nk = 10, blood at rest below), 2.7 / 4.6 % without backdrop, about twice that with
  nk = 20.
- Caveat: the noise is that of 10^7 MC photons per run and the fit's weights include the 1 % floor, so these are
  lower bounds on what a measurement will give, and the gates for D = 0.5 mm start at 100 um, where the kernel is
  1 % low.

## Caveats and open points

- Validated against an MC only at D = 2 mm (seven runs) and D = 1 mm (one run, no backdrop). A gated MC at 0.5 mm, at
  3 mm, or at 1 mm with a backdrop needs GPU time and has not been run (to ask first).
- The backdrop is blood at rest. Tissue of 2-15 /mm below the wall changes the gates below the wall, not those above
  it; with another backdrop the fit should stop at D - 50 um (`--below` is ignored for cases marked 'none'), or the
  backdrop needs its own kernel (results_cte/width/SUMMARY_width.md: below the wall the backdrop is a fraction of
  the signal with a Doppler moment that is nearly the same for 35 and 17.5 /mm).
- Second moments only. The whole-curve model of the seventh step (curve_model.py) still uses the 2 mm basis; joining
  it to this kernel is the next step for fast flows in other widths.
- The kernel up to 1.5 % high at 0.6-1.1 mm for the profiles with a shallow velocity maximum, and its drift below
  the wall, are unexplained.
- Blood phase function: GK alpha 0.49 as in all runs; the question of alpha 1.7 (Friebel) is open and no run on it
  has been started.

## Files

- `results_cte/kernel/gates_wshallow_N48_w31.5.npz`, `gates_wide_N32_w31.5.npz`: per-gate kernels (`matched900/K`,
  `matched3500/K`, `G0`, `Z`, `knots`, `basis`); raw solves `k_wide_*`, `k_wshallow_*` (1.4 GB) not in git, copy in
  `D:\users\Gijs\Flow\cte_kernel_solves`.
- `forward.md`, `forward_<case>.npz`; `fit*.md`, `fit_<case>_<data>_off<..>_lam<..><tag>.npz` (estimate, truth,
  moments); `wide.png`.
