# Gated MC with a tilted beam (15 Dec 2026)

Four runs of `run_mc_gated.py --media blood --tilt <deg> --seed 2 --zgmax 2000 --cap-deg 15 --nphot 10000000 --batch 16384`:
Poiseuille (`--profile poly`) and skewexp, each at 10 and 20 degrees. Blood (GK alpha 0.49, 35 /mm), 2 mm channel, 5 mm/s,
matched backdrop, track estimator. 62-65 minutes per run on the A4500 with 11 CPU solver processes running beside it.

| file | profile | angle | time (s) | rel. error of G(Z,0) at 0.5 / 1 / 1.5 / 2 mm |
|---|---|---|---|---|
| mcC_GX_blood_cap15_tilt10.npz | Poiseuille | 10 | 3875 | 0.002 0.002 0.007 0.011 |
| mcC_GX_blood_cap15_tilt20.npz | Poiseuille | 20 | 3743 | 0.001 0.005 0.005 0.008 |
| mcC_GX_blood_skewexp_cap15_tilt10.npz | skewexp | 10 | 3744 | 0.001 0.003 0.009 0.011 |
| mcC_GX_blood_skewexp_cap15_tilt20.npz | skewexp | 20 | 3718 | 0.001 0.003 0.005 0.007 |

## Geometry

The angle is the one between the beam axis and the surface normal inside the medium (no refraction at the surface). The
flow is along x in the slab, v(z); the mode axis is (sin, 0, cos) of the angle, towards +x, so the beam looks downstream and
the Doppler frequency -arg g / tau is positive. Path length is counted from the plane through the entry point
perpendicular to the axis, so the gate Z_g is a distance along the beam (a disc perpendicular to it, FWHM 4 um) and its
depth in the channel is Z_g cos(angle). Gates every 5 um to Z_g = 2000 um, that is, to a depth of 1970 um at 10 and
1879 um at 20 degrees: the far wall is not reached. That was my choice of `--zgmax` and it was too short for a
comparison with the transfer model's gates at 1900-2300 um.

## Checks

- Before the runs (`--check --tilt`, PS spheres at 5 /mm, gates to 200 um, single scattering dominant): Doppler frequency
  over 2 k sin(angle) v(Z_g cos(angle)) = 0.9999-1.0004 at 10, 20 and 30 degrees; `--tilt 0` reproduces the earlier
  numbers of `--check`.
- The earlier runs at 0 degrees processed in the same way give a Doppler frequency of 0 within the error at every gate
  (at most 2.2 standard errors; errors 1-20 rad/s).
- G(Z_g, 0) of the tilted runs over that of the 0 degree runs at the same Z_g, per 200 um band from 0 to 2 mm
  (errors 0.001-0.003):
  Poiseuille 10 deg 0.998 1.001 1.001 1.000 0.997 0.997 0.995 0.995 0.992 0.993;
  Poiseuille 20 deg 0.992 1.000 0.997 0.997 0.990 0.989 0.985 0.982 0.976 0.977;
  skewexp 10 deg 0.998 0.999 1.000 0.999 0.996 0.995 0.997 0.995 0.993 0.995;
  skewexp 20 deg 0.991 0.999 0.998 0.994 0.991 0.986 0.986 0.978 0.974 0.976.
  The same path length gives the same signal within 1 % at 10 degrees and within 2.5 % at 20 degrees (the two profiles
  agree, as they must: the signal at lag 0 does not depend on the flow). The low value in one gate of the small
  `--check` run at 20 degrees (0.959 at 1800 um) does not recur; it was noise.

## Results

`compare_tilt_mc.py --set shallow|mid` processes the runs as the transfer model's report does (carrier removed, then
Gaussian smoothing in path length and the mean over the gate bin) and writes `results_cte/tilt/tilt_mc_<set>_N32.md /
.npz / .png`; the tables there have every gate. The model's columns are empty until the tilted transfer runs have
finished. Numbers below: Poiseuille / skewexp.

1. **Doppler frequency of a gate relative to the single-scattering value 2 K0 sin(angle) v(depth).** It is below 1 from the
   first gates and falls with depth for Poiseuille: 0.955 at 100 um, 0.90 at 300 um, 0.81 at 500 um, 0.71 at 750 um,
   0.64-0.70 at 900-1300 um (the same at 10 and 20 degrees within 0.01 to 750 um). Beyond the velocity maximum the
   frequency stays nearly constant (7.3, 7.3, 7.1, 7.0, 6.9 krad/s at 900-1700 um, 10 degrees) while the local velocity
   falls, so the ratio rises again (0.82 at 1500 um, 1.15 at 1700 um, 10 degrees). For skewexp, whose maximum is at 0.23 mm, the ratio is
   0.94-0.96 to 600 um and rises to 1.1 at 900 um, 1.6 at 1300 um, 3.4 at 1700 um (10 degrees). My reading, not tested: the Doppler
   frequency of multiply scattered light is 2 K0 sin(angle) times a velocity averaged over the scattering events of the
   path, weighted by the momentum each takes, not the velocity at the gate. The transfer model computes this
   frequency (it is a linear functional of the profile); the comparison will test it.
2. **Modulus of g against 0 degrees at the same Z_g.** Tilt slows the decorrelation of the shallow gates: the lags at
   which |g| crosses 0.9 / 0.7 / 0.5 are longer by 3-6 % at 10 degrees and by 14-27 % at 20 degrees at 100-350 um
   (Poiseuille), by 2-4 % and 9-17 % for skewexp at 150-300 um. The difference shrinks with depth: Poiseuille
   20 degrees +9 / +12 / +18 % at 500 um, +4 / +6 / +9 % at 750 um, +1 / +2 / +3.5 % at 1100 um, within 2 % from
   1300 um; skewexp 20 degrees within 2 % from 650 um. Two obvious contributions, both of the right sign and order,
   are that the gate at a given Z_g lies cos(angle) shallower, and that the transverse direction of the beam in
   the plane of the tilt makes an angle with the flow; I have not separated them.
3. **Averaging over a coarse gate without removing the carrier** (what the model's report would do with `--nodemod`)
   shortens the crossing lags of the 50 um gates by 18-28 % (10 degrees) and 42-53 % (20 degrees) at 100 um, by
   2-8 % and 10-26 % at 200 um, 0.2-2 % and 1-8 % at 300 um, and by less than 1 % from 500 um. At the 200 um gates from
   900 um it changes nothing (0.2 % at most), because the Doppler frequency hardly varies with depth there. With
   the carrier removed, the coarse window and a narrow one (bins of +-10 um, 20 um rms) give the same change against
   0 degrees within 1.3 points from 300 um and within 3 points at 100-250 um (Poiseuille); at the 100 um gate of skewexp
   they differ (coarse +8 / +6 / +1 %, narrow +14 / +16 / +17 % at 20 degrees), because the profile is strongly curved
   over the 50 um bin there.
4. **The same at equal depth in the channel** (`compare_tilt_mc.py --depth`: gates of the tilted runs at Z_g = z / cos(angle);
   `results_cte/tilt/tilt_mc_<set>_N32_depth.md`, figure `tilt_mc_lags_depth.png`). About half of the change in result 2
   was the shallower depth of the gate. What remains, crossing lags at 0.9 / 0.5 against 0 degrees: Poiseuille
   20 degrees +10 / +14 % at 150 um, +5 / +14 % at 300 um, +0.5 / +8 % at 500 um, -1 / +3 % at 750 um, within 1.6 %
   at 900-1500 um; Poiseuille 10 degrees +3 / +4 % at 150 um, +0.4 / +2.4 % at 500 um, within 0.6 % from 900 um;
   skewexp 20 degrees +9 / +11 % at 150 um, +3 / +6 % at 300 um, zero near 500 um, then faster than 0 degrees by
   2-3 % (0.9) and 1-2 % (0.5) at 900-1500 um; skewexp 10 degrees +2 / +2.5 % at 150 um, within 1 % from 300 um. The
   early part of the curve (level 0.9) returns to the 0 degree curve at a shallower depth than the late part (0.5).
   The Doppler frequency relative to the single-scattering value is the same at 10 and 20 degrees at equal depth
   (0.952 / 0.951 at 100 um, 0.901 / 0.901 at 300 um, 0.803 / 0.796 at 500 um, 0.704 / 0.685 at 750 um, Poiseuille).
   The 100 um gate of skewexp is not reliable in this comparison (curved profile over the 50 um bin, see result 3).

## Runs to 2600 um along the beam (16 Dec 2026)

The four cases again with `--zgmax 2600` (files `mcC_GX_blood[_skewexp]_zg2600_cap15_tilt<angle>.npz`; 4621, 4589, 4453 and
3789 s, beside 11 CPU processes), so that the gates reach through the far wall (2031 um along the beam at 10 degrees,
2128 um at 20 degrees). The other file name changes the random stream, so these are independent of the runs above.

- **The two sets agree.** Processed alike (`compare_tilt_mc.py --zg 2600`, tables `results_cte/tilt/tilt_mc_<set>_N32_zg2600[_depth].md`),
  at the gates both cover: |g| differs by at most 0.0024 at any gate and lag, the crossing lags by at most 0.36 %
  (0.26 % for the shallow gates), the Doppler frequency by at most 0.2 %. Rms of the difference of |g| over its
  standard error (8 groups each): 0.9-1.4, except Poiseuille 10 degrees at the shallow gates, 2.0 (the errors there
  are 1e-5 to 1e-4; I have not looked further).
- **Deep gates at equal depth** (crossing lags at 0.9 / 0.7 / 0.5 against 0 degrees, errors 0.1-0.3): the tilted curves
  are slightly faster down to and below the wall. Poiseuille 20 degrees -1.5 / -0.3 / +1.7 % at 900 um,
  -1.6 / -1.1 / -0.2 % at 1500 um, -2.0 / -1.7 / -1.2 % at 1900 um, -2.6 / -2.3 / -1.7 % at 2100 um; Poiseuille
  10 degrees within 0.8 % throughout; skewexp 20 degrees -2.4 to -3.1 % (0.9) and -1.2 to -2.2 % (0.5) from 900 to
  2100 um; skewexp 10 degrees -0.5 to -0.8 %. A path to a given depth is 1 / cos(angle) longer (1.5 and 6.4 %).
- **At equal Z_g** the tilted and 0 degree curves of the gates at 1500-2300 um agree within 1 % (Poiseuille) and within
  1.7 % (skewexp, level 0.5 at 20 degrees).
- **Doppler frequency below the wall**: it keeps its value (Poiseuille 10 degrees 6.9, 6.8, 6.7, 6.6 krad/s at
  Z_g = 1700, 1900, 2100, 2300 um; skewexp 8.8, 8.8, 8.7, 8.7 krad/s), where the single-scattering value is zero.

The first caveat below (gates to 2000 um only) applies to the first set of runs, not to these.

## Caveats

- Gates to 2000 um along the beam only (see Geometry); in the mid set the gates at 900-1500 um are clean, the one at
  1700 um has its smoothing window cut at 2 rms on the deep side, 1900-2300 um are missing.
- The 0 degree references are the earlier runs to 6000 um (other seed), not new runs with `--tilt 0`.
- The MC's gate is the real one (4 um, beam radius 30 um), so the tilted runs contain the decorrelation by the gradient
  of the axial velocity across the gate (Uribe-Patarroyo and Bouma, Phys. Rev. E 94, 022604 (2016), Eq. 20); the
  transfer model does not. Estimated size near a Poiseuille wall (shear rate 10 /s): a factor
  exp[-(K0 w v' sin^2(angle) tau)^2 / 4] on |g|, 0.17 krad/s rms at 20 degrees and 0.04 krad/s at 10 degrees, which
  would shorten the crossing lags of the gates at 100-150 um (0.5-1.5 ms) by about 2 % at 20 degrees; smaller than, and
  not separable here from, the differences between the two windows in result 3.
- Cap of 15 degrees, track estimator, matched backdrop only, as the earlier runs.
