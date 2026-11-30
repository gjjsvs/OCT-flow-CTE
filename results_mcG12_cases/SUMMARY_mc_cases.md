# Gated MC, three new blood cases (Claude, 30 Nov 2026)

Requested by Gijs (30 Nov 2026): blood with (1) the baseline channel and speed but a static scattering background,
(2) a 2 mm channel with an asymmetric velocity profile (as in a curved tube), (3) a 1 mm tube with double the flow
velocity in mm/s. Interpretation (stated before the runs):
- **static**: `--bottom static`: blood continues below the 2 mm channel at v = 0 (baseline: matched, non-scattering
  backdrop). Poiseuille, v_max 5 mm/s.
- **skew**: v(z) = v_max (1 - u^2)(1 - 0.8 u) / max, u = 2z/D - 1 (`--skew 0.8`, `invert_global.vprof`); maximum 5 mm/s
  at z = 0.352 D = 704 um (closer to the probe), wall shear 3.6 : 0.4 (near : far) against 2 : 2 for the parabola,
  before normalisation. D = 2 mm, matched backdrop.
- **D1000**: D = 1 mm, Poiseuille, v_max 10 mm/s, matched backdrop below 1 mm.

Everything else as the baseline (`results_mcG12/mcC_GX_blood_zg6000_cap15.npz`): GK alpha 0.49, mus 35/mm, gates to
6 mm, junction estimator with a 15 deg cap, 10^7 walk pairs, batch 16384.

| case | file | run time | rel. error of G(Z,0) at 0.5 / 1 / 1.5 / 2 / 3 mm |
|---|---|---|---|
| skew | `mcC_GX_blood_skew0.8_zg6000_cap15.npz` | 5724 s | 0.001 / 0.005 / 0.005 / 0.011 / 0.014 |
| D1000 | `mcC_GX_blood_D1000_v10_zg6000_cap15.npz` | 4049 s | 0.001 / 0.005 / 0.013 / 0.014 / 0.142 |
| static | `mcC_GX_blood_static_zg6000_cap15.npz` | 4799 s | 0.002 / 0.002 / 0.006 / 0.005 / 0.011 |

Figure `mc_cases.png`, table `mc_cases.md` (`plot_mc_cases.py`): velocity, 1/e rate and G(Z_g, 0) against the baseline.

## Checks

- G(Z_g, 0) does not depend on the velocity. skew / baseline: 0.990-1.010 to 2.5 mm (within the MC noise).
- Gates with Z_g below the depth where the media differ see only paths that turn above it (path length >= 2 z_m):
  - D1000 / baseline power: 0.998-1.006 for Z_g <= 1 mm, then it falls (0.64 at 1.3 mm, 0.35 at 1.9 mm) because there
    is no blood below 1 mm.
  - static / baseline: rate 0.994-1.006 and power 0.989-1.009 for Z_g <= 2 mm.
- Shallow rate follows the wall shear: rate at 100 um is 1.50 x the baseline for skew (near-wall slope ratio 1.60 after
  normalisation; velocity ratio at 100 um 1.52) and 3.70 x for D1000 (wall shear ratio 4; velocity ratio at 100 um 3.79).

## Observations

- **skew**: faster than the baseline above 0.75 mm (1.50 / 1.30 / 1.16 at 0.1 / 0.3 / 0.5 mm), slower from 0.9 to 1.6 mm
  (0.90-0.96), equal at 1.9 mm, 1.04 below 2 mm.
- **D1000**: rate 2.4-2.5 x the baseline below 1 mm. A shoulder at 0.6-0.8 mm (rate about flat at 10.8e3 /s), then a
  second rise from 0.9 to 1.2 mm to 18e3 /s.
- **static**: the static backdrop hardly changes the gates below 2 mm: rate +0.5 to +1.4 %, power -1 to +9 % at
  2.2-2.8 mm. At these gates most of the signal still turns above 2 mm.

## Caveats

- Same estimator, cap and run length as the baseline; the cap (15 deg) and backdrop choices of the baseline apply.
- One realisation per case; the noise figures above are batch estimates.
