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

# Five more cases: out-of-family profiles and a static backdrop of half mu_s (Claude, 3 Dec 2026)

Requested by Gijs (3 Dec 2026), `run_mc_xprof.bat`, for the kernel-model tests (results_kernel/param, results_kernel/mus).
Settings as above (GK alpha 0.49, mu_s 35/mm in the channel, gates to 6 mm, 15 deg cap, 10^7 walk pairs), but
`--seed 2`, so the walks are independent of the seed-1 runs above (baseline, skew, D1000, static).
- **skewexp**, **blunt3**: profiles outside the kernel model's parametric family (`kernel_closure.xprofile`; skewexp
  strongly skewed with a steep gradient at the probe-side wall, blunt3 = v_max (1 - |u|^3)), each with the matched and
  the static backdrop (`--profile`).
- **musb17.5**: Poiseuille, static backdrop with half the channel's mu_s, 17.5/mm, same phase function and refractive
  index (`--mus-bottom 17.5`, two-layer free paths, checked in `test_mc_gated_layers.py`).

| case | file | run time | rel. error of G(Z,0) at 0.5 / 1 / 1.5 / 2 / 3 / 4 / 6 mm |
|---|---|---|---|
| skewexp matched | `mcC_GX_blood_skewexp_zg6000_cap15.npz` | 5559 s | 0.001 / 0.005 / 0.008 / 0.010 / 0.019 / 0.009 / 0.021 |
| skewexp static | `mcC_GX_blood_static_skewexp_zg6000_cap15.npz` | 6149 s | 0.000 / 0.003 / 0.004 / 0.007 / 0.014 / 0.022 / 0.014 |
| blunt3 matched | `mcC_GX_blood_blunt3_zg6000_cap15.npz` | 7787 s | 0.001 / 0.005 / 0.006 / 0.006 / 0.011 / 0.013 / 0.019 |
| blunt3 static | `mcC_GX_blood_static_blunt3_zg6000_cap15.npz` | 5038 s | 0.001 / 0.003 / 0.005 / 0.006 / 0.006 / 0.006 / 0.023 |
| musb17.5 | `mcC_GX_blood_static_musb17.5_zg6000_cap15.npz` | 8838 s | 0.001 / 0.004 / 0.008 / 0.004 / 0.008 / 0.006 / 0.024 |

The musb17.5 run time includes about an hour of slow-down: from 22:07 to 23:00, 24 CPU jobs of another session ran
on the same machine and starved the GPU job's host thread (the last million walk pairs took 59 min instead of about 10).
The data are not affected.

## Checks (scratch comparison of 1/e rates and G(Z_g, 0), pairs at the same gates)

- The static and matched runs of one profile have the same seed, so they share every walk until it goes below 2 mm.
  Rate ratio static / matched at Z_g <= 1.9 mm: 0.992-1.002 (skewexp), 0.999-1.008 (blunt3); power 0.98-1.00.
- musb17.5 against the seed-1 static run (independent walks): rate 0.999-1.004 and power 0.997-1.009 at Z_g <= 1.9 mm.

## Observations: what the backdrop's mu_s does to the data

Rate ratio (band mean over gates) and power ratio G(Z_g, 0) at single gates:

| pair | rate 2-3 mm | rate 3-4 mm | rate 4-6 mm | power 2.9 / 4 / 5 / 5.9 mm |
|---|---|---|---|---|
| Poiseuille static / matched (seed 1) | 1.011 | 1.061 | 1.116 | 1.10 / 1.41 / 1.93 / 2.59 |
| musb17.5 / matched (seeds 2 / 1) | 1.005 | 1.035 | 1.079 | 1.04 / 1.16 / 1.57 / 1.95 |
| musb17.5 / static (seeds 2 / 1) | 0.995 | 0.975 | 0.967 | 0.94 / 0.83 / 0.82 / 0.76 |
| skewexp static / matched | 1.003 | 1.029 | 1.030 | 1.12 / 1.53 / 1.98 / 2.69 |
| blunt3 static / matched | 1.017 | 1.098 | 1.194 | 1.11 / 1.46 / 1.94 / 2.37 |

(sd of the rate ratio over gates within a band 0.011-0.045.)
- To 3 mm the backdrop changes the rate by at most 1-2 %; the mu_2 information in the decorrelation lies below 3 mm,
  where half mu_s gives about half the static backdrop's rate excess (3.5 against 6 % at 3-4 mm, 8 against 12 % at 4-6 mm).
- The power is far more sensitive to the backdrop than the rate: G(Z_g, 0) static / matched is 1.10 at 2.9 mm and
  1.4-2.6 at 4-6 mm, and half mu_s lies in between. The kernel fits so far use g = G / G(0) only.
- The rate excess of the static backdrop depends on the profile (skewexp 3 %, Poiseuille 6-12 %, blunt3 10-19 % at
  3-6 mm), the power excess hardly.
