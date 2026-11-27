# Model C: scan of the split angle theta_c, absolute power, path library (Claude, 27 Nov 2026)

Reference: 12 mm gated MC (`results_mcG12`, `_zg6000_cap15`). Model C = n = 1 term (model A with the forward kernel cut at
theta_c) + wide events (> theta_c) to all orders (`model_c_path.py`). theta_c = 60, 45, 30, 20 deg; PS 4 um Mie 5/mm and
10/mm, blood GK alpha 0.49 35/mm. Figure and full tables: `thc_scan.png`, `thc_scan.md`.

## Question (Gijs)

Can the paraxial part be relieved by treating smaller angles (e.g. 30 deg) as wide? The 30-60 deg band holds only 4-8 %
of the scattering events but 25-26 % of mus(1-g) (PS Mie 0.26, blood 0.25; 15-30 deg another 0.19 / 0.13). In the
paraxial legs those kicks get path length per depth 1 instead of 1/cos(theta) (1.41 at 45 deg), unbounded angle
accumulation, and the backscatter p(pi) regardless of the arrival angle. B could not test this (its series did not
converge even at 60 deg); C sums all orders, so theta_c is a free numerical parameter.

## New in the code

- `run_model_c.py`: stages n1 (CPU, one process per medium and theta_c, Gaussian-cumulant model A with b_<theta_c),
  wide (GPU) and combine -> `modelC_<medium>_th<thc>.npz`. The first run (`modelC_<medium>.npz`, G1 from B) is kept.
- Absolute normalisation: P0_MC = mus p(pi) (lambda/n)^2 sigma_gate sqrt(2 pi) x G(EHF units), the single-scattering
  relation of `run_mc_gated.py --check` (MC within 1 % of it). No fitted factor. The earlier figures (SUMMARY_models,
  SUMMARY_modelC) used one scale = median(MC / plain EHF) over 100-200 um. That factor is 0.81 (PS 5), 0.74 (PS 10) and
  1.10 (blood) of the absolute one, so it absorbed the PS backscatter-lobe excess (see below).
- Frozen-path library (for inversion): the first 2^22 chains per run, pruned per Z_g bin to 99.9 % of the weight,
  in `results_modelC/paths/` (24-465 MB each, 2.2 GB total, git-ignored, reproducible from the seed).
  `WidePaths.eval_paths` evaluates G(Z_g, tau) for any v(z) from the library. The Doppler variable is linear in v.

## Checks

| check | result |
|---|---|
| theta_c = 60: G1 (n1 stage) vs model B G1 | max deviation below 7e-10 of G1(tau = 0) (identical code path) |
| theta_c = 60: G vs the first model C run | max deviation 2.5e-4 (same seed; float order) |
| sampled wide fraction vs 1 - b_f(0), all 12 runs | agree to 3e-4 relative or better |
| library: eval_paths (unpruned) vs the run's histogram of the same chains | max deviation 4e-7 to 3e-5 of max G (float32 storage) |
| library: pruned (99.9 %) vs same | max deviation 4e-4 to 8e-4 of max G |
| statistical error of G(tau = 0), Z_g >= 300 um, median (max) | 60 deg: 0.1-0.5 % (1.7 %); 30 deg: 0.3-1.8 % (7.5 %); 20 deg: 2.4-5.0 % (13.7 %, PS 10) |

The error grows quickly below 30 deg: at 20 deg nearly all of the signal comes from wide events (0.94-1.00 at 1 mm in
PS 10 and blood), and their scores are heavy-tailed. The 20 deg curves wiggle by +-5-10 % in rate.

## Results, model / gated MC (rate 1/e; signal absolute)

| medium | quantity | plain EHF | C 60 | C 45 | C 30 | C 20 |
|---|---|---|---|---|---|---|
| blood | rate, 0.5-1.9 mm | 1.16-1.37 (2.72 at 1.9) | 1.20-1.35 | 1.14-1.25 | 1.05-1.13 | 0.94-1.04 |
| blood | signal, 0.1-1.9 mm | 0.90 -> 0.11 | 0.92 -> 0.54 | 0.94 -> 0.71 | 0.90-1.01 | 0.89-1.10 |
| PS 10 | rate at 0.7 / 1.0 / 1.3 mm | 1.07 / 1.06 / 0.90 | 1.13 / 1.21 / 1.10 | 1.12 / 1.16 / 1.08 | 1.08 / 1.06 / 1.04 | 0.99 / 0.96 / 0.95 |
| PS 10 | signal at 0.3 / 1.0 / 1.9 mm | 1.38 / 1.20 / 0.69 | 1.39 / 1.16 / 0.87 | 1.37 / 1.16 / 0.91 | 1.31 / 1.10 / 1.03 | 1.11 / 1.09 / 1.08 |
| PS 5 | rate at 0.3 / 1.0 / 1.9 mm | 1.16 / 1.03 / 1.63 | 1.16 / 1.01 / 1.11 | 1.15 / 1.03 / 1.13 | 1.14 / 1.06 / 1.13 | 1.07 / 1.12 / 1.05 |
| PS 5 | signal at 0.3 / 1.0 / 1.9 mm | 1.28 / 1.37 / 1.23 | 1.28 / 1.19 / 1.13 | 1.28 / 1.20 / 1.15 | 1.25 / 1.18 / 1.11 | 1.16 / 1.08 / 1.00 |

Absolute signal split into n = 1 and n >= 2, C / MC. The MC split uses Hwide at the same angle, over 100 um; the MC
n = 0 share is at most 0.011.

| medium, theta_c | 300 um: n=1 / n>=2 | 1000 um | 1900 um |
|---|---|---|---|
| PS 5, 60 | 1.28 / 0.97 | 1.21 / 0.90 | 1.23 / 0.80 |
| PS 5, 30 | 1.27 / 0.94 | 1.28 / 0.91 | 1.43 / 0.98 |
| PS 10, 60 | 1.40 / 0.96 | 1.29 / 0.81 | 1.16 / 0.64 |
| PS 10, 30 | 1.38 / 0.92 | 1.51 / 0.96 | 2.00 / 1.00 |
| blood, 60 | 0.90 / 0.97 | 0.67 / 0.70 | 0.53 / 0.55 |
| blood, 30 | 0.97 / 1.03 | 1.08 / 0.99 | (2.27, share 0.002) / 0.91 |

## Reading

1. **Blood: the paraxial band 30-60 deg caused the rate excess and the signal deficit.** At theta_c = 30 deg C has 1.01-1.13
   times the MC rate and 0.90-1.01 in absolute signal from 0.1 to 1.9 mm, against 1.20-1.35 and 0.54-0.92 at 60 deg.
   The order mix at 30 deg matches the MC tally at all depths (e.g. 1 mm: MC 0.031 / 0.092 / 0.155 / 0.721, C 0.034 /
   0.094 / 0.162 / 0.711). At 20 deg the rate is 0.94-1.04, within the statistical error of that run.
2. **PS: the excess is in the n = 1 term, the Mie backscatter lobe.** On the absolute scale the n = 1 term is 1.2-1.5
   times the MC at every depth (2.0 at 1.9 mm in PS 10 at 30 deg, where n = 1 is 6 % of the signal), already at 50-100 um (plain EHF 1.13-1.31), while the multi-wide terms at 30 deg are
   0.91-1.00. The n = 1 term uses p(pi) for all light arriving within the forward cone (< theta_c), and the PS Mie p
   falls steeply away from pi (the lobe of `ehf_backscatter.py`). This is the effect that the EHF + lobe correction
   already fixed in the PS rate fits. Lowering theta_c moves the lobe region into the explicit events, where p is
   evaluated at the actual angle, so the PS signal excess drops (PS 10, 0.3 mm: 1.38 -> 1.11 at 20 deg).
3. **Mid-channel rates in PS 10** (1.21 at 1 mm with 60 deg) go to 1.06 at 30 deg and 0.96 at 20 deg.
4. **Convergence in theta_c is not established.** From 30 to 20 deg the blood rate still drops by 7-10 % and the PS
   signal by up to 16 % (mainly shallow, 0.3-0.5 mm). This is comparable to, but larger than, the 20 deg statistical error. The PS change is expected
   (lobe); the blood change needs a quieter run at 20 deg and a point at 15 deg.

## Correction of the earlier model C summary

SUMMARY_modelC.md read the PS order fractions as "orders n >= 2 about 1/3 too weak relative to n = 1, a per-order
normalisation of the multi-wide terms", and listed hypotheses (a) and (b) for it. On the absolute scale that reading is
wrong: the dominant error is the n = 1 term being too strong (backscatter lobe). The multi-wide terms are 0.9-1.0 at
30 deg. They are below 1 at 60 deg deep (0.64-0.80), because of the paraxial 30-60 deg band. The order fractions themselves
were correct; only their attribution was not. The earlier one-scale power ratios of A, B and C hid this, because the
fitted scale absorbed the lobe factor.

## Caveats

- MC reference: 15 deg junction cap (power bias up to 3.8 % at 1.5-2 mm), matched backdrop.
- The n = 1 term keeps the Gaussian-cumulant delay of model A (2-4.5 % in rate against the exact quadratic case).
- In/out beams stay vertical and paraxial below theta_c; mid-legs carry no forward lateral spreading in X. Both effects
  shrink with theta_c.
- Rates from the 1/e crossing amplify the noise of the 20 deg runs.

## Reproduce

```
python run_model_c.py --media ps5 ps10 blood --thc 60 45 30 20 --jobs 12   # 37 min: 12 n1 CPU jobs + GPU chains
python plot_thc_scan.py                                                     # -> thc_scan.png / .md (absolute scale)
```
Inside the activated environment (`call D:\users\Gijs\Flow\env.bat`).
