# Model C: theta_c convergence (2^26 chains, 15 deg) and the backscatter lobe in the n = 1 term (Claude, 30 Nov 2026)

Reference: 12 mm gated MC (`results_mcG12`, `_zg6000_cap15`). Figure `thc_conv.png` (PS with the lobe in n = 1) and
`thc_conv_nolobe.png`; full tables `thc_conv.md`, `thc_conv_nolobe.md`. Earlier scan: SUMMARY_thc_scan.md.

## What was run

- theta_c = 20 and 15 deg with 2^26 chains (seed 2, independent of the 2^24 seed-1 runs of the scan) for PS 5, PS 10 and
  blood: `modelC_<m>_th<t>_n26.npz`, libraries `paths/paths_<m>_th<t>_n26.npz` (first 2^22 chains, pruned to 99.9 %).
  GPU time 7-23 min per run (blood 15 deg: 23 min).
- n = 1 term with the backscatter lobe for PS (`run_model_c.py --stage n1lobe`, then `combine --lobe`):
  D_L(z_m, u, tau) = C(z_m, tau) D(z_m, u, tau), with C = G(EHF + lobe) / G(EHF), both with the same forward kernel
  b_<theta_c (ehf_backscatter.EHFback, panel nodes as in iterate_lobe.py, 97 nodes), on planes every 50 um. Files
  `n1lobe_<m>_th<t>.npz`, `modelC_<m>_th<t>[_n26]_lobe.npz`. C(tau = 0) is 0.71-0.82 at 0.3 mm and 0.66-0.72 at 1.9 mm.
- `ehf_delay.EHFdelay` can now carry a static separation at the backscattering plane (lobe nodes) in `moments` and
  `delay_density(..., nodes=...)`; the default path is unchanged (bit-identical; checked below).

## Checks

| check | result |
|---|---|
| plane factor vs the exact lobe inside the delay model (PS 10, 30 deg), 300 um | integral over u identical (0.7082 at tau = 0); mean delay 2.64 -> 2.48 um, sd 4.31 vs 4.33 um |
| same, 1000 um | integral 0.6898 (exact) vs 0.6849 (factor); mean delay 52.6 vs 54.2 um, sd 45.3 vs 45.5 um |
| cost of the exact version | ~60x model A (5-6 h CPU per medium and angle); not used |
| patched ehf_delay, n = 1 term vs the stored files | identical (combine asserts <= 1e-9; threaded re-run: deviation 0) |
| blood 20 deg, 2^26 (seed 2) vs 2^24 (seed 1) | rates agree within 2-3 % (the 2^24 noise) |
| sampled wide fraction vs 1 - b_f(0), 15 deg | 0.13554 vs 0.13557 (blood), 0.29920 vs 0.29923 (PS) |
| library eval vs run (n26 runs) | unpruned <= 7.5e-6, pruned <= 7.9e-4 of max G |
| statistical error of G(Z_g, 0), 2^26 (blood) | 20 deg: 0.1-1.1 % to 0.7 mm, 2.2-3.6 % deeper; 15 deg: 0.2-1.7 % and 3-7 % |

## Blood (no lobe needed: the GK lobe is flat), model / MC

| theta_c | rate 0.3 / 0.5 / 0.7 / 1.0 / 1.3 / 1.6 / 1.9 mm | signal (absolute), same depths |
|---|---|---|
| 30 (2^24) | 1.06 / 1.06 / 1.05 / 1.06 / 1.07 / 1.11 / 1.13 | 1.00 / 1.01 / 0.98 / 0.99 / 0.96 / 0.90 / 0.91 |
| 20 (2^26) | 1.02 / 0.98 / 0.97 / 0.99 / 0.98 / 1.00 / 1.07 | 1.04 / 1.09 / 1.09 / 1.08 / 1.00 / 1.00 / 0.99 |
| 15 (2^26) | 0.98 / 0.94 / 0.92 / 0.97 / 1.00 / 1.05 / 0.94 | 1.08 / 1.13 / 1.07 / 1.08 / 1.06 / 1.21 / 0.95 |

## PS with the lobe in n = 1, model / MC (without the lobe in brackets where it matters)

| medium, theta_c | rate 0.1 / 0.3 / 0.5 / 0.7 / 1.0 / 1.3 / 1.6 / 1.9 mm | signal, same depths |
|---|---|---|
| PS 5, 60 | - / 1.00 / 0.99 / 0.93 / 0.99 / 1.06 / 1.04 / 1.14 | 1.00 / 1.00 / 0.98 / 0.94 / 0.84 / 0.83 / 0.81 / 0.84 |
| PS 5, 30 | - / 0.99 (1.14) / 1.00 / 0.99 / 1.10 / 1.18 / 1.09 / 1.16 | 0.99 (1.17) / 0.99 (1.25) / 0.97 / 0.95 / 0.89 / 0.91 / 0.91 / 0.98 |
| PS 5, 20 | - / 0.97 / 0.98 / 1.00 / 1.11 / 1.16 / 1.10 / 1.08 | 0.98 / 0.96 / 0.93 / 0.89 / 0.88 / 0.91 / 0.97 / 1.04 |
| PS 5, 15 | - / 0.99 / 1.04 / 1.10 / 1.11 / 1.06 / 1.01 / 1.05 | 0.99 / 0.97 / 0.95 / 0.93 / 0.92 / 0.98 / 1.06 / 1.00 |
| PS 10, 60 | 1.00 / 0.99 / 1.05 / 1.18 / 1.24 / 1.13 / 1.03 / 1.11 | 1.00 / 0.99 / 0.92 / 0.88 / 0.88 / 0.84 / 0.79 / 0.73 |
| PS 10, 30 | 0.97 (1.23) / 1.00 / 1.08 / 1.14 / 1.09 / 1.06 / 1.02 / 1.17 | 0.99 (1.26) / 0.97 (1.31) / 0.94 / 0.95 / 0.98 / 1.02 / 1.00 / 1.01 |
| PS 10, 20 | 0.94 / 0.98 / 1.04 / 1.03 / 0.97 / 0.93 / 1.03 / 0.99 | 0.96 / 0.90 / 0.90 / 0.96 / 1.06 / 1.07 / 1.07 / 1.00 |
| PS 10, 15 | 0.98 / 1.01 / 1.04 / 1.03 / 0.94 / 0.92 / 0.98 / 1.07 | 0.97 / 0.93 / 0.97 / 1.05 / 1.11 / 1.05 / 1.02 / 1.15 |

Order fractions with the lobe (MC tally Hwide): PS 10 at 1.9 mm, 60 deg: C 0.509 / 0.276 / 0.137 / 0.077 against MC
0.437 / 0.320 / 0.162 / 0.081 (without the lobe C was 0.590 / 0.231 / 0.114 / 0.065); 30 deg, 1.9 mm: C 0.042 / 0.077 /
0.161 / 0.720, MC 0.030 / 0.091 / 0.156 / 0.724. PS 5 at 1 mm, 30 deg: C 0.705 / 0.200 / 0.073 / 0.021, MC 0.712 / 0.202 /
0.064 / 0.022.

## Reading

1. **The lobe removes the PS excess of the n = 1 term.** The absolute PS signal goes from 1.0-1.3 to 0.88-1.07 of the
   MC (theta_c 15-30; one deep 15 deg point 1.15), and the shallow PS rate excess disappears (PS 5 at 0.3 mm: 1.14 -> 0.99; PS 10 at 0.1 mm:
   1.23 -> 0.97 at 30 deg). The order fractions now match the MC tally in PS as they did in blood. This confirms the
   correction of SUMMARY_thc_scan.md: the PS problem was the n = 1 backscatter lobe, not the multi-wide orders.
2. **PS 10 is converged in theta_c at 20 deg** within the noise: 20 and 15 deg agree within 4 % in rate to 1.3 mm and
   within the noise deeper (0.92-1.07 of the MC to 1.9 mm). **PS 5 is not quite**: 30 and 20 deg give 1.08-1.18 in rate
   from 1 to 1.9 mm, 15 deg 1.01-1.11, and from 0.5 to 0.7 mm 15 deg is 6-10 % above 20 deg. In PS 5 the n = 1 term
   still carries 70 % of the signal at 1 mm (30 deg), so its remaining errors (Gaussian-cumulant delay, lobe applied per
   plane) dominate there.
3. **Blood is not converged in theta_c.** The mid-channel rate falls monotonically with theta_c: at 0.5-0.7 mm 1.20-1.28
   (60 deg), 1.05-1.06 (30), 0.97-0.98 (20), 0.92-0.94 (15). The step from 20 to 15 deg (-4 to -5 % at 0.3-0.7 mm) is about
   2-3 times the estimated statistical error of these rates (1.5-2 %); deeper (1.0-1.6 mm) 20 and 15 deg agree within the noise. The signal is 0.97-1.09 at
   20 deg and 0.95-1.21 (noisy) at 15 deg. The rate crosses the MC between 30 and 20 deg, so model C still has an error
   that depends on theta_c and changes sign; 20 deg agrees best with the MC (0.97-1.02 to 1.6 mm, 1.07 at 1.9 mm).
   Untested candidates for the remaining error, all in the treatment of the forward part below theta_c: (a) the in/out
   legs of n >= 2 are vertical and carry no path delay; (b) gamma_end evaluates the forward-kick decorrelation on axis,
   decoupled from the beam overlap X (the EHF couples them through the start separation); (c) the mid-legs carry no
   lateral forward spreading in X.
4. **Choice for the inversion: theta_c = 20 deg** for all media, PS with the lobe. This was chosen on agreement with the
   MC, not on convergence; blood is also inverted at 30 deg to show how much the choice matters.

## Caveats

- MC reference: 15 deg junction cap (power bias up to 3.8 % at 1.5-2 mm), matched backdrop.
- The lobe factor is computed with the plain EHF per plane and multiplies model A's delay density; within a plane the
  correlation between delay and arrival angle is left out (check above: 3 % in the mean delay at 1 mm).
- 15 deg runs are noisy deep (se 3-7 %); rates from the 1/e crossing amplify the noise.

## Reproduce

```
python run_model_c.py --media blood ps10 ps5 --thc 20 15 --nchain 67108864 --seed 2 --label _n26 --reuse-n1 --jobs 3
python run_model_c.py --stage n1lobe --media ps5 --thc 30        # one process per medium and angle, ~17 min each
python run_model_c.py --stage combine --media ps5 ps10 --thc 60 45 30 20 --lobe
python run_model_c.py --stage combine --media ps5 ps10 --thc 20 15 --label _n26 --lobe
python plot_thc_scan.py --runs 60 45 30 20:_n26 15:_n26 --lobe --out results_modelC/thc_conv
```
Inside the activated environment (`call D:\users\Gijs\Flow\env.bat`, then `cd /d` to this folder).
