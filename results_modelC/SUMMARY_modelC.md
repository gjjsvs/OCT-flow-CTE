# Model C, path-integral version: wide events to all orders (Claude, 27 Nov 2026)

Reference: 12 mm gated MC (`results_mcG12`, `mcC_GX_<medium>_zg6000_cap15.npz`, 15 deg cap). Media: PS 4 um Mie 5/mm and
10/mm, blood (GK alpha 0.49, 35/mm). n = number of wide (> 60 deg) events.

## Why the slab solver was replaced

`model_c.py` (`SlabCTE`, discrete ordinates in kappa and path-length Fourier omega) failed at n = 2 because of ray
effects. The flight factor exp(-i kappa.s_perp l) has kappa l up to about 200, because kappa_max = 0.2/um is needed for
the ballistic beam and l is about 1 mm. Expanding it in azimuth gives J_m(kappa s_perp l), which needs m up to about
kappa s_perp l, i.e. 150-200 modes. A P_N solver in azimuth would therefore not have been cheaper than about 300
discrete azimuths; the polar grid has the same problem. `SlabCTE` is kept for reference only.

## Method (`model_c_path.py`, class `WidePaths`; `run_model_c.py`)

Same physics as model B: phase function split at 60 deg; in/out legs are the dressed paraxial beams; the overlap
X(z1, zn, d) is exact via J0; legs carry the forward-kick decorrelation gamma and the beam transit factor; Doppler
phase k tau P at the wide events. The difference is that all orders n >= 2 are summed by Monte Carlo over chains of wide
events in real space:

- Sampling is analog in the wide kernel: z1 from a mixture of uniform and exp(-mu_w z), directions from p_w/(1 - b_f(0)),
  flight lengths from mu_w exp(-mu_w l). Intermediate vertices then carry weight 1.
- At every vertex n >= 2 the chain scores W = p_w(s -> up) X(z1, zn, d) / (f(z1) p(pi)) (EHF units) at Z_g = L/2,
  with L = z1 + sum l + zn. One run gives every gate depth.
- Chains die when they leave 0 <= z <= 2 mm (transparent top, matched bottom) or when L can no longer stay <= 4.1 mm.
- n = 1 is not recomputed: G1 (model A with b_<60) and the plain EHF are taken from `results_modelB`.
- Runs used 2^24 chains per medium, 50 um Z_g bins centred on the B grid, and took 1.5-2 min per medium on the RTX A4500 (verasonics3; this line said RTX 3090 until 10 Dec 2026, which was wrong:
  the runs were made on 27 Nov after the move, see env_report.txt).

## Validation

| check | result |
|---|---|
| sampled wide fraction vs 1 - b_f(0) | 0.032825 vs 0.032827 (PS), 0.02098 vs 0.02098 (blood) |
| n = 2 vs B (QMC 2^14), tau = 0 | PS 5: 0.94 +- 0.07 / 0.99 +- 0.04 / 1.03 +- 0.02 (300 / 1000 / 1700 um); blood: 1.00 / 0.99 / 1.00 / 1.01 (300 / 1000 / 1500 / 1900 um) |
| n = 2 vs B, g(tau) | identical to 3 digits (PS 5, three lags, three depths) |
| n = 3 vs B, tau = 0 | blood 0.84 +- 0.04 (300 um), 0.99-1.03 deeper; PS 5 within the (large, 25-45 %) shallow error, 0.99 at 1700 um |
| statistical error of G2 + G3 + G4p (2^24 chains) | < 2 % at every gate |
| last-bin artefact | first run clipped scores with Z_g > 2025 um into the 2000 um bin; fixed (dropped), rerun; only that bin changed |

The test-run comparison used 2^20 chains (`c_test.py` in the session scratchpad, not kept); the production npz files
hold G2B and G3B next to G2 and G3 for re-checking.

## Signal fractions by wide order (`orders_C_vs_MC.md`)

The MC tally is `Hwide` at 60 deg, over a 100 um window, normalised over n >= 1. The MC n = 0 share is at most 0.011.

| medium, Z_g | MC n = 1 / 2 / 3 / >= 4 | C | B (n <= 3) |
|---|---|---|---|
| blood 1000 um | 0.347 / 0.332 / 0.196 / 0.125 | 0.342 / 0.359 / 0.168 / 0.131 | 0.394 / 0.415 / 0.191 |
| blood 1900 um | 0.109 / 0.213 / 0.245 / 0.433 | 0.114 / 0.194 / 0.202 / 0.490 | 0.227 / 0.383 / 0.391 |
| PS 10 1900 um | 0.437 / 0.320 / 0.162 / 0.081 | 0.590 / 0.231 / 0.114 / 0.065 | 0.634 / 0.248 / 0.118 |
| PS 5 1900 um | 0.760 / 0.189 / 0.043 / 0.009 | 0.829 / 0.137 / 0.028 / 0.006 | 0.835 / 0.138 / 0.027 |

- **Blood:** C reproduces the MC order mix at every depth, including n >= 4 = 0.43-0.49 at 1.9 mm. Truncating at n = 3
  was the main defect of B in blood.
- **PS:** orders n >= 2 are about 1/3 too weak relative to n = 1 in both C and B. This is not truncation: n >= 4 is
  small. It is a per-order normalisation of the multi-wide terms.

## Forward comparison (`results_models/models_forward_mcG12_C.png/.md`)

The signal uses one scale for all models (MC / EHF over 100-200 um). Table entries are model / MC.

| medium | Z_g (um) | rate B | rate C | power B | power C |
|---|---|---|---|---|---|
| PS 5 | 1000 / 1600 / 1900 | 1.01 / 1.00 / 1.11 | 1.01 / 1.00 / 1.11 | 0.97 / 0.89 / 0.91 | 0.97 / 0.90 / 0.92 |
| PS 10 | 700 / 1000 / 1300 / 1900 | 1.13 / 1.20 / 1.09 / 1.07 | 1.13 / 1.21 / 1.10 / 1.08 | 0.91 / 0.85 / 0.78 / 0.60 | 0.91 / 0.86 / 0.80 / 0.65 |
| blood | 700 / 1000 / 1300 / 1600 / 1900 | 1.29 / 1.38 / 1.36 / 1.24 / 1.31 | 1.28 / 1.35 / 1.35 / 1.27 / 1.33 | 0.80 / 0.67 / 0.52 / 0.40 / 0.31 | 0.85 / 0.77 / 0.70 / 0.65 / 0.61 |

## Reading

1. **Blood signal.** Higher orders roughly double the deep signal in blood: 0.31 -> 0.61 of the MC at 1.9 mm.
   Because the order mix now matches the MC, the remaining deficit of 0.6-0.8 from 1 mm down is shared by all orders. It
   must sit in what every order has in common: the dressed in/out legs (paraxial forward kernel up to 60 deg, the
   overlap X) and the n = 1 term from model A.
2. **Rates are unchanged.** In blood C is 1.27-1.35 times the MC rate from 0.7 mm down, as B is, and model A (n = 1 only) is
   already at 1.37-1.50. The rate excess therefore comes from the decorrelation per order: leg gamma factors with the
   paraxial forward kernel and the transit factor. It does not come from the order mix. C does not fix the mid-channel
   rates of PS 10 and blood, so an inversion with C would not differ materially from B; it was not run.
3. **PS.** C = B to within 1-5 % in power; orders n >= 4 are negligible to 1.9 mm. The PS deficit of the multi-wide terms
   is a per-order normalisation, not truncation.

The following are hypotheses, not yet tested:

- For the PS per-order deficit: (a) the mid-legs carry no forward lateral spreading in X (d is the geometric displacement),
  and (b) the in/out legs of n >= 2 carry no path delay, while model A's n = 1 does.
- For the blood rate excess: (c) angle saturation (exact kinematics) on the in/out legs, which the paraxial gamma and
  dressing ignore. In stage C (24 Nov) this lowered rates by 0.65-0.83 in the blood transport band.

## Caveats

- The comparison uses gates every 50 um with 50 um bins (B: point values). This makes no visible difference except in
  the shallow n = 3 noise.
- The MC order tally counts events above 60 deg on the actual path, with the 15 deg cap at the junction. The models
  split the phase function at 60 deg, but their forward part (< 60 deg) is paraxial, so "n" is comparable but not
  identical.
- Absolute power is compared after one common scale (100-200 um), as for A and B.

## Reproduce

```
python run_model_c.py                      # -> results_modelC/modelC_<medium>.npz (needs results_modelB), ~5 min GPU
python plot_models_fwd.py --ref results_mcG12 --suffix _zg6000_cap15 --out results_models/models_forward_mcG12_C
python compare_orders_c.py                 # -> results_modelC/orders_C_vs_MC.md
```
Run inside the activated environment (`call D:\users\Gijs\Flow\env.bat`); a bare `flowenv\python.exe` from PowerShell
crashed with 0xC06D007F (delay-load procedure not found) at the first NumPy matrix product: without activation
`flowenv\Library\bin` (MKL BLAS) is not on PATH. Not related to the 260-character path limit.

## Later correction (27 Nov, theta_c scan)

The PS reading above ("orders n >= 2 about 1/3 too weak relative to n = 1", hypotheses (a) and (b)) is wrong. On the
absolute power scale (MC single-scattering normalisation, no fitted factor) the n = 1 term is 1.2-1.5 times the MC,
because of the Mie backscatter lobe, while the multi-wide terms are 0.9-1.0 at theta_c = 30 deg. The one-scale power
ratios in this file (MC / EHF over 100-200 um) absorbed that factor. See SUMMARY_thc_scan.md.
