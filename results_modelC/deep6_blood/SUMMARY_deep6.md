# Model C with gates to 6 mm: theta_c scan against the gated MC (Claude, 1 Dec 2026)

Baseline blood (GK 0.49, mu_s 35/mm, g 0.96), 2 mm channel, v_max 5 mm/s, matched backdrop below 2 mm (no scattering
there). Gates below 2 mm collect long paths that turn above 2 mm. MC reference `results_mcG12/mcC_GX_blood_zg6000_cap15.npz`.
Model C forward runs (`run_deep6_fwd.bat`): theta_c 15 / 20 / 25 / 30 deg, 2^26 chains each, seed 2 (theta_c 20 with
a 2^22-chain library for the inversion); theta_c 20 again with seed 3 (independent chains, for the noise).
Figures `fwd_deep6_thc.png` (per gate), `fwd_deep6_seed3.png`; tables `fwd_deep6_thc.md` (selected gates),
`fwd_deep6_bands.md` (band means, `compare_legdiff.py`).

## Band means (rate: geometric mean of the 1/e rate ratio C / MC; signal: absolute scale)

| rate C / MC | 0.3-1 mm | 1-1.6 | 1.6-2 | 2-2.5 | 2.5-3 | 3-4 | 4-5 | 5-6 mm |
|---|---|---|---|---|---|---|---|---|
| theta_c 30 | 1.064 | 1.083 | 1.118 | 1.171 | 1.198 | 1.211 | 1.212 | 1.203 |
| theta_c 25 | 1.024 | 1.041 | 1.059 | 1.130 | 1.126 | 1.154 | 1.141 | 1.147 |
| theta_c 20 | 0.981 | 0.995 | 1.020 | 1.073 | 1.058 | 1.084 | 1.121 | 0.980 |
| theta_c 20, seed 3 | 0.985 | 0.998 | 1.019 | 1.057 | 1.089 | 1.068 | 1.042 | 1.049 |
| theta_c 15 | 0.948 | 0.987 | 0.974 | 0.977 | 1.050 | 1.096 | 1.017 | 0.991 |

| signal C / MC | 0.3-1 mm | 1-1.6 | 1.6-2 | 2-2.5 | 2.5-3 | 3-4 | 4-5 | 5-6 mm |
|---|---|---|---|---|---|---|---|---|
| theta_c 30 | 1.003 | 0.952 | 0.914 | 0.877 | 0.793 | 0.732 | 0.719 | 0.661 |
| theta_c 25 | 1.043 | 1.004 | 0.958 | 0.923 | 0.846 | 0.822 | 0.771 | 0.747 |
| theta_c 20 | 1.077 | 1.037 | 0.996 | 0.985 | 0.892 | 0.861 | 0.835 | 0.807 |
| theta_c 20, seed 3 | 1.080 | 1.031 | 0.985 | 0.966 | 0.943 | 0.887 | 0.849 | 0.872 |
| theta_c 15 | 1.107 | 1.043 | 1.033 | 1.016 | 1.013 | 0.983 | 0.971 | 0.918 |

Noise: the two theta_c 20 seeds differ by 0.1-0.3 % in the band rate to 2 mm, 1.4-2.9 % from 2 to 4 mm and about 7 %
from 4 to 6 mm (signal: 0.2-1.1 % to 2 mm, 2-8 % below). Per gate (50 um) the seed difference is 3-6 % rms at 1-3 mm and
11-23 % at 3-6 mm. The standard error from the gate-to-gate scatter within a band underestimates the seed difference
(by up to 3x at 4-5 mm): neighbouring gates share chains and are correlated. The MC reference noise is common to all rows.

## Reading

1. **The deep rate excess depends on theta_c.** Averaged over 2-4 mm it is +19 % (30 deg), +14 % (25), +7 % (20, both
   seeds) and +4 % (15). theta_c 20 is the best choice from 0.3 to 2 mm, as found before, but no theta_c is right at
   all depths. theta_c 15 is 5 % low at 0.3-1 mm and closest to the MC below 2 mm.
2. **The deep signal deficit depends on theta_c in the same way.** At 5-6 mm the signal ratio is 0.66 (30 deg),
   0.75 (25), 0.81-0.87 (20) and 0.92 (15). Within each theta_c it falls steadily with depth.
3. **Likely cause: the chains have no narrow-angle transport between wide events.** In model_c_path the legs between
   wide events are straight: the narrow events (< theta_c) only decorrelate (gamma_mid) and spread the dressed in/out
   beams, but do not turn the chain. So the narrow part of the transport rate,
   D_th / 2 = mu_s Int_{theta < theta_c} (1 - cos theta) p dOmega, is missing from the chains:

   | theta_c | D_th / 2 (1/mm) | share of mu_s (1 - g) = 1.40/mm | sqrt(l*_C / l*) | rate excess 2-4 mm |
   |---|---|---|---|---|
   | 15 | 0.134 | 0.096 | 1.052 | 1.04 |
   | 20 | 0.195 | 0.139 | 1.078 | 1.07 |
   | 25 | 0.255 | 0.182 | 1.106 | 1.14 |
   | 30 | 0.315 | 0.225 | 1.136 | 1.19 |

   With fewer turns, the chains have a longer transport mean free path l*_C = 1 / (mu_s (1 - g) - D_th / 2). In
   shear flow the phase variance of a diffusive path of length s grows as k^2 Gamma^2 tau^2 s l* (the mechanism of
   diffusing-wave spectroscopy in a shear flow, Wu et al., J Opt Soc Am B 7, 15 (1990),
   doi:10.1364/JOSAB.7.000015). At fixed s the 1/e rate then scales as sqrt(l*), which gives the fourth column.
   The estimate matches the excess at 15 and 20 deg and has the right order, but is 3-5 % short at 25 and 30 deg.
   It is a scaling argument for uniform shear in a deep medium; here the slab is 2 mm thick, about 2.8 l*, and
   the profile is parabolic. A longer l* also lets more light leave through the bottom of the slab, which lowers
   the signal of long paths and fits the signal deficit in reading 2. The in/out legs also lack the path delay
   that model A includes for n = 1 (mean D_th z^2 / 4 per leg). For blood at 20 deg, in and out legs to 1 mm add
   about 100 um to Z_g; this matters mostly at shallow gates.
4. **Fix, implemented as an option and validated, not yet adopted.** `model_c_path.WidePaths(leg_diff=True,
   end_delay=True)`: small-angle kicks in 8 sub-steps per mid leg, |dtheta|^2 ~ Exp(mean D_th l / 8), and a gamma-
   distributed delay of the dressed in/out legs (mean D_th z^2 / 4, var D_th^2 z^4 / 24). The narrow Doppler term
   of a leg is lumped at its end vertex, the reference velocity of gamma_mid, so the path library keeps its form
   (PathEval unchanged). Checks (CPU, `test_model_c_legdiff.py`):
   - with both options off, the result equals the previous code bit for bit (H, Hb, library);
   - transport rate of free chains from the decay of <s_z> with arc length: 1.3991/mm (20 deg) and 1.3987/mm (30 deg)
     with leg diffusion, 1.400/mm expected; without it 1.2043 and 1.0840/mm, expected 1.2052 and 1.0844/mm;
   - single legs from vertical: <2 (1 - cos)> 0.0385 / 0.1136 / 0.3547 at 0.1 / 0.3 / 1 mm against 2 (1 - exp(-D_th l / 2))
     0.0386 / 0.1135 / 0.3540; axial shortening 0.97 / 8.6 / 91.5 um against D_th l^2 / 4 = 0.97 / 8.8 / 97.4 um;
   - delay sampler at 800 um: mean 62.3 um, sd 50.8 um (expected 62.3, 50.9);
   - library evaluation (eval_paths, PathEval) reproduces the run with the options on (max error 5e-7 of the maximum).
   Forward test queued after the inversions (`run_legdiff_fwd.bat`): theta_c 20 and 30 with both options and theta_c 20
   with leg diffusion only, 2^25 chains, then `compare_legdiff.py` -> `fwd_legdiff.md/png`. If the cause is right,
   the theta_c dependence below 2 mm should largely disappear. Whether to use the fix in the inversions is Gijs's choice:
   it changes the physics of model C, and all model-C inversions would have to be rerun.

## Caveats

- The rate is the 1/e crossing of |g|; at the deepest gates |g| decays within a few lags and MC noise in |g| enters.
- The MC reference uses the 15 deg junction cap; its bias is quantified for the power, not for the rate at these depths.
- 2^26 chains per run; noise as above. theta_c 15 has more wide events per path and is noisier at the same chain count.

## Reproduce

```
run_deep6_fwd.bat
python compare_legdiff.py --runs "th30_n26:C 30" "th25_n26:C 25" "th20_n26:C 20" "th20_n26s3:C 20, seed 3" "th15_n26:C 15" --noise th20_n26,th20_n26s3 --out results_modelC/deep6_blood/fwd_deep6_bands
run_legdiff_fwd.bat
```
