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

## Accuracy against the number of chains (1 Dec 2026, asked by Gijs; preliminary)

Model C at the true profile (theta_c 20, current model: dressed in/out beams, straight mid legs, leg_diff and end_delay
off) against the gated MC, for N chains. `plot_chain_conv.py` combines the n = 1 term with the wide part of the first N
chains and compares per gate: rate ratio and signal ratio C / MC, and chi2 per point of |g| against the MC data with the
fits' data noise sigma(Z) (1 = data noise only). Preliminary, from the runs on disk: N = 2^22 (the library's own
histogram Hs of the seed-2 run), 2^26 (seeds 2 and 3). `fwd_chain_conv_prelim.png/.md`.

| seed, N | 0.3-1.0 | 1.0-1.6 | 1.6-2.0 | 2.0-2.5 | 2.5-3.0 | 3-4 | 4-5 | 5-6 mm |
|---|---|---|---|---|---|---|---|---|
| rate ratio, 2, 2^22 | 0.982 | 0.996 | 1.012 | 1.090 | 1.055 | 1.053 | 1.061 | 0.946 |
| rate ratio, 2, 2^26 | 0.981 | 0.995 | 1.020 | 1.073 | 1.058 | 1.084 | 1.121 | 0.980 |
| plane-to-plane sd of log rate ratio, 2^22 | 0.047 | 0.058 | 0.101 | 0.161 | 0.142 | 0.194 | 0.301 | 0.409 |
| plane-to-plane sd of log rate ratio, 2^26 | 0.014 | 0.022 | 0.025 | 0.032 | 0.041 | 0.070 | 0.113 | 0.151 |
| chi2 per point vs MC data, 2^22 | 5.48 | 8.16 | 15.7 | 33.3 | 26.9 | 33.5 | 38.4 | 33.8 |
| chi2 per point vs MC data, 2^26 (seed 2 / 3) | 1.52 / 1.44 | 1.94 / 2.70 | 2.72 / 2.83 | 7.69 / 6.16 | 6.22 / 11.6 | 12.2 / 8.30 | 13.4 / 6.57 | 5.88 / 11.0 |
| chain noise alone, one 2^26 estimate | 0.17 | 0.88 | 1.13 | 1.06 | 3.01 | 4.85 | 5.85 | 6.67 |

- The band-mean rates hardly change from 2^22 to 2^26 to 2 mm; the plane-to-plane scatter drops 2.6-5 times (pure
  chain noise would give 4; the MC data's own noise adds to the scatter of the ratio).
- chi2 per point = data noise (1) + chain noise + model bias. At 2^26: to 2 mm the bias is 0-0.6 per point; at
  2.0-2.5 mm about 5 (the 7 % rate excess); beyond 3 mm chain noise and bias are both several times the data noise.
- The signal of model C falls below the MC beyond 2.5 mm (0.81-0.94 at 2^26).
- Queued (`run_chain_conv.bat`, after the leg-diffusion test): seeds 2 and 3 with checkpoints at 2^22 ... 2^26
  (`run_model_c.py --checkpoints`), so that every N has two independent estimates; the seed-2 run repeats the chains
  of `wide_blood_th20_n26` and is checked against its H and Hs. Output `fwd_chain_conv.png/.md`.
- Checkpoint code: `test_chain_checkpoints.py` (`logs/test_chain_checkpoints.log`, CPU): without checkpoints the run is
  identical to the previous code bit for bit; with them H is unchanged, the last checkpoint equals H and the
  checkpoint at the stored-chain count equals Hs exactly.

Reproduce: `python plot_chain_conv.py --src results_modelC/deep6_blood --wide th20_n26 th20_n26s3 --out results_modelC/deep6_blood/fwd_chain_conv_prelim`; `run_chain_conv.bat`.

## Leg-diffusion forward test: the fix does not remove the theta_c dependence (1 Dec 2026)

`run_legdiff_fwd.bat` (run 12:04-13:01; 2^25 chains, seed 2, gates to 6 mm), `compare_legdiff.py` -> `fwd_legdiff.md/png`.
Band means against the gated MC (rate: geometric mean of the rate ratio; signal: absolute scale):

| run | 0.3-1.0 | 1.0-1.6 | 1.6-2.0 | 2.0-2.5 | 2.5-3.0 | 3-4 | 4-5 | 5-6 mm |
|---|---|---|---|---|---|---|---|---|
| rate, C 20, straight legs (2^26) | 0.981 | 0.995 | 1.020 | 1.073 | 1.058 | 1.084 | 1.121 | 0.980 |
| rate, C 30, straight legs (2^26) | 1.064 | 1.083 | 1.118 | 1.171 | 1.198 | 1.211 | 1.212 | 1.203 |
| rate, C 20, leg diffusion + end delay | 0.957 | 0.977 | 0.998 | 1.031 | 1.069 | 1.020 | 1.056 | 1.025 |
| rate, C 30, leg diffusion + end delay | 1.028 | 1.060 | 1.095 | 1.137 | 1.167 | 1.167 | 1.163 | 1.228 |
| rate, C 20, leg diffusion only | 0.973 | 1.000 | 1.018 | 1.042 | 1.007 | 1.084 | 1.044 | 1.083 |
| signal, C 20, straight legs | 1.077 | 1.037 | 0.996 | 0.985 | 0.892 | 0.861 | 0.835 | 0.807 |
| signal, C 30, straight legs | 1.003 | 0.952 | 0.914 | 0.877 | 0.793 | 0.732 | 0.719 | 0.661 |
| signal, C 20, leg diffusion + end delay | 1.169 | 1.174 | 1.153 | 1.153 | 1.136 | 1.151 | 1.144 | 1.221 |
| signal, C 30, leg diffusion + end delay | 1.117 | 1.208 | 1.223 | 1.212 | 1.203 | 1.192 | 1.173 | 1.132 |
| signal, C 20, leg diffusion only | 1.122 | 1.130 | 1.133 | 1.128 | 1.081 | 1.121 | 1.161 | 1.131 |

Seed-to-seed spread of the band means (2^26, |log ratio|): rate 0.001-0.03 to 3 mm, 0.07 at 4-6 mm; signal 0.002-0.055.

- The hypothesis was that the straight mid legs lack the narrow part of the transport rate, and that this causes
  the theta_c dependence of the deep rate excess. If so, the gap between theta_c 30 and 20 should largely close with
  leg diffusion. It does not: rate 30 / 20 minus 1 is 0.07 / 0.08 / 0.10 / 0.10 / 0.09 / 0.14 / 0.10 / 0.20 with both
  options against 0.08 / 0.09 / 0.10 / 0.09 / 0.13 / 0.12 / 0.08 / 0.23 with straight legs.
- At theta_c 20 the deep rate excess becomes smaller (2.0-2.5 mm 1.073 -> 1.031, 3-4 mm 1.084 -> 1.020), but the
  rate at 0.3-1 mm drops to 0.957 and the signal rises 12-22 % at every depth, also at 0.3-1 mm (1.077 -> 1.169),
  where model C with straight legs was within 8 %. The end delay changes little beyond leg diffusion alone.
- Reading: leg diffusion as implemented is not the missing piece. It makes the signal clearly worse and leaves the
  theta_c dependence in place. Recommendation: do not adopt it (decision for Gijs). The theta_c dependence and the
  deep excess remain open; one candidate is double counting of narrow-angle scattering between the gamma_mid factors
  and the diffused geometry, which would also explain the higher signal, but this is not tested.

### Why leg diffusion raises the signal (1 Dec 2026; `legdiff_geometry.py`, `legdiff_orders.py`, logs of the same names)

- Mean leg between wide events (arc length) 1 / mu_w: 292 um at theta_c 20 (median 202 um), 481 um at 30.
- With diffusion the arc length, and so the path delay and the gate, is unchanged by construction. The straight-line
  distance between the two events becomes 1.9 % shorter at 20 deg (287 against 292 um) and 4.8 % at 30 deg. The
  geometry hardly changes.
- The direction does: the rms change of direction over a leg is 19 deg at 20 deg (median 12 deg) and 31 deg at 30 deg,
  as large as theta_c itself (sqrt(D_th / mu_w); D_th = 0.39 and 0.63 rad^2/mm).
- Angular factor of the simplest chain (n = 2, score p(arriving direction -> up)): +4.1 % at 20 deg, +11.6 % at 30 deg.
  p_w falls steeply with angle, so spreading the arriving direction raises the mean score.
- Per order (tau = 0 signal, leg diffusion only / straight, seed 2): at 0.3-1 mm every order gains 3.4-3.7 %, as the
  n = 2 estimate. Deeper the gain grows with path length: n >= 4 (all of the signal beyond 1 mm) +10 / +17 / +30 / +44 %
  at 1-2 / 2-3 / 3-4.5 / 4.5-6 mm. Long chains lose their directional memory faster, turn around more often and stay
  in the 2 mm medium instead of leaving it; mean wide order 2.79 -> 2.83.
- Open: physically the narrow deflections exist in the MC too, and leg diffusion restores the missing part of the
  transport rate (mu_s (1 - g) instead of mu_s (1 - g) - D_th / 2, 14 % more at 20 deg). That it overshoots the signal
  by 12-22 % suggests that the straight-leg agreement rested partly on a compensating error elsewhere in model C. The
  in/out legs also omit the angular spread at the first and last wide event (directions taken as exactly down / up);
  adding it would raise the signal further, so it is not the compensation. Not resolved; a per-order comparison with
  the gated MC (tallying events > 20 deg) would locate the order that is off.

### Per-order comparison with the MC at 30 deg (1 Dec 2026; `compare_orders_abs.py`, `orders_abs_th30.md`)

Absolute signal per number of events above 30 deg, model C at theta_c 30 / gated MC (MC tally Hwide at 30 deg), band
sums:

| band | MC share n = 0 / 1 / 2 / 3 / >=4 | straight legs: n = 1 / 2 / 3 / >=4 / total | leg diffusion + end delay |
|---|---|---|---|
| 0.3-1 mm | 0.000 / 0.400 / 0.285 / 0.159 / 0.157 | 0.96 / 1.05 / 1.04 / 1.00 / 1.00 | 0.96 / 1.17 / 1.14 / 1.06 / 1.06 |
| 1-2 mm | 0.000 / 0.012 / 0.042 / 0.084 / 0.863 | 1.16 / 0.96 / 1.01 / 0.94 / 0.95 | 1.16 / 1.75 / 1.54 / 1.15 / 1.21 |
| 2-3 mm | 0.000 / 0.000 / 0.001 / 0.004 / 0.995 | 3.56 / 0.44 / 0.67 / 0.85 / 0.85 | 3.56 / 4.31 / 3.20 / 1.19 / 1.21 |
| 3-4.5 mm | 0 / 0 / 0 / 0 / 1.000 | - / 0.03 / 0.08 / 0.73 / 0.73 | - / 14.6 / 10.1 / 1.19 / 1.19 |
| 4.5-6 mm | 0 / 0 / 0 / 0 / 1.000 | - / - / 0.02 / 0.69 / 0.69 | - / - / 182 / 1.15 / 1.15 |

- Straight legs are right per order to 2 mm (0.94-1.05; n = 1 at 1-2 mm 1.16 on a 1 % share). Below the channel the
  signal is too low, and all of it is in the long paths with >= 4 wide events (0.85 / 0.73 / 0.69).
- With leg diffusion and end delay the low orders overshoot already at 0.3-1 mm (n = 2: 1.17), where straight legs
  are right, and n >= 4 overshoots by 15-21 % below the channel. Paths with few wide events at deep gates (only
  possible with long, delayed legs) are produced 3-180 times too often: the delay of the dressed legs is too large in
  the tail, or applied where the MC has none.
- So the error is not one compensating term at shallow depth: straight legs miss transport in long paths, and the two
  options add too much, in the low orders and in the delay. Separating the two options (leg diffusion alone at 30 deg)
  and an MC tally at 20 deg are the next comparisons.
- Queued at the end of the GPU queue (Gijs, 1 Dec 2026): `run_order_checks.bat`, checks #2 (leg diffusion alone and end
  delay alone at 30 deg, end delay alone at 20 deg) and #3 (blood gated MC rerun with an event tally at 20 deg, same
  walks as results_mcG12; `run_mc_gated.py --wide`, checked bit for bit on a small CPU run), then
  `orders_abs_th30_split.md` and `orders_abs_th20.md`.

### Accuracy against the number of chains: full result (1 Dec 2026, `run_chain_conv.bat`, 13:01-13:58)

Seeds 2 and 3, checkpoints at 2^22 ... 2^26 chains (`fwd_chain_conv.png/.md`, replaces the preliminary figure). The
seed-2 checkpoint run reproduces the original run: its 2^22 and 2^26 values equal Hs and H of `wide_blood_th20_n26`
(plot_chain_conv.py checks this to 1e-9 and would stop otherwise).

chi2 per point of |g| against the MC data (data noise units; seed 2 / seed 3), and the chain noise of one estimate
(half the seed difference):

| N | 0.3-1.0 | 1.0-1.6 | 1.6-2.0 | 2.0-2.5 | 2.5-3.0 | 3-4 | 4-5 | 5-6 mm |
|---|---|---|---|---|---|---|---|---|
| 2^22 | 5.5 / 4.0 | 8.2 / 11.4 | 15.7 / 13.6 | 33 / 41 | 27 / 19 | 34 / 20 | 38 / 65 | 34 / 34 |
| 2^23 | 3.2 / 2.0 | 4.3 / 7.9 | 5.7 / 8.8 | 12 / 26 | 16 / 44 | 44 / 14 | 24 / 65 | 22 / 33 |
| 2^24 | 1.8 / 1.8 | 4.4 / 4.8 | 5.3 / 4.7 | 6.3 / 15 | 8.4 / 20 | 29 / 21 | 21 / 29 | 13 / 26 |
| 2^25 | 1.4 / 1.7 | 3.6 / 4.6 | 2.7 / 2.7 | 6.1 / 9.2 | 5.5 / 15 | 22 / 16 | 14 / 12 | 11 / 15 |
| 2^26 | 1.5 / 1.4 | 1.9 / 2.7 | 2.7 / 2.8 | 7.7 / 6.2 | 6.2 / 12 | 12 / 8.3 | 13 / 6.6 | 5.9 / 11 |
| chain noise, 2^22 | 3.29 | 7.09 | 18.1 | 30.3 | 13.4 | 20.2 | 48.5 | 36.8 |
| chain noise, 2^24 | 0.61 | 1.64 | 3.33 | 7.01 | 11.1 | 20.3 | 24.3 | 13.2 |
| chain noise, 2^25 | 0.36 | 1.63 | 1.26 | 3.41 | 4.70 | 11.9 | 10.9 | 9.23 |
| chain noise, 2^26 | 0.17 | 0.88 | 1.13 | 1.06 | 3.01 | 4.85 | 5.85 | 6.67 |

- The chain noise falls about as 1/N to 2 mm (0.3-1 mm: 3.3 / 1.9 / 0.61 / 0.36 / 0.17). Deeper it falls more slowly
  between 2^22 and 2^24 (heavy tails: a few chains dominate, and a small sample underestimates them), then as 1/N.
- chi2 = 1 (data noise) + chain noise + model error. At 0.3-1 mm it reaches its floor of about 1.5 at 2^25: model error
  about 0.3. At 1-2 mm it is still falling at 2^26 (1.9-2.8): model error 0-0.8. At 2-2.5 mm it stops at 6-8 from 2^24
  on: model error about 5, the systematic rate excess. Beyond 2.5 mm model error and chain noise are both several times
  the data noise, and the two seeds differ by up to 2 times in chi2.
- For the inversions: the level of the fit's model (2^25 control-variate chains) has chain noise 0.4-1.6 per point to
  2 mm and 3.4-4.7 at 2-3 mm; the library (2^22) 3-18 to 2 mm and 13-30 at 2-3 mm. More chains help to 2 mm;
  below the channel the model error sets the floor from about 2^24 on.
- The band-mean rates differ between the seeds by up to 0.05 at 2.5-6 mm even at 2^26 (2.5-3.0 mm 1.058 / 1.089).
