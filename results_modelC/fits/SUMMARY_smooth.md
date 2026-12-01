# Exact-model test and smoothing of the wide part over gates (Claude, 1 Dec 2026)

Options 5 and 2 of SUMMARY_invert_cases.md. Baseline blood (GK 0.49, 2 mm channel, v_max 5 mm/s, matched backdrop).

## Option 5: exact-model test, gates to 3 mm

Synthetic data (`make_synth.py`, `run_synth.bat`): model C, theta_c 20, at the true profile, chain seed 3 (2^26 chains,
`deep6_blood/modelC_blood_th20_n26s3.npz`), with complex Gaussian noise at the MC noise level sigma(Z) on g. The fit
uses the seed-2 library (2^22 chains, gates to 3 mm) and the seed-2 control-variate run (2^25 chains) as for the MC
data. So the fit's model and the data differ only in the chain noise of the two models and in the data noise; there is
no physics error.

| fit | chi2/n (true profile, separate seed-2 run) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | sigma_v per band |
|---|---|---|---|---|---|---|
| plain EHF, z 2000 (start) | 28.35 (212) | -3.5 (5.2) | -17.0 (20.7) | -52.8 (54.7) | -12.3 (22.1) | |
| model C 20 deg, gates to 3 mm | 3.17 (3.73) | -0.0 (0.1) | +0.4 (6.8) | -29.5 (30.8) | -10.1 (11.0) | 0.1 / 0.2 / 0.6 / 1.9 |

Errors: median (rms) of v_est - v_true in % of v_max. Outer iterations: chi2/n 5.21 / 3.32 / 3.17; 1-1.5 mm -36.6 /
-32.2 / -29.5 %.

The exact model recovers the profile to 1 mm (within 0.4 %), but not the far half: -30 % at 1-1.5 mm, 50 times the
formal sigma_v. The fitted profile has a lower chi2 than the true profile with the separate run (3.17 against 3.73).

This is not a local minimum. `chi2_true_own.py` (`logs/chi2_true_synth.log`, CPU, 16 min) evaluates both profiles with the
fit's own model, G_big(v_k) + [G_lib(v) - G_lib(v_k)]: chi2/n 3.17 at the estimate and 30.0 at the true profile. The
data chi2 per band 0-0.5 / ... / 2.5-3 mm is 41 / 352 / 663 / 999 / 1369 / 1468 at the estimate and 38 / 561 / 965 /
5563 / 7458 / 32186 at the true profile. One plane, 2850 um, accounts for 28107 of it. The fit's own model is not
reliable that far from v_k: there the v-dependence comes from the 2^22-chain library alone, and at the true profile
its rate differs from the separate 2^26-chain run by -10 / +10 / +33 / -13 % at 1.75 / 1.95 / 2.5 / 2.75 mm (within
3 % to 1.5 mm). With the separate run (independent of the fit's estimate) the true profile scores 3.73, also above
the estimate. Both comparisons say the same thing: under a model with this chain noise, the data are fitted better by
the wrong profile. A better optimiser would not help. The library noise (2^22 chains, 8 times the variance of the
control-variate run) is a second noise channel: it sets the Jacobian and the LM steps, although at the fixed point
the model level is that of the 2^25-chain run.

## Option 5: exact-model test, gates to 6 mm

Same synthetic data and start; library and control-variate run from `deep6_blood` (seed 2, gates to 6 mm); 3.1 h.

| fit | chi2/n (true profile, separate run) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | sigma_v per band |
|---|---|---|---|---|---|---|
| model C 20 deg, gates to 3 mm | 3.17 (3.73) | -0.0 (0.1) | +0.4 (6.8) | -29.5 (30.8) | -10.1 (11.0) | 0.1 / 0.2 / 0.6 / 1.9 |
| model C 20 deg, gates to 6 mm | 10.87 (8.00) | +0.4 (0.9) | -0.1 (4.8) | -32.0 (33.9) | +8.1 (21.3) | 0.2 / 0.3 / 0.4 / 0.6 |

- Outer iterations: chi2/n 14.69 / 11.17 / 10.87; 1-1.5 mm -39.9 / -34.8 / -32.0 %, 1.5-2 mm +0.4 / +5.1 / +8.1 %: still
  moving after three. v_est - v_true at 1.0 / 1.25 / 1.5 / 1.75 / 1.95 mm: -19 / -35 / -24 / +10 / +32 % of v_max
  (gates to 3 mm: -25 / -32 / -11 / -5 / -16 %). The deeper gates do not help; the far wall gets worse.
- chi2/n per 0.5 mm band at the estimate: 1.0 / 1.7 / 5.0 / 5.8 / 7.3 / 11.2 / 9.1 / 24.4 / 8.8 / 26.9 / 11.5 / 17.3 (0 to
  6 mm). The true profile with the separate run scores lower at every band to 3 mm (0.0 / 0.6 / 1.9 / 3.0 / 4.8 / 5.7).
  Below 3 mm both profiles score 9-27 per point, set by the chain noise there.
- With the fit's own model (`logs/chi2_true_synth6.log`) the true profile scores chi2/n 256 against 10.9 at the
  estimate. Two planes dominate it (5.0 mm: +517 000, 5.9 mm: +159 000); at 1.95 / 2.25 / 2.5 mm the rate of the
  wide part differs from the separate run by +23 / -13 / +16 %. The v-dependence of the 2^22-chain library is the
  weak point: at deep gates few chains contribute, and a single chain with a large weight and a v-sensitive Doppler
  phase dominates the variation G_lib(v) - G_lib(v_k). The LM steps follow it.

## Cause: the chain noise of the model is larger than the data noise beyond 1 mm

`smooth_noise_check.py` (`logs/smooth_noise_check.log`): two model-C runs at the true profile that differ only in
the seed (2^26 chains each), compared per point (gate, lag) with the data noise sigma(Z):

| chi2 per point | 0-0.5 | 0.5-1 | 1-1.5 | 1.5-2 | 2-2.5 | 2.5-3 | 3-4 | 4-5 | 5-6 mm |
|---|---|---|---|---|---|---|---|---|---|
| seed 2 - seed 3 | 0.03 | 0.50 | 1.76 | 2.20 | 3.61 | 4.47 | 9.76 | 12.86 | 12.10 |

A fit with 2^25 control-variate chains has model noise of this variance (2 x 2^-26 = 2^-25). Beyond 1 mm it is 2-13
times the data noise variance, and the fit weights residuals by the data noise only. In the synthetic test the data
carry seed-3 chain noise as well (2^26 chains), so the model-data difference there is about 1.5 times the table.
The seed difference of the rate is not correlated between neighbouring gates (autocorrelation -0.20 / +0.01 at 1 / 2
gates, 1-3 mm; the coherence gate is 4 um wide, the gates 50 um apart), so averaging over gates reduces it.

## Option 2: smoothing the wide part over gates

`invert_model_c.smooth_matrix` / `smooth_wide`, flag `--smooth-wide w1 [--smooth-from 1000]`: at gates Z_g >= 1 mm
the normalised wide part G_wide(Z_g, tau) / G_wide(Z_g, 0) (library + control-variate offset) is replaced by a
local straight-line fit over the gates within a window of full width w(Z_g) = w1 Z_g / (1 mm); the amplitude
G_wide(Z_g, 0) is kept (beyond 1 mm the n = 1 part is below 1 % of G(0) in blood, so g hardly depends on it). The
straight line is a running mean inside the gate range and stays unbiased for a linear trend at the deepest gate,
where the window is one-sided. The data are not smoothed. The n = 1 part (EHF + Delta) is deterministic and not
smoothed. The same operator is applied to the separate run for the chi2 of the true profile, and in
`chi2_true_own.py` and `sigma_invert_c.py` when the fit file says so.

Chain noise and smoothing bias (chi2 per point against the data noise; bias = smooth(ref) - ref, with ref the mean
of both seeds with its normalised wide part smoothed hard by a cubic Savitzky-Golay filter over 41 gates):

| w1 (gates per window at 1 / 2 / 3 mm) | | 1-1.5 | 1.5-2 | 2-2.5 | 2.5-3 | 3-4 | 4-5 | 5-6 mm |
|---|---|---|---|---|---|---|---|---|
| none | noise | 1.76 | 2.20 | 3.61 | 4.47 | 9.76 | 12.86 | 12.10 |
| 100 um (3 / 5 / 7) | noise | 0.40 | 0.67 | 0.86 | 0.65 | 1.28 | 2.68 | 1.73 |
| | bias | 0.00 | 0.00 | 0.00 | 0.00 | 0.01 | 0.01 | 0.01 |
| 200 um (5 / 9 / 13) | noise | 0.18 | 0.19 | 0.33 | 0.40 | 0.53 | 1.44 | 2.03 |
| | bias | 0.00 | 0.00 | 0.00 | 0.00 | 0.02 | 0.02 | 0.10 |
| 400 um (9 / 17 / 25) | noise | 0.08 | 0.12 | 0.07 | 0.17 | 0.22 | 0.81 | 1.27 |
| | bias | 0.01 | 0.01 | 0.01 | 0.02 | 0.04 | 0.09 | 0.25 |

Chosen: w1 = 200 um (window 200 um at 1 mm, 400 um at 2 mm, 600 um at 3 mm). It cuts the chain noise 4-12 times to 3 mm
at a bias of at most 0.02 of the data noise variance to 5 mm. That is the noise of about 2^27-2^28 control-variate
chains at the cost of 2^25. Beyond 4 mm the noise stays above the data noise even with smoothing.
The bias estimate uses a reference that still carries some chain noise, so it is an upper estimate of the curvature
effect. Checks of the operator (`smooth_matrix`): rows above 1 mm are the identity, rows sum to 1, a linear trend is
kept exactly (also at the one-sided end); on a smooth test function the change in |g| is below 0.001; white noise of
0.01 in g beyond 2 mm drops to 0.0027 rms.

Caveat: the reduction factors assume that the chain noise of the library and of the control-variate run behave like
that of the forward runs. The library noise enters through G_lib(v) - G_lib(v_k) only and is smoothed as well, but
it starts 8 times larger in variance; if the smoothed fits still fail, a larger library (2^24 chains, about 4 times
the evaluation time) is the next step.

Expected effect on the synthetic test (wiring test of the flag, CPU): chi2/n of the true profile with the separate
seed-2 run against the synthetic data, per band 0-0.5 / ... / 2.5-3 mm:

| model / synthetic truth | 0-0.5 | 0.5-1 | 1-1.5 | 1.5-2 | 2-2.5 | 2.5-3 mm | all |
|---|---|---|---|---|---|---|---|
| unsmoothed / unsmoothed (the failed test) | 0.08 | 1.16 | 2.09 | 5.84 | 3.75 | 9.46 | 3.73 |
| smoothed / smoothed (queued test) | 0.08 | 1.14 | 0.52 | 1.70 | 1.06 | 1.41 | 0.98 |

So with both smoothed, the true profile fits the synthetic data at about the data-noise level, and the test asks the
intended question: can the gates determine the far wall when the model is right?

## The library noise in the v-dependence is larger still

`lib_noise_check.py` (`logs/lib_noise_synth3.log`, CPU, 10 min): the 2^22-chain library of the 3 mm fit is split by
chain id into two independent halves; each gives the variation D_h = G_h(v_true) - G_h(v_est) from the synthetic-test
estimate to the true profile. The chi2 per point of the difference of the resulting |g| (against the data noise) is 4
times the variation noise of the full library (and 16 times that of a 2^24-chain library):

| chi2 per point, step v_est -> v_true | 0.5-1 | 1-1.5 | 1.5-2 | 2-2.5 | 2.5-3 mm |
|---|---|---|---|---|---|
| control-variate run (2^25), unsmoothed (seed table above) | 0.50 | 1.76 | 2.20 | 3.61 | 4.47 |
| library 2^22, unsmoothed | 0.01 | 1.46 | 13.68 | 8.30 | 30.34 |
| library 2^22, smoothed w1 = 200 um | 0.02 | 0.60 | 2.47 | 3.64 | 7.47 |
| library 2^24, smoothed (scaled 1/4) | 0.00 | 0.15 | 0.62 | 0.91 | 1.87 |

- The library noise is heavy-tailed: single planes carry most of it (1.95 / 2.5 / 2.85 / 3.0 mm: 6201 / 4772 / 19770 /
  5173 over the two halves). Smoothing spreads such spikes over the window and cuts the band values 2.4-5.5 times. The
  deepest gates (2.85-3.0 mm) remain the largest, where the window is one-sided.
- This is for one large step (30 % of v_max at 1-1.5 mm). For small steps the variation noise scales with the step,
  but the fit starts from the plain-EHF estimate, which is 53 % low at 1-1.5 mm, and its LM steps cross that
  distance with the library's v-dependence.
- So the smoothed fits queued below are expected to be limited by the library noise beyond 1.5 mm (2.5-7.5 per point
  with w1 = 200 um). A library of 2^24 chains with the same smoothing would bring it to 0.2-1.9 per point to 3 mm. That
  needs a forward run storing 2^24 chains (about 92 M vertices for gates to 3 mm) and a chunked PathEval: the present
  one holds per-vertex arrays for all vertices on the GPU at once (about 0.5 kB per vertex at the peak, 23 M
  vertices now). This choice is for Gijs (GPU hours, longer fits).

Queued 1 Dec 2026 (approved by Gijs; `run_lib24.bat`, `results_modelC/lib24_spec_blood.json`): a 2^24-chain library for gates to
3 mm (forward run of 2^24 chains, seed 2, nested with the existing runs; about 40 min) and the exact-model test and
the MC fit with it, smoothed. For this the library evaluation can now run in blocks of whole chains
(`PathEval(chunk=)`, flag `--lib-chunk`; `WidePaths.eval_paths_chunked` for the one-off library checks in
run_model_c.py, one block on the GPU at a time). Checks (`test_patheval_chunk.py`, `logs/test_patheval_chunk.log`,
2.2 M-vertex subset of the 3 mm library): chunk None identical bit for bit to the previous PathEval; 5 or 22 blocks
within 5e-12 of the maximum; blocks cut at chain starts only, also for chains longer than the chunk. The
leg-diffusion regression test (`test_model_c_legdiff.py`) gives the same numbers as before. Estimated GPU memory of
a resident 92 M-vertex library: about 10 GB stored plus about 4 GB per 10 M-vertex block during an evaluation.

## Queued (`run_smooth_wide.bat`, after the leg-diffusion forward test and `run_lib24.bat`)

Order on the GPU from 1 Dec 2026: static retry (running), leg-diffusion forward test, `run_lib24.bat` (2^24-chain
library; exact-model test and MC data, gates to 3 mm, smoothed), then the three runs below with the 2^22-chain
library, which serve as the comparison for the library size.

1. Synthetic data with the same smoothing of the seed-3 truth (`make_synth.py --smooth-wide 200`), so that its own
   chain noise is cut as well; exact-model test with gates to 3 mm, smoothed model (`_n26w200`).
2. MC data, gates to 3 mm, smoothed model (`invc_blood_zg6000_cap15_C_th20_z3000_n26w200`), to compare with the
   unsmoothed fit `_n26` (+38.8 % at 1.5-2 mm).
3. MC data, gates to 6 mm, smoothed model (`invc_blood_zg6000_cap15_C_th20_z6000_n26w200`), to compare with the
   unsmoothed fit `_n26` (run_deep6_invert.bat).

## Reproduce

```
run_synth.bat
python chi2_true_own.py results_modelC/fits/invc_blood_synthC20s3_zg6000_cap15_C_th20_z3000_n26.npz@results_modelC/deep_blood/modelC_blood_th20_n26.npz
python smooth_noise_check.py
python chi2_true_own.py results_modelC/fits/invc_blood_synthC20s3_zg6000_cap15_C_th20_z6000_n26.npz@results_modelC/deep6_blood/modelC_blood_th20_n26.npz
python lib_noise_check.py results_modelC/fits/invc_blood_synthC20s3_zg6000_cap15_C_th20_z3000_n26.npz --ctrue results_modelC/deep_blood/modelC_blood_th20_n26.npz --w1 200
run_smooth_wide.bat
```

## MC data, gates to 6 mm, unsmoothed (1 Dec 2026; details in SUMMARY_invert_cases.md)

chi2/n 7.13 (true profile, separate run: 7.06); error 0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm +0.5 (0.8), +0.4 (3.7), -1.3
(3.7), +46.9 (51.7). With the fit's own model the true profile scores 36.7 (`logs/chi2_true_deep6_blood.log`), mainly
from single planes beyond 3 mm. Same pattern as the 6 mm synthetic test: library noise in the v-dependence. This is the
unsmoothed reference for item 3 of the queue above.
Reproduce: `python chi2_true_own.py results_modelC/fits/invc_blood_zg6000_cap15_C_th20_z6000_n26.npz@results_modelC/deep6_blood/modelC_blood_th20_n26.npz`
