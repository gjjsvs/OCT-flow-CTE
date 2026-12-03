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

Correction (2 Dec 2026): the last sentence is wrong. With these weights (sigma(Z) with the floor 0.005) the data noise
alone gives chi2/n 0.45, not 1: the noise-free synthetic truth scores 701 for n = 1560 against the noisy data
(`checks/modulus_bias_synthL24.log`). The 0.98 of the separate run is therefore about half data noise and half chain
noise of the two model runs, even with both smoothed. See "2^24-chain library with smoothing: result" below.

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

## 2^24-chain library with smoothing: result (2 Dec 2026)

`run_lib24.bat`: library of 2^24 chains (seed 2, nested with the 2^22 library; 91.3 M vertices), wide part smoothed
(w1 = 200 um from 1 mm), 2^25 control-variate chains per outer iteration, three outer iterations, plain-EHF start;
2.9 h (synthetic) and 3.7 h (MC data) on the GPU.

| fit | chi2/n (true profile, separate run) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | sigma_v per band |
|---|---|---|---|---|---|---|
| synthetic, 2^22 unsmoothed (above) | 3.17 (3.73) | -0.0 (0.1) | +0.4 (6.8) | -29.5 (30.8) | -10.1 (11.0) | 0.1 / 0.2 / 0.6 / 1.9 |
| synthetic (smoothed truth), 2^24 smoothed | 0.96 (0.98) | -0.0 (0.1) | +1.0 (5.5) | -29.9 (29.4) | -7.3 (13.4) | 0.1 / 0.2 / 1.0 / 2.3 |
| MC data, 2^22 unsmoothed (SUMMARY_invert_cases.md) | 3.34 (5.09) | +0.2 (0.3) | +2.1 (2.8) | -10.5 (11.8) | +38.8 (46.8) | |
| MC data, 2^24 smoothed | 1.63 (3.52) | +0.3 (0.5) | +2.1 (3.8) | -20.9 (20.3) | +14.2 (16.0) | 0.1 / 0.3 / 1.5 / 4.1 |

v_est - v_true in % of v_max at single depths (`fits/checks` and the fit files):

| fit | 0.75 | 1.0 | 1.125 | 1.25 | 1.375 | 1.5 | 1.625 | 1.75 | 1.875 | 1.95 mm |
|---|---|---|---|---|---|---|---|---|---|---|
| synthetic 2^22 unsmoothed, gates to 3 mm | +2.0 | -25.3 | -44.2 | -32.0 | -17.2 | -11.2 | -9.8 | -5.4 | -15.3 | -16.2 |
| synthetic 2^22 unsmoothed, gates to 6 mm | -1.1 | -18.9 | -42.5 | -35.1 | -30.5 | -23.8 | -6.9 | +9.6 | +35.3 | +32.0 |
| synthetic 2^24 smoothed | +3.1 | -19.5 | -36.4 | -34.4 | -24.2 | -12.8 | -3.4 | -0.8 | -22.3 | -24.7 |
| MC 2^22 unsmoothed | +3.7 | -6.7 | -16.0 | -14.7 | +0.8 | +9.4 | +15.8 | +57.3 | +71.3 | +39.7 |
| MC 2^24 smoothed | +3.5 | -12.1 | -24.5 | -25.0 | -17.0 | -5.5 | +7.7 | +22.3 | +21.4 | +10.1 |

The larger library does not rescue the exact-model test: the same dip at 1.1-1.4 mm appears in all three synthetic fits
(two library sizes, gates to 3 and 6 mm, with and without smoothing). On the MC data the far wall improves (1.5-2 mm
rms 46.8 -> 16.0 %), but the dip at 1.1-1.4 mm deepens.

### Why (CPU checks in `checks/`)

1. With the fit's own model (`logs/chi2_true_L24.log`) the true profile scores chi2/n 2.11 against 0.96 at the
   estimate; the largest differences are at the planes 800 um (+181), 1.9-1.95 mm (+196) and 2.9-3.0 mm (+978, where the
   smoothing window is one-sided). So it is again the model, not the optimiser.
2. Not the modulus bias of |g| (`checks/modulus_bias.py`, `modulus_bias_synthL24.log`). The noise does lift E|g_data|
   above |g| where g is in the noise floor (lags beyond about 15, 40-48 % of the points beyond 0.5 mm), but there the
   model is zero at both profiles; the weighted correlation between the bias and the fitted change is -0.004.
3. The data contain the information, the model does not resolve it. Against the noise-free synthetic truth, chi2 per
   band 0-0.5 / ... / 2.5-3 mm (fit weights; n = 1560):

   | | 0-0.5 | 0.5-1 | 1-1.5 | 1.5-2 | 2-2.5 | 2.5-3 | all |
   |---|---|---|---|---|---|---|---|
   | data noise (noisy data against the noise-free truth) | 1 | 20 | 88 | 163 | 182 | 246 | 701 |
   | fit's g at v_est against the truth | 36 | 251 | 61 | 185 | 174 | 54 | 762 |
   | seed-2 run, 2^26 chains (3 mm), at v_true, against the truth | 20 | 277 | 48 | 252 | 98 | 99 | 794 |
   | seed-2 run, 2^26 chains (6 mm), at v_true | 7 | 121 | 45 | 54 | 82 | 122 | 431 |
   | seed-2 run, 2^24 chains, at v_true | 41 | 460 | 244 | 207 | 67 | 559 | 1577 |

   The chain noise of one 2^26-chain run (430-790) is as large as the data noise and as large as the whole difference
   between the fitted and the true profile. The fit's level comes from 2^25 chains (twice that variance).
4. How much the error changes g (`checks/rate_step.py`; library variation G_lib(v_est) - G_lib(v_true) from each half
   of the 2^24 library, correlated sampling; `rate_step_synthL24_lib24.log`): the rates of g at the estimate differ
   from those at the true profile by +3 % at the 0.75-0.9 mm gates, but by only -2 to +2 % at 1-1.6 mm and by -5 to
   +5 % with large half-to-half scatter deeper. In chi2 units, per band 0.5-1 / 1-1.5 / 1.5-2 / 2-2.5 / 2.5-3 mm: the
   step (mean of the halves, which still holds a quarter of the halves' noise) 240 / 93 / 261 / 56 / 898; the noise
   of the full library's step 1 / 77 / 154 / 79 / 771. So beyond 1 mm the step is about 200-300 in chi2 in total
   against a library noise of about 1100 and a level noise of about 400-800: the 30 % dip at 1.1-1.4 mm is close to
   invisible to the gates at this chain count. At 0.5-1 mm it is resolved (240 against 1).
5. The dip is shared because the chains are. All synthetic fits use seed-2 chains (the 2^22 library is the first
   2^22 chains of the 2^24 one, and the control-variate runs are nested too). At the 800 um gate, which is not
   smoothed, every seed-2 run decorrelates 4-6 % more slowly than the seed-3 truth (rate ratio 0.951 / 0.961 / 0.942;
   `rate_seeds.log`). The data resolve that gate, so the fit adjusts the profile at 0.75-1 mm, and the weakly constrained
   far half follows the B-splines.
   Correction (3 Dec, seed ensemble below): this explanation was wrong. Fits with independent chains (seeds 4-7, whose
   rates at 800 um are within 0.3-2.2 % of the seed-3 truth) show the same dip. The dip belongs to what all fits share,
   the synthetic data set, not to the seed-2 chains.

6. MC data (`logs/chi2_true_L24.log`, second fit): with the fit's own model the true profile scores 4.01 against 1.63
   at the estimate (separate run 3.52). At the true profile the rate of the MC data differs from model C's by
   +3 / +4 / +2 % at the 0.5 / 0.75 / 1 mm gates and by -5 to -7 % at 1.95-3 mm (column "rate data"). That physics
   difference is 2-4 times the 1-2 % by which the far-half error changes the rates (item 4), so on the MC data the far
   half is set by the model error, whatever the chain count.

Consequence: to recover the far half in the exact-model test, the chain noise of the model must fall well below the
signal of a 30 % error beyond 1 mm (200-300 in chi2), i.e. 5-10 times less variance in both the level (2^25 -> about
2^28 chains per outer iteration) and the library (2^24 -> about 2^27 chains, 700 M vertices). With the present
estimator this is not affordable (about 8 times the 2^24 evaluation time per LM step). The earlier statement that the
2^24 library would bring the library noise to "0.2-1.9 per point" was right in size but that is still as large as the
signal of the error.

More generally: a 30 % error of v at 1.1-1.4 mm in a 2 mm blood channel changes the 1/e rates of g at the 1-2 mm gates
by only 1-2 %. Recovering it needs a model whose rates are right to well below 1 % at those gates, both in chain noise
(model C now: 1-5 % per gate between two 2^26-chain runs, smoothed) and in physics (model C against the MC: 3-7 %). With
free B-spline profiles, the far half of this channel is beyond what the gates determine at this model accuracy.

## Option 4, model-noise weights: exact-model test (2 Dec 2026)

`run_model_noise.bat` (2^22 library, unsmoothed truth and model, residuals weighted by sigma(Z)^2 + var_cv; 1.6 h):
chi2/n 0.71 with the fit's weights (true profile, separate run: 0.73), 3.15 with the data noise only (3.73); error
-0.0 (0.0), +0.7 (7.3), -32.4 (32.6), -10.0 (10.9); sigma_v 0.1 / 0.2 / 0.9 / 2.5. The same as the unweighted fit
(-29.5 (30.8) at 1-1.5 mm): the weights make chi2 honest but do not add information, and the far-half error is
below the model noise as above.

MC data, same weights (`invc_blood_zg6000_cap15_C_th20_z3000_n26mn`, 1.7 h): chi2/n 0.77 with the fit's weights (true
profile, separate run: 1.16), 3.28 with the data noise only (5.09); error +0.3 (0.5), +2.2 (3.1), -12.3 (12.6),
+44.9 (59.0); sigma_v 0.1 / 0.2 / 0.9 / 2.8. The unweighted fit `_n26` gave +0.2, +2.1, -10.5, +38.8, so the weights
do not help on MC data either; the far half is slightly worse. kappa var_cv / sigma^2 is 0.04 / 0.34 / 2.5 / 4.1 /
3.4 / 3.1 per 0.5 mm band, so beyond 1 mm the weights are set by the chain noise. Unlike the exact-model test, where
the true profile scores as well as the estimate (0.73 against 0.71, about 30 in chi2 over about 1560 points), on MC
data the true profile is worse by about 600 in chi2 even with the chain noise in the weights. That difference is the
model-C physics error against the MC (rates 3-7 % off, see the 2^24 section), not chain noise, and no weighting of
the residuals removes it.

## 2^22-chain library with smoothing (`run_smooth_wide.bat`, 2 Dec 2026)

Exact-model test, smoothed truth and model, gates to 3 mm (`invc_blood_synthC20s3w200_zg6000_cap15_C_th20_z3000_n26w200`,
2.3 h): chi2/n 1.03 (true profile, separate run: 0.98); error -0.0 (0.1), +0.5 (10.0), -24.7 (30.1), +1.2 (4.8);
sigma_v 0.1 / 0.2 / 0.9 / 3.8. Per outer iteration at 1-1.5 mm: -33.5, -28.4, -24.7; the last LM pass stopped at
mu 1.3 after 11 iterations, so the fit is not fully converged. Against the 2^24 library with the same smoothing
(-29.9 (29.4), -7.3 (13.4)) the 2^22 library is no worse: the same dip at 1.1-1.4 mm, which all these fits share
through the seed-2 control-variate chains. The library size is not what limits the far half.

MC data, gates to 3 mm, smoothed model (`invc_blood_zg6000_cap15_C_th20_z3000_n26w200`, 2.4 h): chi2/n 1.54 (true
profile, separate run: 3.52); error +0.3 (0.6), +1.8 (2.9), -13.6 (13.8), +28.9 (49.0); sigma_v 0.1 / 0.2 / 0.9 / 2.7.
Per outer iteration at 1-1.5 / 1.5-2 mm: -0.4 / +36.5, -9.9 / +33.0, -13.6 / +28.9 (chi2/n 2.22, 1.47, 1.54).
The true profile scores the same 3.52 as with the 2^24 library, as it must: at v_k = v_true the library terms cancel
and only the control-variate run counts. The true profile is still rejected by about 3100 in chi2 over 1560 points.

v_est - v_true in % of v_max at single depths, the two 2^22 smoothed fits (compare the table in the 2^24 section):

| fit | 0.75 | 1.0 | 1.125 | 1.25 | 1.375 | 1.5 | 1.625 | 1.75 | 1.875 | 1.95 mm |
|---|---|---|---|---|---|---|---|---|---|---|
| synthetic 2^22 smoothed | +2.9 | -33.1 | -47.1 | -24.7 | -8.2 | -0.1 | +5.8 | +2.4 | -6.6 | -6.8 |
| MC 2^22 smoothed | +2.9 | -8.0 | -18.8 | -16.3 | -9.0 | -3.3 | +5.4 | +33.8 | +86.5 | +73.1 |

On MC data the smoothed 2^22 fit lies between the unsmoothed one (+38.8 (46.8) at 1.5-2 mm) and the smoothed 2^24 one
(+14.2 (16.0)): the dip at 1-1.4 mm is shallower than with 2^24 chains, the overshoot at 1.75-1.95 mm larger. Both
libraries share the seed-2 chains, so the difference between them is library noise; the pattern (dip near 1.1 mm,
overshoot near the far wall) is common to all MC fits. The seed ensemble will show how much of it is chain noise.

MC data, gates to 6 mm, smoothed model (`invc_blood_zg6000_cap15_C_th20_z6000_n26w200`, 3.4 h): chi2/n 1.38 (true
profile, separate run: 3.88); error +0.2 (0.5), +1.1 (1.3), +0.9 (5.2), +13.2 (25.8); sigma_v 0.1 / 0.2 / 0.3 / 0.6.
Per outer iteration at 1-1.5 / 1.5-2 mm: +4.3 / +25.1, +2.6 / +18.1, +0.9 / +13.2. The unsmoothed 6 mm fit (`_n26`) gave
-1.3 (3.7) / +46.9 (51.7). At single depths 0.75 / 1.0 / 1.125 / 1.25 / 1.375 / 1.5 / 1.625 / 1.75 / 1.875 / 1.95 mm:
+0.8 -2.3 -4.7 +0.9 +5.8 +10.7 +13.0 +9.1 +42.6 +45.5 (unsmoothed: -0.1 +2.8 -3.7 -2.6 +0.5 +11.8 +32.5 +52.8 +78.7
+59.5). The best MC fit so far to 1.75 mm; the last 150 um still overshoot by more than 40 %, and the true profile is
rejected by about 7800 in chi2 over 3120 points (physics error of model C against the MC, as at 3 mm).

Queued after them (agreed with Gijs, 2 Dec): `run_seed_ensemble.bat`, the same smoothed exact-model test with
independent chain seeds 4-7 (each with its own 2^22-chain library and control-variate runs; labels `_n26w200s4` ...
`_n26w200s7`; specs `results_modelC/ens_synth_w200_s*.json`), about 11 h. With the seed-2 fit above it gives five
members: their spread is the chain-noise error of the retrieved profile, and it shows whether the dip at 1.1-1.4 mm
belongs to seed 2 or to the method. Then the MC data fitted with the same four seeds (specs
`results_modelC/ens_mc_w200_s*.json`, same settings as the seed-2 MC fit), about 9 h more: the spread there against
the mean error separates chain noise from the model's physics error on MC data.

Order on the GPU from 1 Dec 2026: static retry, leg-diffusion forward test, `run_lib24.bat` (2^24-chain
library; exact-model test and MC data, gates to 3 mm, smoothed), then the three runs below with the 2^22-chain
library, which serve as the comparison for the library size. `run_lib24_plain.bat` (2^24 library, unsmoothed) was
dropped by Gijs on 2 Dec.

1. Synthetic data with the same smoothing of the seed-3 truth (`make_synth.py --smooth-wide 200`), so that its own
   chain noise is cut as well; exact-model test with gates to 3 mm, smoothed model (`_n26w200`).
2. MC data, gates to 3 mm, smoothed model (`invc_blood_zg6000_cap15_C_th20_z3000_n26w200`), to compare with the
   unsmoothed fit `_n26` (+38.8 % at 1.5-2 mm).
3. MC data, gates to 6 mm, smoothed model (`invc_blood_zg6000_cap15_C_th20_z6000_n26w200`), to compare with the
   unsmoothed fit `_n26` (run_deep6_invert.bat).

## Seed ensemble (run_seed_ensemble.bat, finished 3 Dec 2026)

Five fits per data set, each with its own chains: seed 2 (the 2^22 fits above) and seeds 4-7 (each its own 2^26-chain
forward run at the true profile, 2^22-chain library and 2^25-chain control-variate runs). Data, start and settings as
the seed-2 smoothed fits (gates to 3 mm, w1 = 200 um from 1 mm, 3 outer iterations). `checks/seed_ensemble.py` ->
`seed_ensemble.md`, `seed_ensemble.png`. Errors: median (rms) of v_est - v_true, % of v_max.

| fit | seed | chi2/n | true profile chi2/n | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm |
|---|---|---|---|---|---|---|---|
| exact-model test | 2 | 1.03 | 0.98 | -0.0 (0.1) | +0.5 (10.0) | -24.7 (30.1) | +1.2 (4.8) |
| | 4 | 0.92 | 0.89 | +0.0 (0.2) | +0.3 (6.2) | -28.1 (28.0) | +19.1 (19.0) |
| | 5 | 1.34 | 1.14 | -0.0 (0.1) | +0.2 (7.9) | -32.5 (31.5) | +27.2 (33.9) |
| | 6 | 0.88 | 0.99 | +0.0 (0.1) | +0.1 (12.3) | -23.5 (31.0) | -6.0 (5.8) |
| | 7 | 1.01 | 0.99 | -0.1 (0.4) | -0.5 (5.0) | +0.6 (20.8) | +38.5 (38.0) |
| | mean (sd) of the band medians | | | -0.0 (0.0) | +0.1 (0.4) | -21.6 (12.9) | +16.0 (18.3) |
| MC data | 2 | 1.54 | 3.52 | +0.3 (0.6) | +1.8 (2.9) | -13.6 (13.8) | +28.9 (49.0) |
| | 4 | 1.96 | 3.97 | +0.2 (0.4) | +0.7 (3.9) | +2.4 (8.9) | +57.3 (61.6) |
| | 5 | 2.17 | 4.68 | +0.2 (0.4) | +0.7 (1.5) | +3.2 (10.2) | +53.1 (53.5) |
| | 6 | 1.36 | 3.85 | +0.3 (0.5) | +1.2 (1.7) | -10.0 (9.7) | +46.0 (49.7) |
| | 7 | 1.43 | 4.14 | +0.2 (0.7) | +0.9 (2.2) | +2.2 (7.3) | +27.7 (36.2) |
| | mean (sd) of the band medians | | | +0.2 (0.1) | +1.1 (0.4) | -3.2 (8.0) | +42.6 (13.7) |

The ensemble-mean profile scores -0.0 (0.1), +0.3 (8.1), -20.0 (25.8), +14.6 (15.3) on the exact-model test and +0.3
(0.5), +1.3 (1.9), -4.2 (5.6), +42.3 (48.9) on the MC data.

The band medians hide the depth of the exact-model dip. v_est - v_true at single depths (% of v_max; `checks/dip_depths.py`,
`checks/dip_depths.log`):

| fit | 0.9 | 1.0 | 1.1 | 1.2 | 1.3 | 1.4 mm | minimum |
|---|---|---|---|---|---|---|---|
| exact-model, seed 2, unsmoothed (`_n26`) | -3.3 | -25.3 | -43.3 | -38.9 | -25.2 | -15.3 | -44.2 at 1.13 mm |
| exact-model, seed 2, 2^24 library (`L24`) | -3.1 | -19.5 | -34.6 | -36.9 | -30.7 | -21.9 | -37.4 at 1.17 mm |
| exact-model, seed 2 | -8.9 | -33.1 | -48.1 | -35.3 | -16.0 | -6.4 | -48.1 at 1.10 mm |
| exact-model, seed 4 | -4.3 | -22.0 | -37.9 | -38.1 | -24.9 | -4.5 | -40.0 at 1.15 mm |
| exact-model, seed 5 | -5.9 | -27.6 | -40.1 | -26.6 | -19.7 | -33.6 | -40.2 at 1.09 mm |
| exact-model, seed 6 | -14.0 | -37.5 | -50.0 | -34.9 | -14.3 | -5.6 | -50.1 at 1.09 mm |
| exact-model, seed 7 | +1.1 | -20.0 | -32.9 | -13.0 | +10.2 | +16.9 | -33.2 at 1.09 mm |
| MC data, seeds 2 / 4 / 5 / 6 / 7 at 1.1 mm | | | -17.8 / +2.2 / -1.9 / -8.1 / -13.0 | | | | |

Findings:

1. Exact-model test: every seed dips by 33-50 % at 1.09-1.15 mm, with a seed-to-seed spread of about 7 % there. The
   dip is therefore not the chain noise of the fit's library or control-variate runs: it averages to -42 % at 1.1 mm
   over five independent sets of chains. It comes from what all fits share, the synthetic data set (one draw of the data
   noise and the seed-3 chain noise of the truth), or from the method. The seed-2 explanation of item 5 above is
   withdrawn. Pointer to the data set: at 1.2-1.4 mm the seed 4-7 runs decorrelate 1-2.6 % faster than the seed-3
   truth (`checks/rate_seeds_ens.log`; mean about +1.4 %), which is the size of the rate change a 30 % dip there
   causes (item 4). Seed 2 does not show that offset at 1.2-1.4 mm (0.986-1.004), but its 800 um offset (above) can
   act the same way. A second synthetic data set from another seed would settle it (one forward run and one fit, about
   3 h of GPU); not queued.
2. Seed 7 scores +0.6 % median at 1-1.5 mm only because its dip is narrower; at 1.1 mm it is -33 %.
3. MC data: all five seeds overshoot the far band (+28 to +57 %, mean +42.6, sd 13.7). Chain noise sets the spread,
   not the sign: the overshoot is model C's physics error against the MC (item 6 above). The 1-1.5 mm band scatters
   about zero (mean -3.2, sd 8.0), so on MC data the dip of the seed-2 fit (-13.6 %) was mostly that seed's chain noise.
4. The seed-to-seed sd is the frozen chain-noise error of one model-C fit with free B-splines (2^22 library, 2^25
   control-variate chains per outer iteration): 0.1-0.4 % to 1 mm, 8-13 % at 1-1.5 mm, 14-18 % at 1.5-2 mm.

Conclusion for the model-C line: with free B-spline profiles the far half of the channel is not recovered at
affordable chain counts, neither in the exact-model test nor on MC data, and more seeds do not fix it. This supports the
move to the kernel model with parametric profiles (results_kernel/param/SUMMARY_param.md).

## Reproduce

```
run_synth.bat
python chi2_true_own.py results_modelC/fits/invc_blood_synthC20s3_zg6000_cap15_C_th20_z3000_n26.npz@results_modelC/deep_blood/modelC_blood_th20_n26.npz
python smooth_noise_check.py
python chi2_true_own.py results_modelC/fits/invc_blood_synthC20s3_zg6000_cap15_C_th20_z6000_n26.npz@results_modelC/deep6_blood/modelC_blood_th20_n26.npz
python lib_noise_check.py results_modelC/fits/invc_blood_synthC20s3_zg6000_cap15_C_th20_z3000_n26.npz --ctrue results_modelC/deep_blood/modelC_blood_th20_n26.npz --w1 200
run_smooth_wide.bat
run_lib24.bat
python chi2_true_own.py results_modelC/fits/invc_blood_synthC20s3w200_zg6000_cap15_C_th20_z3000_n26w200L24.npz@results_modelC/deep_blood/modelC_blood_th20_n26.npz results_modelC/fits/invc_blood_zg6000_cap15_C_th20_z3000_n26w200L24.npz@results_modelC/deep_blood/modelC_blood_th20_n26.npz --threads 6 --lib-chunk 20000000
python make_synth.py --mc results_mcG12/mcC_GX_blood_zg6000_cap15.npz --model results_modelC/deep6_blood/modelC_blood_th20_n26s3.npz --out <nf.npz> --seed 1 --smooth-wide 200 --smooth-from 1000 --no-noise
python results_modelC/fits/checks/modulus_bias.py results_modelC/fits/invc_blood_synthC20s3w200_zg6000_cap15_C_th20_z3000_n26w200L24.npz <nf.npz> results_modelC/synth/mcC_GX_blood_synthC20s3w200_zg6000_cap15.npz results_modelC/deep_blood/modelC_blood_th20_n26.npz results_modelC/deep6_blood/modelC_blood_th20_n26.npz results_modelC/deep_blood/modelC_blood_th20_n24L.npz
python results_modelC/fits/checks/rate_seeds.py <nf.npz>
python results_modelC/fits/checks/rate_step.py results_modelC/fits/invc_blood_synthC20s3w200_zg6000_cap15_C_th20_z3000_n26w200L24.npz --lib results_modelC/deep_blood/paths/paths_blood_th20_n24L.npz --ctrue results_modelC/deep_blood/modelC_blood_th20_n26.npz --lib-chunk 20000000 --out results_modelC/fits/checks/rate_step_synthL24_lib24.npz
run_seed_ensemble.bat
python results_modelC/fits/checks/seed_ensemble.py
python results_modelC/fits/checks/dip_depths.py
python results_modelC/fits/checks/rate_seeds.py <nf.npz>   (with seeds 4-7 -> checks/rate_seeds_ens.log)
```

## MC data, gates to 6 mm, unsmoothed (1 Dec 2026; details in SUMMARY_invert_cases.md)

chi2/n 7.13 (true profile, separate run: 7.06); error 0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm +0.5 (0.8), +0.4 (3.7), -1.3
(3.7), +46.9 (51.7). With the fit's own model the true profile scores 36.7 (`logs/chi2_true_deep6_blood.log`), mainly
from single planes beyond 3 mm. Same pattern as the 6 mm synthetic test: library noise in the v-dependence. This is the
unsmoothed reference for item 3 of the queue above.
Reproduce: `python chi2_true_own.py results_modelC/fits/invc_blood_zg6000_cap15_C_th20_z6000_n26.npz@results_modelC/deep6_blood/modelC_blood_th20_n26.npz`
