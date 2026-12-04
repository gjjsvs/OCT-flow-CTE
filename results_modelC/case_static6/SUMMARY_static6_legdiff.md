# Static backdrop to 6 mm with leg diffusion and end delay in model C (Claude, 4 Dec 2026)

Asked by Gijs (option 3 after results_kernel/mus/power_match.md). With straight legs, model C responds too strongly to
the backdrop below the channel at 2-3 mm, in power and in rate. The kernel model reweighted to mu_2 = 0 / 35/mm gives
a share of the power from below the far wall of 4.3 / 9.3 / 13.4 % at 2.25-2.5 / 2.5-2.75 / 2.75-3 mm. The MC gives
1.5 / 4.7 / 9.6 %. Does narrow-angle transport in the chains (`--leg-diff --end-delay`, model_c_path docstring) remove
this over-response?

## Run

`run_static_legdiff.bat` (10:55-12:07, 72 min). Model C at the true profile, blood, theta_c 20 deg, 2^25 chains, seed 2,
static medium (v = 0 below the 2 mm channel) to 6 mm, gates to 6 mm. It is the static counterpart of
results_modelC/deep6_blood/modelC_blood_th20_n25lde.npz (matched backdrop). The wide stage took 2255 s on the GPU and
the n = 1 term (model A, 300 planes) 4333 s on the CPU alongside it. Mean wide order 2.88 (matched: 2.83). Outputs:
modelC_blood_th20_n25lde.npz, wide_blood_th20_n25lde.npz, n1_blood_th20.npz (the n = 1 term does not depend on the
leg options and can be reused with `--reuse-n1`), logs/. MC references: results_mcG12 (matched) and results_mcG12_cases
(static), gates to 6 mm.

Comparison: `legdiff_static6.py` -> legdiff_static6.md (CPU, seconds). It covers power and 1/e rate, C / MC per band,
the depth shape of the power and the response static / matched of model and MC. The straight-leg runs (2^26 chains:
matched seeds 2 and 3, static seed 2 to 3 mm) are included for comparison, as is a null pair (matched seed 2 / seed 3)
that shows the chain noise directly.

How to read the errors:
- Static and matched runs with the same seed are not nested. The first vertex z1 is drawn from a mixture that includes
  a uniform part on [0, zmed], so the chains differ from the start. Each static / matched ratio is therefore a ratio of
  two independent estimates and carries the full chain noise of both.
- Model errors in brackets are rough: the scatter of the per-gate log ratio over sqrt(number of gates). They are only a
  guide, since chains span several gates.
- MC errors come from its 8 photon groups.

## Results

Response to the backdrop, static / matched (Z_g bands in mm):

| | 2.0-2.5 | 2.5-3.0 | 3-4 | 4-5 | 5-6 |
|---|---|---|---|---|---|
| power, leg diff + end delay | 1.017 (0.027) | 1.136 (0.045) | 1.259 (0.054) | 1.659 (0.067) | 2.183 (0.051) |
| power, straight (static s2 / matched s2, s3) | 1.050, 1.055 | 1.180, 1.133 | | | |
| power, null pair (matched s2 / s3) | 1.005 (0.034) | 0.960 (0.032) | 0.976 (0.043) | 1.011 (0.054) | 0.901 (0.057) |
| power, MC | 1.009 (0.004) | 1.074 (0.004) | 1.263 (0.005) | 1.650 (0.006) | 2.256 (0.006) |
| share from below 2 mm, leg diff + end delay | 0.016 | 0.119 | 0.206 | 0.397 | 0.542 |
| share from below 2 mm, MC | 0.009 | 0.069 | 0.208 | 0.394 | 0.557 |
| rate, leg diff + end delay | 1.026 (0.022) | 1.016 (0.041) | 1.095 (0.025) | 1.148 (0.029) | 1.167 (0.058) |
| rate, straight | 1.020, 1.021 | 1.061, 1.042 | | | |
| rate, null pair | 1.001 (0.014) | 0.982 (0.016) | 1.008 (0.025) | 1.069 (0.039) | 0.946 (0.051) |
| rate, MC | 1.003 (0.002) | 1.020 (0.003) | 1.067 (0.003) | 1.099 (0.005) | 1.116 (0.004) |

The 2-3 mm range as one band (power / rate): leg diffusion 1.061 (0.029) / 1.021 (0.023); straight 1.097, 1.084
(0.025) / 1.040, 1.031 (0.016); MC 1.033 (0.003) / 1.011 (0.001).

Model C against the MC, per band (0.3-1, 1-1.5, 1.5-2, 2-2.5, 2.5-3, 3-4, 4-5, 5-6 mm):

| run | power C / MC | rate C / MC |
|---|---|---|
| static, leg diff + end delay | 1.17 1.19 1.21 1.19 1.20 1.14 1.17 1.16 | 0.953 0.982 1.030 1.069 1.067 1.044 1.087 1.086 |
| matched, leg diff + end delay | 1.18 1.17 1.15 1.18 1.13 1.14 1.15 1.21 | 0.955 0.976 0.998 1.045 1.072 1.018 1.041 1.039 |
| static, straight (to 3 mm) | 1.08 1.02 1.01 1.02 0.99 | 0.980 1.002 1.033 1.087 1.109 |
| matched, straight, seed 2 | 1.08 1.03 1.00 0.97 0.90 0.85 0.85 0.79 | 0.979 0.994 1.019 1.069 1.066 1.077 1.115 0.995 |

## Findings

1. **3 to 6 mm, power.** With leg diffusion and end delay, model C reproduces the MC's power response to the static
   backdrop. The share of the power from below the far wall is 21 / 40 / 54 % against the MC's 21 / 39 / 56 %, with a
   rough error of 5-7 % in the ratio.
2. **3 to 6 mm, rate.** The rate response is 1.095 / 1.148 / 1.167 against the MC's 1.067 / 1.099 / 1.116. Each band
   is 0.8-1.5 rough errors high, the model's effect about 1.45 times the MC's in all three bands, and the null pair deviates by up to 7 % at 4-6 mm. A residual rate over-response of up
   to about half the MC's effect is therefore possible but not shown. No straight-leg static run reaches below 3 mm, so
   this run cannot say whether straight legs fail there.
3. **2 to 3 mm is not decided by these runs.** This is where the straight-leg over-response was found. As one band,
   leg diffusion gives 1.061 in power and 1.021 in rate. Straight legs give 1.084-1.097 and 1.031-1.040; the MC gives
   1.033 and 1.011. Leg diffusion is closer to the MC in both, but it differs from straight legs by only about one
   error. The quarter-millimetre bands scatter as much as the null pair does (legdiff_static6.md).
   - The over-response was clear in the kernel model because its reweighting uses the same chains for both backdrops.
     There the ratio noise is 1-3 % per 2^22-chain library at 2.5-3 mm. Independent static and matched runs carry 3-7 %
     per band even at 2^25-2^26 chains.
4. **Above 2 mm the backdrop has no effect, as expected.** The model's static / matched ratios there scatter by up to
   4 % in power (1.041 at 1.5-2 mm) and 3 % in rate. That is chain noise, not leakage:
   - Per gate, the differences sit in the orders >= 4 and are within about two batch standard errors.
   - The null pair and the gate scatter are of the same size.
   - A path that reaches below 2 mm has L >= 4 mm and so Z_g >= 2 mm. The code gates on arc length plus the end
     delays, and kills a matched-medium chain at any sub-step below zmed.

   The seed difference quoted in SUMMARY_deep6.md for the rate to 2 mm (0.1-0.3 %) is a single sample. The gate
   scatter gives 0.3-1.2 % per band from 0.3 to 2 mm for one 2^26 pair.
5. **Depth shape and level.** Leg diffusion makes the power depth shape flat in both backdrops: within 6 % from 0.3 to
   6 mm (static 0.94-1.00, matched 0.98-1.05, normalised to 1.5-2 mm). With straight legs the matched shape is
   0.79-1.10. The absolute level is 12-21 % above the MC at all depths (straight: 8 % above at 0.3-1 mm).
6. **Rate depth trend.** The rate error of model C over depth remains with either backdrop. With leg diffusion it is
   4.5 % low at 0.3-1 mm and 2-9 % high at 2-6 mm (static 4-9 %, matched 2-7 %). The trend is present with the matched
   backdrop too, so it is not a backdrop error.

## What would decide 2-3 mm

The quantity in question is the share of the power from paths that went below 2 mm. A single static run can measure
it: tag each score whose path has been below 2 mm (any vertex or leg sub-step) and keep those scores in a second
histogram. Both quantities then come from the same chains, so the noise is that of the kernel reweighting (about 0.5-1.5 %
at 2.5-3 mm for 2^24 chains, scaled from 1-3 % at 2^22), not of two independent runs. This needs:
- a small, off-by-default change to `WidePaths.run`, checked bit for bit on the CPU when off;
- a wide-stage-only GPU run of about 20 min at 2^24 chains (the n = 1 term is not needed).

The alternative is a second seed of both leg-diffusion runs (about 1 h GPU with the n = 1 term reused). That only
narrows the error of the 2-3 mm band to about 0.02, which is probably still not decisive. Whether to adopt
`leg_diff` / `end_delay` in the kernel libraries is Gijs's decision. It would also need kernel_mus reweighting along
the curved legs, since the libraries store vertices, not sub-steps.

## Follow-up (4 Dec 2026, afternoon): the same-chain test

`run_tag_below.bat`, results_modelC/tag_below/SUMMARY_tag_below.md. One static leg-diffusion run (seed 3, 2^24 chains)
tagged the scores of paths below 2 mm, so the matched backdrop comes from the same chains.
- At 2-3 mm, leg diffusion with end delay removes about half of the excess share of the power from below the wall.
  The share is 1.42 times the MC's against 1.77 with straight legs (2.25-2.75 mm: 2.4 / 7.0 % against 3.9 / 9.3 % and
  MC 1.5 / 4.6 %).
- It brings the rate response at 2-3 mm to the MC's: 1.011 against 1.011, and 1.022 with straight legs.
- From 3 to 6 mm the share is 5-14 % above the MC's, and the rate response's excess 1.2-1.35 times the MC's. Finding 1
  above (agreement within the rough error) is consistent with this; the same-chain numbers are the more precise ones.
