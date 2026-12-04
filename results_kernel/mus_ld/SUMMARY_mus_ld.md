# Kernel libraries with leg diffusion and end delay (Claude, 4 Dec 2026)

Agreed by Gijs after results_modelC/tag_below/SUMMARY_tag_below.md. With straight legs, the kernel model responds to
the backdrop below the channel too strongly at 2-3 mm: 1.8 times the MC's share of the power from below the wall,
and twice its rate response. Leg diffusion with end delay (`--leg-diff --end-delay`) brings the rate response to the
MC's and removes about half of the power excess. The plan was to build static kernel libraries with both options and
to reweight them to other scattering coefficients with kernel_mus, as for straight legs.

## Reweighting the leg kicks to another mu_s is degenerate

With leg_diff, each leg of arc length l is flown in nsub = 8 sub-steps. A kick is applied between sub-steps:
|dtheta|^2 ~ Exp(mean D_th l / nsub), with D_th proportional to mu_s. Reweighting a library sampled at mu_ref to
mu' = rho mu_ref therefore multiplies every kick's weight by the ratio of two exponential densities. Each such factor
raises the variance by E[r^2] = 1 / (rho (2 - rho)).

There are nsub mu_w = 8 x 3.42/mm = 27 kicks per mm of path. Per mm of path below the 2 mm wall, the variance
therefore grows by the following factor:

| mu_2 (1/mm) | 26.25 | 17.5 | 8.75 |
|---|---|---|---|
| rho | 0.75 | 0.5 | 0.25 |
| variance factor per mm below 2 mm | 6 | 2.6e3 | 7e9 |

By my estimate, not yet measured on the libraries, chains that reach the 2-3 mm gates through the backdrop spend
0.5-2 mm below the wall. **Measured on the six libraries (ld_paths.md, below): median 0.41 mm, 90 % quantile 0.91 mm.
My estimate was 2-4 times too long.**

In the limit nsub -> infinity, path measures with different diffusion coefficients are mutually singular, and no
reweighting is possible at all. The same applies to the flow layer: mu_1 changed by 20 % gives a factor of about 1.04
per kick, which over the ~100 kicks of a chain to 3 mm is a factor of about 60.

In my message to Gijs I first quoted 6 / 2,000 / 5e9 per mm. The table has the recomputed values.

Two targets are exact and need no kick reweighting:
- **(mu_ref, mu_ref):** the library itself.
- **(mu_ref, 0), the matched backdrop:** every chain with any point below D gets weight 0. This is the limit
  rho -> 0 of the kick ratio, and the matched model also kills a chain at any sub-step below zmed. It is the same cut
  as `--tag-below` (results_modelC/tag_below).

For this cut the libraries store `zdeep`, the deepest point of each vertex's incoming leg (model_c_path.LD_KEYS), so
legs that dip below D between two vertices above it are cut too. kernel_mus refuses any other target for a leg_diff
library.

## Code (off by default; checks in test_lib_legdiff.py, logs/test_lib_legdiff.log)

- **model_c_path:** `zdeep` stored with leg_diff and nstore > 0. It uses the track option of `_leg`, which draws no
  random numbers.
- **model_b, model_c_path, run_model_c:** `bf_nr` / `--bf-nr`, the number of points of the b_f table. The default 4001
  is unchanged. 40001 removes most of the numerical floor of X (results_modelC/x_floor/SUMMARY_x_floor.md).
- **kernel_mus:** leg_diff libraries take the targets (mu_ref, mu_ref) and (mu_ref, 0), with the cut by zdeep. Straight
  libraries must have the model's b_f table; earlier libraries all have the default.
- **kernel_closure.load_lib with --half:** now cuts every per-vertex array. Before, `d` was not cut, so the half-library
  moments of validate_kernel_mus at flow-layer targets (35 -> 30/mm) used misaligned d in X'/X. This affected only the
  half-library error estimates in results_kernel/mus/validate.md for those targets, not the full-library results.
  The mu_2 = 0 target was not affected: X'/X = 1 there for every chain that is not cut.

CPU checks (test_lib_legdiff.py):
1. The defaults reproduce git HEAD bit for bit: the b_f and dressed tables, and the run with straight legs and with
   leg_diff + end_delay.
2. zdeep is stored only with leg_diff, equals z1 at the first vertex and is at least the depth of both ends of its leg.
3. On the same chains, the scores cut by zdeep at 1 mm carry exactly the run's own Hbelow (relative difference 3e-16).
4. kernel_mus at (35, 35) equals kernel_closure.moments (5e-13). At (35, 0) it equals an independent cut of the same
   scores by zdeep (4e-16). Other targets are refused.
5. With bf_nr = 40001 the run uses the same chains, and the power per 0.5 mm band changes by +0.04 to +0.17 %. The
   real-space floor of the dressed beam drops below 1e-8.
6. load_lib with --half cuts d and zdeep.

## Libraries

`run_lib_legdiff.bat`: static medium, 2^22 chains, seeds 2 and 8-12, leg diffusion + end delay, b_f on 0.005 um
-> results_modelC/libld_static/paths/paths_blood_th20_n22s<seed>lde.npz.

- GPU, 4 Dec 2026, 19:29-20:33: 9-13 min per library (logs in results_modelC/libld_static/logs).
- Each library has 43.0 M vertices, pruned to 20.9-21.2 M. The evaluation from the stored paths matches the run to
  3-5e-6 of the maximum unpruned and 4.7-5.0e-4 pruned, as for the straight libraries (5-6e-6 / 4.8-5.3e-4).
- Kernel moments at (35, 35) and (35, 0) (kernel_mus.py --moments; CPU, Idle priority, 32-34 min each, logs/moments_n22s<s>lde.log)
  -> results_kernel/mus_ld/kc_n22s<s>lde_static_mu35_{35,0}_moments.npz.

### Path below the wall (`ld_moments.py --paths` -> ld_paths.md)

Scores at 2-3 mm whose path has a point below 2 mm, weighted by W. Straight mid-leg length below the wall between
vertices; the dressed in/out legs are not counted.

| band (mm) | weight share through the backdrop | l_2 (mm), quantiles 0.1 / 0.25 / 0.5 / 0.75 / 0.9 | kicks below, median |
|---|---|---|---|
| 2-2.5 | 0.006 | 0.03 / 0.08 / 0.16 / 0.28 / 0.43 | 10 |
| 2.5-3 | 0.092 | 0.11 / 0.23 / 0.48 / 0.66 / 0.94 | 16 |

Variance factor of the 2-3 mm band power if those kicks were reweighted: 1.19 for mu_2 = 26.25/mm, 7.5e5 for 17.5/mm
and 6e35 for 8.75/mm. Reweighting the kicks to 26.25/mm would therefore be practical. It would need libraries that
store, per leg, the number of kicks below the wall and their sum of |dtheta|^2 / (D_th h), plus the end-delay draws; the
present libraries store neither, so this is a new GPU run and new code. Not done.

### Response to the backdrop: six libraries of each kind against the MC (`ld_moments.py` -> ld_moments.md)

Wide part of the kernel model at the true profile against the matched backdrop (mu_2 = 0), 2-3 mm band. Errors are the
spread of the six seeds / sqrt(6); the rate uses the Pade closure of the fits.

| | MC | straight | leg diff + end delay |
|---|---|---|---|
| share of the power from below 2 mm, mu_2 = 35/mm | 3.2 (0.3) % | 6.0 (0.3) % | 4.2 (0.6) % |
| model / MC | | 1.86 | 1.31 |
| 1/e rate response, mu_2 = 35/mm | 1.011 (0.001) | 1.025 (0.004) | 1.016 (0.002) |
| excess over 1, model / MC | | 2.2 | 1.4 |

- The leg-diffusion kernel agrees with the tagged model-C run of results_modelC/tag_below (seed 3, 2^24 chains; share
  4.6 ± 0.9 %). Its rate response there was 1.011, the MC's, from the run's own g(tau); the kernel's Pade closure gives
  1.016 ± 0.002. For straight legs the two routes give 1.022 (tagged run) and 1.025 (kernel).
- By quarter band the leg-diffusion share is 0.1 / 1.6 / 8.6 / 11.0 % at 2-2.25 / 2.25-2.5 / 2.5-2.75 / 2.75-3 mm, against
  0.4 / 1.5 / 4.6 / 9.6 % for the MC. 2.5-2.75 mm keeps most of the excess.
- The leg-diffusion libraries are noisier below the wall. The per-seed share at 2.5-3 mm ranges from 5.4 to 16.4 %
  (straight: 10.0-14.1 %), so the error of six libraries is 1.6 % against 0.6 % for straight legs.

## Option A: straight mu_2 dependence plus the leg-diffusion difference (chosen by Gijs, 4 Dec 2026)

`kernel_param_mu.py --ld-hybrid` (off by default; needs --pool-static). Every per-chain moment array (S0, SM, SQ, SR) is

    M(mu_2) = M_st(mu_2) + (1 - t) [M_ld(0) - M_st(0)] + t [M_ld(35) - M_st(35)],   t = mu_2 / 35.

- M_st is the straight set as pooled by --pool --pool-static: eleven libraries at gates below 2 mm, six static ones deeper.
- M_ld is the six leg-diffusion libraries.
- At mu_2 = 0 and 35 the hybrid is the leg-diffusion model exactly. At gates shallower than 2 mm it is the leg-diffusion
  model at every mu_2: no path there reaches below the channel, so M_st does not depend on mu_2 and the matched
  libraries cancel.
- W0 = W0ref x W(mu_2) / W_st(35): the leg-diffusion power relative to the straight one, on the 2^26-chain run's scale.
- kappa at the estimate the same way: the straight libraries at mu_2, 0 and 35, the leg-diffusion libraries at 0 and 35.
- The n = 1 term and Delta are as without the option.
- Rounding: a class that the straight set has at equal weight at every mu_2, and that the leg-diffusion set lacks, cancels
  to about 1e-16 of its straight weight, with either sign. One case: class 0 at 2.8 mm, mu_2 = 8.75. My first version
  stopped on it at an assertion (-3e-23 of the bin total). Class weights below 1e-12 of their bin's total are now set to
  0 in every array, so kernel_arrays never divides two rounding residues.

CPU checks (`test_ld_hybrid.py`, logs/test_ld_hybrid.log):
1. Without the option, MuGrid and kappa_at are bit for bit the committed code.
2. With the straight files in place of the leg-diffusion ones, the hybrid is the straight grid without the matched pool
   (kernel, kappa and W ratio to 5e-16). W_ref is bit for bit the straight one.
3. With the leg-diffusion files, at mu_2 = 0 and 35 it is the grid of the leg-diffusion libraries alone. At 17.5 it is
   the hand formula.
4. kappa at the estimate (kappa_ld) passes the same two identities on libraries cut to 16384 chains (1e-15).

### Direct check at mu_2 = 17.5/mm against the MC (musb17.5 and matched runs; ld_moments.md)

2-3 mm band, the same quantities as above:

| | MC | straight | hybrid (A) |
|---|---|---|---|
| share from below 2 mm, mu_2 = 17.5/mm | 1.1 (0.3) % | 2.8 (0.1) % | 1.9 (0.3) % |
| model / MC | | 2.5 | 1.7 |
| rate response, mu_2 = 17.5/mm | 1.005 (0.002) | 1.012 (0.001) | 1.007 (0.001) |
| excess over 1, model / MC | | 2.4 | 1.5 |

Over the grid, the hybrid share is 0.9 / 1.9 / 3.0 / 4.2 % and its rate response 1.003 / 1.007 / 1.011 / 1.016 at
mu_2 = 8.75 / 17.5 / 26.25 / 35/mm.
- At 17.5/mm the hybrid is about as much too strong as the leg-diffusion model is at 35/mm: 1.7 and 1.3 times the MC
  in the share, 1.5 and 1.4 times in the rate excess.
- The straight model was 2.5 and 2.4 times too strong at 17.5/mm.
- In the MC, the share at 17.5/mm is 0.34 of the share at 35/mm; in the hybrid it is 0.45. The linear interpolation
  inherits the straight model's mu_2 shape (0.47).
- Inverting these band numbers alone, the hybrid would put musb17.5 data at mu_2 = 10-13/mm and static data at
  26-28/mm. The straight model would give 8 and 16-20/mm.
- The fits weigh every gate and lag, and they also absorb model C's rate level error, which is about 7 % at 2-3 mm with
  either backdrop (tag_below). The straight scans gave lower estimates than this inversion: -5.9 and +4.1/mm.

(mu_2 scans with the hybrid to follow)
