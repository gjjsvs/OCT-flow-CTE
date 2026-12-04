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
0.5-2 mm below the wall.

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

(results to follow)
