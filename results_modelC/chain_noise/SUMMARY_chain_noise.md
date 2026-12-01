# Chain noise of model C: where it comes from (1 Dec 2026)

Asked by Gijs ("we need to better understand the chain noise"). Blood, theta_c 20 deg, matched backdrop, gates to 3 mm.
Script `chain_noise_anatomy.py` (stages lib / fresh / report, CPU only), table `chain_noise.md`, figure
`chain_noise.png`, per-band statistics `lib_stats.npz`; the per-score records of the fresh chains
(`fresh_stats_1?.npz`, 52 MB each) are not in git and can be regenerated with `--stage fresh`. Work done by a parallel
session of Claude; filed and checked by the main session. `model_c_path.py` was not changed.

## The library's own statistics predict the measured noise

chi2 per point (noise variance of |g| / data noise variance), 2^22-chain library (`deep_blood`, seed 2):

| band | level, predicted | level, measured (two seeds) | v-dependence, predicted | v-dependence, measured (two halves) |
|---|---|---|---|---|
| 0.3-1 mm | 2.8 | 3.3 | 0.01 (0.5-1 mm) | 0.01 |
| 1-1.6 mm | 10.7 | 7.1 | 1.7 (1-1.5 mm) | 1.5 |
| 1.6-2 mm | 11.4 | 18.1 | 9.1 (1.5-2 mm) | 13.7 |
| 2-2.5 mm | 11.2 | 30.3 | 4.4 | 8.3 |
| 2.5-3 mm | 19.3 | 13.4 | 21.7 | 30.3 |

Agreement within a factor 0.5-2.7, as close as a measurement set by a handful of chains allows. So the noise is fully
explained by the weight distribution of the chains (no hidden source).

## Extremely heavy tails

| band | chains contributing | ESS (tau 0) | top 0.1 % of chains: share of Sum w^2 | chains with half of the v-dependence variance |
|---|---|---|---|---|
| 0.3-1 mm | 1.8 M | 12 570 | 0.89 | 5 |
| 1-1.5 mm | 1.5 M | 1 045 | 0.99 | 4 |
| 1.5-2 mm | 1.2 M | 510 | 0.995 | 2 |
| 2-2.5 mm | 0.8 M | 263 | 0.995 | 3 |
| 2.5-3 mm | 0.3 M | 104 | 0.996 | 5 |

ESS = (Sum w)^2 / Sum w^2 of the chain sums. Below 1 mm, 2-5 chains out of more than a million set half of the noise of
what the fit takes from the library. More chains help only as 1/N.

## The cause: the beam-overlap factor X at chains that return near the axis

Fresh chains (262 144, four seeds, CPU) with every factor of the score recorded:
- spread of the factors over the scores: X 7.8-8.7 decades, p(final turn) 2.2, 1/f(z1) 0.8;
- scores whose last vertex lies within 100 um of the beam axis carry 84-99.7 % of the variance; those that are also
  shallower than 300 um are 0.01-0.7 % of the scores and carry 51-99.5 %;
- final turns under 40 deg carry 51-99.8 %.

The analog chains land near the narrow (30 um) detection beam by chance, and then score very large X.

## Remedy: integrate the last leg (same physics, estimator only)

Replacing each score by its expectation over the last leg (estimated by resampling the last leg on the same chains):

| band | variance gain, tau = 0 weights (exact last leg) | gain, v-dependence | gain with M = 8 resamples as run |
|---|---|---|---|
| 0.3-1 mm | 17 (12-19) | 20 | 3.4 |
| 1-1.5 mm | 130 (6-670) | 170 | 17 |
| 1.5-2 mm | 120 (2-200) | 430 | 27 |
| 2-2.5 mm | 16 (3-32) | 16 | 3.2 |
| 2.5-3 mm | 3 (0.5-13) | 4 | 0.6 |

Brackets: range over the four seeds; single seeds differ by up to 100 times at 1-2 mm, so the gains are rough.
Resampling itself costs about 8 times the scoring work and is not the way to do it.

Recommended: forced detection onto the beam line. The lateral integral of X is exactly I1(kappa = 0) In(kappa = 0),
the product of the total powers of the two dressed beams, so the expected next score becomes a 1D integral along the
axis over the depth of the last vertex; vertices within a few beam widths of the axis keep the present X score.
Expected: 10-100 times fewer chains for the same noise at 1-2.5 mm, little at 2.5-3 mm (where the earlier legs also
vary). Assumption: the other factors vary slowly across the width of X compared with the mean leg (292 um). Not yet
implemented or checked against the present estimator on the same chains.

Caveats: `var log X` is not defined because the kappa quadrature gives tiny negative X at large lateral offsets
(2-7.5 % of the scores, < 1e-4 of the weight); percentile spreads are used instead. Integrating the last two legs was
not estimated.
