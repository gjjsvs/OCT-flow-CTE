# Forced detection in model C: unbiased, but only 1.1-1.8 times less variance (1 Dec 2026)

Asked by Gijs after the chain-noise anatomy (`../chain_noise/SUMMARY_chain_noise.md`), which found the noise dominated
by the beam-overlap factor X of chains returning near the axis at shallow depth and estimated a 10-100 fold variance
cut at 1-2.5 mm for an exact integration of the last leg. Code `model_c_forced.py` (class `ForcedPaths`, a subclass;
`model_c_path.py` unchanged), checks `test_model_c_forced.py`, diagnostics `diag_forced.py`. Not adopted.

## Estimator

At every vertex k the score of the next vertex is replaced by an estimate of its expectation over the next leg: one
next vertex r' is drawn where X is large (depth z' from a proposal along the beam line built from the integrand at
rho' = 0, mixed 20 % uniform; lateral offset rho' from the exact radial profile of X(z1, z', .), tabulated by Hankel
transform on 25 um node pairs and cut where its integral reaches I1(0) In(0) = exp(-mu_w (z1 + z')); 5 % of the
samples from a uniform disc of radius 4 mm), weight = exact integrand / proposal density. Next legs shorter than R_ex
keep the analog score. The forced samples use their own random stream, so the chains are those of WidePaths.run.

## Checks

- Analog H of ForcedPaths equals WidePaths.run with the same seed: max difference 1.8e-16 of max |H|.
- X profile tables integrate to 0.994-0.999 of I1(0) In(0) (the first version reached 9.5 for shallow pairs: the
  oscillating remainder of the kappa quadrature at large rho, weighted by 2 pi rho; fixed by the cut).
- Cost: 2.3 times the analog scoring on the CPU (forced run 750 s per 262 144 chains, 2 threads).

## Result (blood, theta_c 20, matched, zmed 2000, Lmax 6100; `report.log`)

Same chains, band sums at tau = 0:

| band | forced / analog, R_ex 50 um (4 x 262 144 chains) | rel. se analog / forced | variance gain | R_ex 150 um (2 seeds): forced / analog, gain |
|---|---|---|---|---|
| 0.3-1 mm | 1.000 +- 0.020 | 1.9 % / 1.8 % | 1.1 | 0.986 +- 0.018, 1.8 |
| 1-1.5 mm | 1.007 +- 0.058 | 5.2 % / 3.9 % | 1.8 | 1.07 +- 0.05, 1.8 |
| 1.5-2 mm | 0.93 +- 0.12 | 12 % / 11 % | 1.3 | 0.84 +- 0.21, 14 (one rare chain) |
| 2-2.5 mm | 0.97 +- 0.11 | 11 % / 10 % | 1.2 | 1.14 +- 0.10, 1.8 |
| 2.5-3 mm | 1.06 +- 0.11 | 10 % / 9 % | 1.3 | 1.25 +- 0.17, 1.2 |

Unbiased within the errors (the errors of the analog estimate limit this test), but the variance gain is 1.1-1.8, not
10-100.

## Why (`diag_R50.log`, one seed, 131 072 chains, every contribution recorded)

- The forced samples are themselves heavy-tailed: the top 0.1 % carry 0.99 of their Sum W^2 in every band; the analog
  part kept for legs < R_ex adds little (5-40 % of the forced variance at 0.3-1.5 mm, a few % deeper).
- The largest forced samples come from vertices about 200 um off the axis (r_k 165-241 um) at z_k about 500 um,
  whose forced leg (l 220-330 um) goes up into the shallow part of the beam (z' 190-280 um, rho' 70-80 um, z1
  230-300 um). Such a leg ends with a final turn of 25-45 deg into the detection direction, just above theta_c, where
  the blood phase function changes by a factor of about 10 (p(20) / p(45) = 10 for GK alpha 0.49, g 0.96), and the turn
  at r_k is similar. The proposal follows X but not these angular factors, so the heavy tail moves from "landing in the
  narrow beam" to "landing at a final turn near theta_c".
- The chain-noise anatomy's 10-100 fold estimate referred to the exact conditional mean over the last leg, which
  includes these angular factors; one proposal sample per vertex does not achieve it, and M resamples cost M times
  the scoring (the anatomy's M = 8 resampling gained 3-27 at 0.3-2 mm, below 1 per unit cost outside 1-2 mm).

## Options not pursued

- A proposal that follows the angular factors as well (multiple importance sampling with the analog direction
  sampling and a final-turn cone around theta_c): more engineering, uncertain gain.
- The tail sits at final wide turns just above the split angle theta_c near the surface, where the split between
  dressed (narrow) and explicit (wide) scattering is arbitrary; a deterministic treatment of that region would be a
  change of model, not of estimator.
- For now the chain noise is handled by the queued remedies (2^24 library, smoothing over gates, model-noise weights).
