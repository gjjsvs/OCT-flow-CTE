# Gated MC for blood with the Gegenbauer kernel alpha = 1.7 (10 Dec 2026)

`run_mc_gated.py --media blood --gk-alpha 1.7 --zgmax 6000 --cap-deg 15 --nphot 10000000 --batch 16384 --out results_mcG12_a17`
-> `mcC_GX_blood_zg6000_cap15.npz` (log in `logs/mc_blood_a17.log`). Poiseuille, 2 mm channel, 5 mm/s, g = 0.96
(g_GK = 0.7809), 35 /mm, matched backdrop, seed default. One run, on verasonics3 (RTX A4500), 6172 s while six CPU
solver processes ran at Idle priority.

Noise: relative error of G(Z, 0) at 0.5 / 1 / 1.5 / 2 mm: 0.7 / 1.4 / 1.8 / 2.9 %; at 3 / 4 / 6 mm: 2.6 / 4.0 / 8.9 %.
This is better than the estimate from the 5e5-photon test (0.6 / 1.5-2 / 3.5 % was expected at 0.5 / 1-1.5 / 2 mm),
and <Omega^2> per 50 um gate bin has a standard error of 0.05-0.5 % to 850 um and 0.3-1.0 % from 900 to 1950 um.

## Correlation transfer against this MC (`compare_cte_pf.py --stage amc --kxs std A AB --kxd std M MQ` -> `results_cte/pf/amc.md`)

Second moment <Omega^2> per gate, model / MC - 1, gates 100-1950 um (38 gates), existing alpha 1.7 solves of the
two-profile basis (thin slab N = 48, 2 mm slab N = 32):

| wavenumber grid (shallow / deep) | mean abs (%) | largest (%) | mean (%) |
|---|---|---|---|
| standard / standard | 1.51 | -4.40 at 1100 um | -0.26 |
| A / M | 0.44 | -1.65 at 1150 um | -0.24 |
| AB / MQ | 0.46 | -1.54 at 1150 um | -0.27 |

- With the refined grids the transfer model agrees with the MC at alpha 1.7 as well as at alpha 0.49 and for the PS
  media. The standard grid's gate-to-gate jitter (up to 4 %) is a model artefact, as concluded from the grid comparison
  in results_cte/pf/SUMMARY_pf.md section 1; the MC confirms it.
- The remaining deviations are about 2.3 times the MC standard error in rms, and the mean is -0.3 %; from 850 um the
  model is 0.4-0.7 % low at most gates. One MC seed, so this is not resolved further.
- Signal: G0 model / MC, normalised at 500 um, drifts from 0.97 at 100 um to 1.10 at 1.6-1.95 mm. For the PS media
  the same ratio stays within 3 %. Not examined (candidates: the cap angle of 15 deg with this phase function's
  stronger near-backward lobe, the single lateral weight w). It does not enter g, but it would enter a fit that uses
  the signal's depth dependence.
- Only Poiseuille has an MC at alpha 1.7; the profile dependence of the alpha ratio (skewexp) is not tested against MC.
