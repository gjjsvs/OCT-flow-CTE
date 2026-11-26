# Spikes in the gated MC and the optimizer failure in the shallow blood fit (Claude, 26 Nov 2026)

## Symptom
Blood, gated MC (10^7 walk pairs, plane-crossing junction estimator): at a few % of the gate depths g(tau) levels off
at 0.1-0.5 instead of decaying (e.g. 815-820 um: 0.24-0.33), in one replicate but not the other. One of the eight
batch groups then carries ~45 % of the power at that depth. The global fit to 0.6 mm (planes every 20 um) oscillated
between 400 and 600 um and ended at chi2/n 24.9 while the true profile gives 23.4: an optimizer failure.

## Cause
Single junction pairs carrying 10-60 % of a gate's signal. All have (i) a nearly forward junction turn (5-25 deg; the
blood phase function is 1e3-1e5 x p(180) there) and (ii) at least one walk crossing the junction plane at a grazing
angle, |s_z| = 0.01-0.2, so that the crossing weight 1/|s_z| is large. These paths (deepest point reached while
travelling almost horizontally) are physical, but the plane-crossing estimator samples them with infinite variance.

## Test: the spikes break the fit
Removing the 3 spiked planes below 0.6 mm (only 200 um was in the stride-4 plane set) and refitting: chi2/n 4.66
(true profile 24.7), error +0.4 / -0.8 / -6.4 % (mus z 0.3-2.5 / 2.5-10 / >10), no oscillation (before: rms 38 %
beyond mus z 10). A control fit with planes every 10 um on the original data also converged (chi2/n 7.7).

## Fix (mc_gated.py, now the default)
1. Track-length estimator (`estimator='track'`): the new-depth part of every flight is cut into pieces <= 2.5 um,
   each deposited in its (depth slab, lateral bin) cell with its length as weight; pair weight
   mus p(turn) l_a l_b / (A_bin dz). Same expectation as the plane-crossing estimator (validated: single-scattering
   G(Z,0) within 1 % of the analytic value, g(tau) within 1.5 % of the EHF), but a grazing walk spreads its weight over
   many cells instead of concentrating 1/|s_z| in one. About 2x slower per walk.
2. Cap on the junction turn (`cap_deg`, default for the 12-mm run 15 deg): for turns smaller than 15 deg the phase
   function at the junction is replaced by p(15 deg). The removed weight is tallied (`cap_lost` in the output).

Blood, 7.5e5 walk pairs, same walks:
| version | planes with plateau excess > 0.03 | > 0.1 | largest |
|---|---|---|---|
| plane crossings (1.5e6 pairs) | 60 | 25 | 0.76 |
| track length | 46 | 9 | 0.34 |
| track length + 15 deg cap | 4 | 0 | 0.036 (noise) |
Bias of the cap (median share of the signal removed): 0.1 % (0-0.5 mm), 1.2 % (0.5-1), 3.4 % (1-1.5), 3.8 % (1.5-2 mm);
decorrelation rate unchanged (median ratio 1.000 in all bands).
Fit to 0.6 mm on these data with the stride-4 planes that failed before: chi2/n 4.68 (true 27.3), error +0.4 / -0.9 /
-6.5 % (rms 7.3): converged.

## Choices
- Cap angle: 15 deg removes the spikes at a 3-4 % power bias at 1-2 mm in blood; a smaller angle (5 deg) halves the
  bias but lets more variance through; no cap leaves 2-3x weaker spikes. Rates are insensitive.
- Previous results_mcG data were made with the plane-crossing estimator without cap.
