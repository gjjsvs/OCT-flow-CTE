# Blood over the full 2 mm channel (Claude, 25 Nov 2026)

Data: results_mcC_deep (stage C MC, 1e6 photons, Gegenbauer alpha = 0.49, planes every 20 um, mus = 35 /mm).

## Forward check (blooddeep_forward.png)
Decorrelation rate ratio MC XM / EHF with the real (GK 0.49) phase function, and XG/P (exact vs paraxial kinematics, Gauss-Born):

| z (um) | mus*z | MC/EHF-real | MC/EHF-Gauss | XG/P |
|---|---|---|---|---|
| 200 | 7 | 1.00 | 0.40 | 0.95 |
| 400 | 14 | 1.03 | 0.47 | 0.83 |
| 600 | 21 | 0.96 | 0.51 | 0.68 |
| 800 | 28 | 0.84 | 0.49 | 0.58 |
| 1000 | 35 | 0.79 | 0.48 | 0.54 |
| 1200 | 42 | 0.84 | 0.52 | 0.57 |
| 1500 | 53 | 1.05 | 0.70 | 0.75 |
| 1700 | 60 | 0.83 | 0.60 | 0.61 |
| 1900 | 67 | 0.58 | 0.42 | 0.41 |

The real-b EHF stays within 5% of the MC to about 0.6 mm. The 1.05 at 1.5 mm is a crossing, not agreement.
XG/P falls well before MC/EHF-real does, so the small-angle EHF with the true phase function absorbs part of the wide-angle error (both kinematics and phase function enter).

## Inversion (blooddeep_inversion.png; npz in results_blooddeep_s1)
- zfit 600, stride 1: error <= 2% of v_max over 0-0.6 mm.
- zfit 1000, stride 2: drifts to -12% at 1 mm.
- full depth, stride 2: about -13% at 1 mm, near 0 at 1.35 mm, +80% at 1.9 mm (chi2/n 31).
- the earlier run in results_invglobal_blooddeep used alpha = 1 in the model against alpha = 0.49 data and stride 5: -30 to -40% mid-depth, +54% at 1.9 mm.
- stride5_biased/: alpha 0.49 but 100 um planes; kept for reference only, biased.

The shallow profile is not affected by fitting deeper planes (in contrast to PS mus=10).
Beyond mus*z of about 20 the model, not the noise, limits the inversion: this is what the wide-angle correction has to fix.
