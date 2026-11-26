# Paraxial EHF with the real phase function vs stage C Monte Carlo

Written 24 Nov 2026 (Claude). Script: ehf_phasefn.py (run_ehf_phasefn.bat). 3D paraxial EHF, plane velocity v(Z),
with the Gaussian screen correlation exp(-rho^2/rho0^2) replaced by b(rho) = 2D Fourier (Hankel) transform of the
small-angle phase function (forward hemisphere; backward fraction acts as loss). This is the b(s) of the original
formalism (session 90d79c33, first answer); the code had only ever used the Gaussian b.

Rates 1/tau at the 1/e crossing (s^-1). MC columns copied from results_mcC/SUMMARY_mc_stageC.md (exact kinematics).

| medium | z (um) | EHF Gauss | EHF-HG | MC XH | EHF-real | MC XM | EHF-real / XM | old EHF / XM | MC XG/P (kinematics) |
|---|---|---|---|---|---|---|---|---|---|
| PS mus 5 | 200 | 184 | 215 | 215 | 238 | 237 | 1.00 | 0.78 | 1.00 |
| PS mus 5 | 500 | 535 | 565 | 565 | 614 | 612 | 1.00 | 0.87 | 1.01 |
| PS mus 5 | 1000 | 4585 | 1415 | 1486 | 1901 | 1998 | 0.95 | 2.29 | 0.99 |
| PS mus 5 | 1500 | 5155 | 2496 | 2632 | 2966 | 3153 | 0.94 | 1.63 | 0.99 |
| PS mus 5 | 1900 | 14351 | 8506 | 8090 | 9506 | 9016 | 1.05 | 1.59 | 0.80 |
| PS mus 10 | 100 | 316 | 174 | 177 | 212 | 216 | 0.98 | 1.46 | 1.01 |
| PS mus 10 | 200 | 725 | 494 | 487 | 559 | 552 | 1.01 | 1.31 | 0.97 |
| PS mus 10 | 500 | 4834 | 1734 | 1790 | 2188 | 2259 | 0.97 | 2.14 | 0.97 |
| PS mus 10 | 1000 | 10215 | 4849 | 4963 | 5838 | 5750 | 1.02 | 1.78 | 0.78 |
| PS mus 10 | 1500 | 8340 | 5065 | 5832 | 5548 | 6291 | 0.88 | 1.33 | 0.94 |
| PS mus 10 | 1900 | 21163 | 14632 | 11494 | 15335 | 11836 | 1.30 | 1.79 | 0.59 |
| Blood (GK a=1) | 30 | 152 | - | 53 | 89 | 95 | 0.94 | 1.60 | 1.05 |
| Blood (GK a=1) | 60 | 468 | 199 | 204 | 318 | 320 | 0.99 | 1.46 | 0.99 |
| Blood (GK a=1) | 150 | 1735 | 751 | 736 | 1144 | 1115 | 1.03 | 1.56 | 0.96 |
| Blood (GK a=1) | 300 | 5056 | 2127 | 2126 | 3455 | 3314 | 1.04 | 1.53 | 0.89 |
| Blood (GK a=1) | 450 | 8658 | 4221 | 4040 | 6341 | 5528 | 1.15 | 1.57 | 0.77 |
| Blood (GK a=1) | 600 | 11869 | 6429 | 5457 | 9047 | 6809 | 1.33 | 1.74 | 0.65 |

Signal power, EHF-real / EHF-Gauss (MC XM/EHF band medians in brackets): PS mus 5: 1.39 (0.2 mm), 2.14 (0.5), 2.20 (1.0),
1.73 (1.5) [gap 1.62, EHF band 2.21, transport 2.21]; PS mus 10: 1.70, 2.11, 1.46, 1.16 [1.43, 2.03, 2.21];
blood: 1.08 (60 um), 1.47 (150), 1.45 (300), 1.22 (600) [1.09, 1.39, 1.66].

Reading: most of the factor ~2 rate error of the old forward model was the Gaussian kernel, not the EHF/paraxial
framework. With the real b(rho) the paraxial EHF is within about 5% of exact-kinematics MC down to mus z ~ 10
(PS) and to 0.3 mm in blood, and within 15% everywhere except the deepest planes (PS mus 10 at 1.9 mm: +30%;
blood at 0.6 mm: +33%), where angle saturation / exact kinematics is expected to matter. HG against MC XH agrees
equally well, so the result is not specific to one phase function. Signal power is partly captured (the gap and
EHF band excess is reproduced; deep, EHF-real underpredicts the MC power).
