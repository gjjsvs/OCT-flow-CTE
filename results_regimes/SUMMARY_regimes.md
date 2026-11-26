# Decorrelation-rate regimes vs split-step runs

g = 0.98; boundaries in mus z: single < 0.09, weak < 0.3, gap 0.3-2.5, EHF small-angle 2.5-10.0, transport > 10.0
Values: median over depth layers in each band (- = no data). Note: results/ mus=10 (N=8192) is unreliable beyond mus z ~ 10.5.

| series | single | weak | gap | EHF small-angle | transport |
|---|---|---|---|---|---|
| rate/r_b, mus=1 corr | - | 1.53 (17) | 2.06 (170) | - | - |
| rate/mixture prediction, mus=1 corr | - | 1.02 (17) | 0.76 (22) | - | - |
| F_b, mus=1 corr | 0.87 (9) | 0.59 (21) | 0.19 (170) | - | - |
| rate/r_b, mus=2.5 corr | - | 2.13 (3) | 4.88 (88) | 12.10 (100) | - |
| rate/mixture prediction, mus=2.5 corr | - | 1.06 (3) | 0.61 (3) | - | - |
| F_b, mus=2.5 corr | 0.84 (4) | 0.54 (8) | 0.08 (88) | 0.00 (100) | - |
| rate/r_b, mus=5 corr | - | - | 8.60 (44) | 19.07 (150) | - |
| rate/mixture prediction, mus=5 corr | - | - | 0.59 (1) | - | - |
| F_b, mus=5 corr | 0.79 (2) | 0.52 (4) | 0.05 (44) | 0.00 (150) | - |
| rate/r_b, mus=10 corr | - | - | 12.48 (22) | 28.46 (75) | 43.52 (100) |
| rate/mixture prediction, mus=10 corr | - | - | - | - | - |
| F_b, mus=10 corr | 0.78 (1) | 0.51 (2) | 0.04 (22) | 0.00 (75) | 0.00 (100) |
| shared/independent, mus=1 nk=1 | - | 1.26 (16) | 1.27 (170) | - | - |
| shared/independent, mus=2.5 nk=1 | - | - | 1.21 (88) | 1.00 (100) | - |
| shared/independent, mus=2.5 nk=96 | - | 1.53 (2) | 1.30 (88) | 0.98 (100) | - |
| shared/independent, mus=5 nk=1 | - | - | 1.15 (41) | 1.01 (150) | - |
| shared/independent, mus=5 nk=96 | - | - | 1.17 (41) | 1.02 (150) | - |
| shared/independent, mus=10 nk=1 | - | - | 1.10 (20) | 1.02 (75) | 1.00 (100) |
| shared/independent, mus=10 nk=96 | - | - | 1.17 (20) | 1.00 (75) | 0.99 (100) |
| wide/paraxial | - | - | 0.99 (44) | 0.95 (150) | - |
| gated/ungated, mus=2.5 corr N=8192 | - | 1.09 (3) | 1.00 (88) | 0.93 (100) | - |
| gated/ungated, mus=2.5 indep N=8192 | - | - | 0.96 (88) | 0.96 (100) | - |
| gated/ungated, mus=5 corr N=8192 | - | - | 0.99 (44) | 0.98 (150) | - |
| gated/ungated, mus=5 indep N=8192 | - | - | 1.04 (41) | 0.96 (150) | - |
| gated/ungated, mus=10 corr N=8192 | - | - | 0.98 (22) | 0.95 (75) | 1.00 (100) |
| gated/ungated, mus=10 indep N=8192 | - | - | 0.93 (20) | 0.97 (75) | 1.00 (100) |
| gated/ungated, mus=5 corr N=16384 | - | - | 0.96 (44) | 0.94 (150) | - |
| gated/ungated, mus=10 corr N=16384 | - | - | 0.97 (21) | 0.98 (75) | 0.94 (100) |

(n) = number of depth layers in the band.
