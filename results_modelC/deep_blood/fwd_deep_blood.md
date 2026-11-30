# Model C split-angle scan vs gated MC

Reference results_mcG12 (_zg6000_cap15); model C files results_modelC/deep_blood/modelC_<medium>_th<thc>.npz. Ratios model / MC; signal on the absolute scale (MC single-scattering normalisation, no fitted factor).


## blood

Rate model / MC and signal model / MC (absolute) for the plain EHF and C per theta_c (deg).

| Z_g (um) | rate EHF | rate C 20 | signal EHF | signal C 20 |
|---|---|---|---|---|
| 100 | 1.02 | 1.00 | 0.90 | 0.97 |
| 300 | 1.06 | 1.02 | 0.82 | 1.04 |
| 500 | 1.17 | 0.97 | 0.66 | 1.09 |
| 700 | 1.31 | 0.95 | 0.51 | 1.08 |
| 1000 | 1.37 | 0.98 | 0.34 | 1.02 |
| 1300 | 1.16 | 0.97 | 0.23 | 1.06 |
| 1600 | 1.21 | 1.00 | 0.16 | 1.10 |
| 1900 | 2.72 | 1.12 | 0.11 | 1.00 |
| 2200 | nan | 1.12 | nan | 1.02 |
| 2500 | nan | 1.06 | nan | 0.95 |
| 2800 | nan | 1.04 | nan | 0.82 |

Signal fractions by number of wide events n = 1 / 2 / 3 / >= 4 (model: of G; MC: of the n >= 1 signal, Hwide over 100 um).

| Z_g (um) | theta_c | MC n=0 share | MC | C |
|---|---|---|---|---|
