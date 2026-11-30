# Model C split-angle scan vs gated MC

Reference results_mcG12_cases (_D1000_v10_zg6000_cap15); model C files results_modelC/deep_D1000/modelC_<medium>_th<thc>.npz. Ratios model / MC; signal on the absolute scale (MC single-scattering normalisation, no fitted factor).


## blood

Rate model / MC and signal model / MC (absolute) for the plain EHF and C per theta_c (deg).

| Z_g (um) | rate EHF | rate C 20 | signal EHF | signal C 20 |
|---|---|---|---|---|
| 100 | 1.01 | 1.01 | 0.90 | 0.97 |
| 300 | 1.04 | 1.03 | 0.82 | 1.04 |
| 500 | 1.03 | 0.99 | 0.66 | 1.08 |
| 700 | 0.86 | 0.95 | 0.51 | 1.09 |
| 1000 | 2.59 | 1.09 | 0.34 | 1.06 |
| 1300 | nan | 1.01 | nan | 0.84 |
| 1600 | nan | 1.08 | nan | 0.73 |
| 1900 | nan | 0.95 | nan | 0.70 |

Signal fractions by number of wide events n = 1 / 2 / 3 / >= 4 (model: of G; MC: of the n >= 1 signal, Hwide over 100 um).

| Z_g (um) | theta_c | MC n=0 share | MC | C |
|---|---|---|---|---|
