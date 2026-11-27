# Velocity retrieval with the plain EHF and models A and B (12 mm gated MC)

Error v_est - v_true in % of v_max, median (rms) per depth band; iterated correction (iterate_model.py), up to 2 iterations from the plain-EHF fit.


## blood (fit to 2000 um)

| model | file | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | chi2/n fit | chi2/n true |
|---|---|---|---|---|---|---|---|
| plain EHF | invg_blood_zg6000_cap15_GX_real_results_mcG12_0.49_z2000.npz | -3.4 (4.9) | -18.0 (17.4) | -13.3 (13.9) | +29.0 (37.7) | 26.36 | 228.05 |
| model A (path delay) | invg_blood_zg6000_cap15_GXA2_real_results_mcG12_A_0.49_z2000.npz | -2.6 (4.7) | -21.5 (20.3) | -23.9 (25.6) | +7.7 (25.8) | 46.03 | 428.58 |
| model B (wide events) | invg_blood_zg6000_cap15_GXB2_real_results_mcG12_B_0.49_z2000.npz | -2.7 (4.7) | -17.6 (17.0) | -33.3 (35.9) | +21.7 (31.7) | 23.19 | 263.74 |

## ps5 (fit to 2000 um)

| model | file | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | chi2/n fit | chi2/n true |
|---|---|---|---|---|---|---|---|
| plain EHF | invg_ps5_zg6000_cap15_GX_real_results_mcG12_z2000.npz | -9.4 (9.1) | -12.1 (12.0) | -6.1 (7.5) | +49.2 (57.8) | 23.86 | 68.23 |
| EHF + backscatter lobe | invg_ps5_zg6000_cap15_GXL1_real_results_mcG12_lobe_z2000.npz | -4.4 (4.2) | -4.7 (4.7) | -5.0 (5.5) | +8.5 (14.3) | 12.46 | 68.51 |
| model A (path delay) | invg_ps5_zg6000_cap15_GXA2_real_results_mcG12_A_z2000.npz | -9.0 (8.7) | -10.7 (10.6) | -8.0 (9.2) | +55.9 (62.0) | 22.24 | 44.07 |
| model B (wide events) | invg_ps5_zg6000_cap15_GXB2_real_results_mcG12_B_z2000.npz | -8.8 (8.5) | -10.7 (10.6) | -8.6 (9.4) | +56.6 (63.2) | 22.13 | 38.43 |

## ps10 (fit to 1300 um)

| model | file | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | chi2/n fit | chi2/n true |
|---|---|---|---|---|---|---|---|
| plain EHF | invg_ps10_zg6000_cap15_GX_real_results_mcG12_z1300.npz | -6.2 (6.1) | -10.3 (10.0) | -7.1 (7.1) | - | 2.51 | 13.69 |
| EHF + backscatter lobe | invg_ps10_zg6000_cap15_GXL1_real_results_mcG12_lobe_z1300.npz | -1.8 (2.2) | -7.8 (7.4) | -4.3 (4.7) | - | 2.96 | 12.08 |
| model A (path delay) | invg_ps10_zg6000_cap15_GXA2_real_results_mcG12_A_z1300.npz | -5.4 (5.2) | -11.8 (11.3) | -12.4 (11.9) | - | 2.28 | 24.50 |
| model B (wide events) | invg_ps10_zg6000_cap15_GXB2_real_results_mcG12_B_z1300.npz | -5.2 (5.1) | -11.8 (11.4) | -11.6 (11.3) | - | 2.04 | 23.48 |
