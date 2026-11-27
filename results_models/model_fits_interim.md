# Velocity retrieval with the plain EHF and models A and B (12 mm gated MC)

Error v_est - v_true in % of v_max, median (rms) per depth band; iterated correction (iterate_model.py), up to 2 iterations from the plain-EHF fit.


## blood (fit to 2000 um)

| model | file | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | chi2/n fit | chi2/n true |
|---|---|---|---|---|---|---|---|
| plain EHF | invg_blood_zg6000_cap15_GX_real_results_mcG12_0.49_z2000.npz | -3.4 (4.9) | -18.0 (17.4) | -13.3 (13.9) | +29.0 (37.7) | 26.36 | 228.05 |
| model A (path delay) | invg_blood_zg6000_cap15_GXA1_real_results_mcG12_A_0.49_z2000.npz | -2.4 (4.3) | -20.2 (19.0) | -22.7 (24.5) | +10.6 (27.0) | 45.50 | 372.56 |
| model B (wide events) | invg_blood_zg6000_cap15_GXB1_real_results_mcG12_B_0.49_z2000.npz | -2.4 (4.4) | -16.5 (16.1) | -30.3 (33.7) | +22.3 (32.7) | 26.33 | 241.56 |

## ps5 (fit to 2000 um)

| model | file | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | chi2/n fit | chi2/n true |
|---|---|---|---|---|---|---|---|
| plain EHF | invg_ps5_zg6000_cap15_GX_real_results_mcG12_z2000.npz | -9.4 (9.1) | -12.1 (12.0) | -6.1 (7.5) | +49.2 (57.8) | 23.86 | 68.23 |
| EHF + backscatter lobe | invg_ps5_zg6000_cap15_GXL1_real_results_mcG12_lobe_z2000.npz | -4.4 (4.2) | -4.7 (4.7) | -5.0 (5.5) | +8.5 (14.3) | 12.46 | 68.51 |
| model A (path delay) | invg_ps5_zg6000_cap15_GXA1_real_results_mcG12_A_z2000.npz | -10.8 (10.6) | -13.5 (13.2) | -21.6 (20.9) | -12.1 (13.9) | 24.15 | 85.78 |
| model B (wide events) | invg_ps5_zg6000_cap15_GXB1_real_results_mcG12_B_z2000.npz | -10.8 (10.6) | -13.9 (13.7) | -21.4 (20.8) | -11.3 (13.6) | 25.13 | 91.55 |

## ps10 (fit to 1300 um)

| model | file | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | chi2/n fit | chi2/n true |
|---|---|---|---|---|---|---|---|
| plain EHF | invg_ps10_zg6000_cap15_GX_real_results_mcG12_z1300.npz | -6.2 (6.1) | -10.3 (10.0) | -7.1 (7.1) | - | 2.51 | 13.69 |
| EHF + backscatter lobe | invg_ps10_zg6000_cap15_GXL1_real_results_mcG12_lobe_z1300.npz | -1.8 (2.2) | -7.8 (7.4) | -4.3 (4.7) | - | 2.96 | 12.08 |
| model A (path delay) | invg_ps10_zg6000_cap15_GXA2_real_results_mcG12_A_z1300.npz | -5.4 (5.2) | -11.8 (11.3) | -12.4 (11.9) | - | 2.28 | 24.50 |
| model B (wide events) | invg_ps10_zg6000_cap15_GXB2_real_results_mcG12_B_z1300.npz | -5.2 (5.1) | -11.8 (11.4) | -11.6 (11.3) | - | 2.04 | 23.48 |
