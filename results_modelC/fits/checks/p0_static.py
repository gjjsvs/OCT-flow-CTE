import numpy as np
m = np.load('results_mcG12/mcC_GX_blood_zg6000_cap15.npz', allow_pickle=True)
s = np.load('results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz', allow_pickle=True)
Z = m['Z']; pm = np.real(m['P0']); ps = np.interp(Z, s['Z'], np.real(s['P0']))
for z in (1000, 1500, 1800, 1950, 2100, 2250, 2500, 2750, 3000, 4000, 5000, 5900):
    i = np.argmin(abs(Z - z))
    print(f'Z_g {Z[i]:6.0f} um  P0 static/matched {ps[i] / pm[i]:.3f}  share from paths below the channel {1 - pm[i] / ps[i]:.2f}')
