import os, sys; sys.path.insert(0, os.getcwd())
import numpy as np
from ehf_core import rate
m = np.load('results_mcG12/mcC_GX_blood_zg6000_cap15.npz', allow_pickle=True)
s = np.load('results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz', allow_pickle=True)
assert np.allclose(m['Z'], s['Z']) and np.allclose(m['taus'], s['taus'])
Z, t = m['Z'], m['taus']
def g(o):
    G = np.abs(o['G']); return G / G[:, :1]
rm, rs = rate(g(m), t), rate(g(s), t)
sg = np.abs(s['sigG'][:, 1:]).mean(1) / np.abs(s['G'][:, 0])
c = float(s['coarse']); Hz = s['Hzmax']                      # (gate bin, zmax bin)
print('bottom', m['bottom'], s['bottom'], ' Hzmax', Hz.shape, 'coarse', c)
zb = (np.arange(Hz.shape[1]) + 0.5) * c
for z in (1500, 1800, 1950, 2100, 2250, 2500, 2750, 2950):
    i = np.argmin(abs(Z - z)); j = int(z // c)
    h = Hz[max(j - 2, 0):j + 3].sum(0); below = h[zb > 2000].sum() / h.sum()
    k = (Z > z - 60) & (Z < z + 60)
    print(f'Z_g {Z[i]:5.0f}: rate static / matched {rs[i] / rm[i]:.3f} (+-60 um mean {np.nanmean(rs[k] / rm[k]):.3f}); '
          f'static: share of signal (tau 0) with z_max > 2 mm {below:.2f}; |g| noise ~{sg[i]:.3f}')
