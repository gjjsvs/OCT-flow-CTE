import os
import numpy as np
from typing import Any
from invert_global import Medium, vtrue
from ehf_core import rate
D = 'results_mcC_deep'
out = {}
for a in (0.49, 1.0):
    m = Medium('blood', gk_alpha=a, zdata=2000.0); M = m.model('real')
    z = np.load(f'{D}/mcC_XM_blood.npz', allow_pickle=True); Z = z['Z']; taus = z['taus']
    js = np.round(Z / m.dz).astype(int) - 1
    g, P = M.g1(js, vtrue(m.zc), vtrue(Z), taus)
    out[a] = (rate(g, taus), P)
r: dict[str, Any] = {k: rate(np.abs(np.load(f'{D}/mcC_{k}_blood.npz')['G']) / np.abs(np.load(f'{D}/mcC_{k}_blood.npz')['G'][:, :1]), taus) for k in ('P', 'XG', 'XH', 'XM')}
e = np.load(f'{D}/ehf_blood.npz'); C = e['C']; r['EHFg'] = rate(np.abs(C) / np.abs(C[:, :1]), taus)
os.makedirs('results_blooddeep', exist_ok=True); np.savez('results_blooddeep/fwd_blooddeep.npz', Z=Z, ehf049=out[0.49][0], ehf1=out[1.0][0], P049=out[0.49][1], **r)
for zz in (50, 100, 200, 300, 500, 800, 1000, 1500, 1900):
    i = np.argmin(abs(Z - zz))
    print(f'{Z[i]:5.0f} XM {r["XM"][i]:8.0f} EHFreal049 {out[0.49][0][i]:8.0f} ratio {r["XM"][i]/out[0.49][0][i]:.2f}  XG/P {r["XG"][i]/r["P"][i]:.2f}  EHFg {r["EHFg"][i]:8.0f}')
