import sys, os, math, time
sys.path.insert(0, os.getcwd())
import numpy as np
from phasefn import GK, _TH
from cte_slab import SlabCTE, legendre_moments, pgrid, K0
pf = GK.matched(0.49, 0.96); gl = legendre_moments(pf.pdf(_TH), 600)
D, vmax = 2000.0, 5000.0
vp = lambda z: -4 * vmax * (2 * z / D - 1) / D
p, win = pgrid(32000.0, 40.0); print('points on the line', len(p), 'sigma', p[0].real)
pp = p[[0, 3, 20, 100, 300]]
ref = None
for bottom in ('matched', 'static'):
    for N, dz in ((64, 2.5), (64, 1.25), (96, 2.5), (128, 2.5)):
        t = time.time(); M = SlabCTE(0.035, gl, N=N, D=D, dz=dz, bottom=bottom)
        o = M.moments(pp, vp(M.z)); t1 = time.time() - t
        t = time.time(); d = M.density(pp, vp(M.z)); t2 = time.time() - t
        la = M.zint(d['late']); ea = M.zint(d['early'])
        print(f'{bottom} N {N} dz {dz} nz {M.nz} fdm {M.fdm:.1e}: moments {t1:.1f} s, density {t2:.1f} s for {len(pp)} p')
        for i in range(len(pp)):
            print(f'    p {pp[i]:.3g}: G0 {o["G0"][i]:.6e} G0x/G0-1 {abs(o["G0x"][i] / o["G0"][i] - 1):.1e}  M2x {o["M2x"][i]:.6e} M2i {o["M2i"][i]:.6e} '
                  f'M4x {o["M4x"][i]:.5e}  late/M2x-1 {abs(la[i] / o["M2x"][i] - 1):.1e} early/M2x-1 {abs(ea[i] / o["M2x"][i] - 1):.1e}')
