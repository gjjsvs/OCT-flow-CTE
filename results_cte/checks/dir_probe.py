"""Convergence of the exit along the normal (cte_slab moments(muo=1, pdf=..)) with the number of ordinates and the grid,
blood slab, at a few points of the Bromwich line (CPU; Claude, 4 Dec 2026). Log: dir_probe.log.
Usage (from the project folder): python results_cte/checks/dir_probe.py [matched|static]"""
import sys, os, math, time
sys.path.insert(0, os.getcwd())
import numpy as np
from phasefn import GK, _TH
from cte_slab import SlabCTE, legendre_moments, pgrid

bottom = sys.argv[1] if len(sys.argv) > 1 else 'matched'
pf = GK.matched(0.49, 0.96); pdf = pf.pdf(_TH); gl = legendre_moments(pdf, 600)
D, vmax = 2000.0, 5000.0
vp = lambda z: -4 * vmax * (2 * z / D - 1) / D
p, win = pgrid(32000.0, 40.0); ks = [0, 5, 20, 50, 100, 200]; pp = p[ks]
print(f'{bottom}: points k = {ks} of the line (omega = k 1.96e-4 /um); values at muo = 1 and for all exit directions', flush=True)
ref = {}
for N, dz in ((48, 10.0), (64, 10.0), (64, 5.0), (96, 10.0), (128, 10.0), (160, 10.0)):
    t = time.time(); M = SlabCTE(0.035, gl, N=N, D=D, dz=dz, bottom=bottom)
    o = M.moments(pp, vp(M.z), muo=np.array([1.0, 0.98]), pdf=pdf)
    val = {'G0d': o['G0d'][:, 0], 'M2d': o['M2d'][:, 0], 'M4d': o['M4d'][:, 0], 'G0d98': o['G0d'][:, 1], 'M2d98': o['M2d'][:, 1],
           'G0': o['G0'], 'M2x': o['M2x'], 'M4x': o['M4x']}
    print(f'N {N} dz {dz:g} ({M.nz} cells, delta-M {M.fdm:.1e}, {time.time() - t:.0f} s)', flush=True)
    for k in ('G0d', 'M2d', 'M4d', 'G0d98', 'M2d98', 'G0', 'M2x', 'M4x'):
        line = f'   {k:6s} ' + ' '.join(f'{abs(x):.6e}' for x in val[k])
        if ref: line += '   change from the previous run: ' + ' '.join(f'{abs(x):.1e}' for x in (val[k] / ref[k] - 1))
        print(line, flush=True)
    ref = val
