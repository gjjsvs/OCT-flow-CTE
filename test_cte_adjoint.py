"""Checks of the adjoint routes of cte_slab.py (CPU, about a minute; Claude, 3 Dec 2026). Log: results_cte/test_cte_adjoint.log.

7. Depth density of the second moment: Int C_late dz = Int C_early dz = M2x of moments(), real and complex p, both
   backdrops, two grids (the difference is the grid error of the depth integral).
8. Kernel in a profile basis: c^T K c = M2x of moments() for three profiles of the family
   v = (1 - u^2)(c0 + c1 u + c2 u^2), u = 2 z / D - 1, with one kernel K (K does not depend on the profile).
Slab 300 um, mu_s 0.03 /um, HG 0.8 (the medium of test 6 of test_cte_slab.py).
Usage: python test_cte_adjoint.py
"""
import time
import numpy as np
from phasefn import HG, _TH
from cte_slab import SlabCTE, legendre_moments

t00 = time.time()
D, mus, vmax = 300.0, 0.03, 5000.0
gl = legendre_moments(HG(0.8).pdf(_TH), 300)
p = np.array([0.001 + 0j, 0.001 + 0.004j, 0.002 + 0.03j])
u = lambda z: 2 * z / D - 1
dB = lambda z: np.array([-4 * u(z) / D, (1 - 3 * u(z) ** 2) * 2 / D, (2 * u(z) - 4 * u(z) ** 3) * 2 / D])
profiles = {'Poiseuille': (1.0, 0.0, 0.0), 'skew 0.8': (1.0, -0.8, 0.0), 'blunt, skewed': (1.0, 0.3, 0.5)}


def say(*a):
    print(*a, flush=True)


say('7. depth density of the second moment: integrals of C_late, C_early against M2x (Poiseuille)')
for bottom in ('matched', 'static'):
    for N, dz in ((32, 2.0), (32, 1.0)):
        M = SlabCTE(mus, gl, N=N, D=D, dz=dz, bottom=bottom); vp = vmax * dB(M.z)[0]
        o = M.moments(p, vp, order=2); d = M.density(p, vp)
        il, ie = M.zint(d['late']), M.zint(d['early'])
        say(f'   {bottom:8s} N {N} dz {dz}: late / M2x - 1: ' + ', '.join(f'{abs(x / y - 1):.1e}' for x, y in zip(il, o['M2x']))
            + '; early / M2x - 1: ' + ', '.join(f'{abs(x / y - 1):.1e}' for x, y in zip(ie, o['M2x'])))
        cuts = np.array([0, M.nz // 3, 2 * M.nz // 3, M.nz])
        dc = M.density(p, vp, cuts=cuts)
        say(f'            sum over three depth bins / whole integral - 1: {abs(dc["late"].sum(1) / il - 1).max():.1e} (late), '
            f'{abs(dc["early"].sum(1) / ie - 1).max():.1e} (early)')

say('8. kernel in the profile basis: c^T K c against M2x of moments(), one K for three profiles')
for bottom in ('matched', 'static'):
    M = SlabCTE(mus, gl, N=32, D=D, dz=1.0, bottom=bottom)
    kb = M.kernel_basis(p, dB(M.z))
    asym = None
    for name, c in profiles.items():
        c = vmax * np.array(c); o = M.moments(p, c @ dB(M.z), order=2)
        q = np.einsum('k,bkl,l->b', c, kb['K'], c)
        say(f'   {bottom:8s} {name:14s}: c^T K c / M2x - 1: ' + ', '.join(f'{abs(x / y - 1):.1e}' for x, y in zip(q, o['M2x']))
            + f'; M2x / G0 at p[0]: {(o["M2x"][0] / o["G0"][0]).real:.4e} rad^2/s^2')
    say(f'            G0 of kernel_basis / moments - 1: {abs(kb["G0"] / o["G0"] - 1).max():.1e}')
say(f'done in {time.time() - t00:.0f} s')
