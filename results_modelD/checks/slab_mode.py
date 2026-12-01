"""Depth distribution of photons trapped in the 2 mm slab at long paths (MC, GK blood) against the slowest diffusion
mode of model D's slab (extrapolated boundaries); the shear exposure <v'^2> weighted by phi^2 (forward x adjoint)."""
import os, sys, math; sys.path.insert(0, os.getcwd())
import numpy as np
from phasefn import GK
pf = GK.matched(0.49, 0.96); mus = 35e-3; Dch = 2000.0; vmax = 5000.0
rs = np.random.RandomState(12)
def rotate(s, ct, ph):
    st = np.sqrt(np.clip(1 - ct * ct, 0, None)); ux, uy, uz = s.T
    den = np.sqrt(np.clip(1 - uz * uz, 1e-12, None))
    nx = st * (ux * uz * np.cos(ph) - uy * np.sin(ph)) / den + ux * ct
    ny = st * (uy * uz * np.cos(ph) + ux * np.sin(ph)) / den + uy * ct
    nz = -st * np.cos(ph) * den + uz * ct
    o = np.stack([nx, ny, nz], 1); return o / np.linalg.norm(o, axis=1, keepdims=True)
N = 1_000_000
s = np.tile([math.sin(1e-3), 0.0, math.cos(1e-3)], (N, 1)); z = np.zeros(N); L = np.zeros(N); alive = np.ones(N, bool)
edges = np.linspace(0, Dch, 41); H = {6000: np.zeros(40), 9000: np.zeros(40)}
while alive.any() and L[alive].min() < 9000:
    k = np.nonzero(alive)[0]
    ell = -np.log1p(-rs.random_sample(len(k))) / mus
    Lp = L[k].copy(); zp = z[k].copy()
    z[k] += ell * s[k, 2]; L[k] += ell
    for mk in H:
        c = (Lp < mk) & (L[k] >= mk); zc = zp + (mk - Lp) * s[k, 2]; c &= (zc >= 0) & (zc <= Dch)
        H[mk] += np.histogram(zc[c], edges)[0]
    alive[k] &= (z[k] >= 0) & (z[k] <= Dch)
    k = np.nonzero(alive)[0]
    s[k] = rotate(s[k], pf.sample_ct(rs, len(k), np), 2 * math.pi * rs.random_sample(len(k)))
zc = 0.5 * (edges[1:] + edges[:-1]); vp2 = (4 * vmax * (Dch - 2 * zc) / Dch ** 2) ** 2
zb = 480.0; W = Dch + 2 * zb; modeD = np.sin(math.pi * (zc + zb) / W)
def expo(phi):
    w = phi ** 2; return (w * vp2).sum() / w.sum()
print('density at the walls / centre and <v\'^2> weighted by phi^2 (1/s^2):')
print(f'  diffusion mode (z_b 480 um): wall/centre {modeD[0] / modeD[20]:.2f}, <v\'^2> {expo(modeD):.2f}')
for mk, h in H.items():
    hs = h / h.max()
    print(f'  MC trapped photons at path {mk / 1000:g} mm ({int(h.sum())} crossings): wall bins / centre {hs[0]:.2f} / {hs[-1]:.2f}, <v\'^2> {expo(h):.2f}, ratio diffusion / MC {expo(modeD) / expo(h):.3f}')
    print('   profile (every 4th bin):', ' '.join(f'{x:.2f}' for x in hs[::4]), ' diffusion:', ' '.join(f'{x:.2f}' for x in (modeD / modeD.max())[::4]))
