"""Direction statistics of photons still inside a 2 mm blood slab (both faces open) vs path length; and in a
semi-infinite medium (static backdrop). Starts straight down at z = 0."""
import os, sys, math; sys.path.insert(0, os.getcwd())
import numpy as np
from phasefn import GK
pf = GK.matched(0.49, 0.96); mus = 35e-3
rs = np.random.RandomState(11)


def rotate(s, ct, ph):
    st = np.sqrt(np.clip(1 - ct * ct, 0, None)); ux, uy, uz = s.T
    den = np.sqrt(np.clip(1 - uz * uz, 1e-12, None))
    nx = st * (ux * uz * np.cos(ph) - uy * np.sin(ph)) / den + ux * ct
    ny = st * (uy * uz * np.cos(ph) + ux * np.sin(ph)) / den + uy * ct
    nz = -st * np.cos(ph) * den + uz * ct
    o = np.stack([nx, ny, nz], 1); return o / np.linalg.norm(o, axis=1, keepdims=True)


for label, zbot in (('slab 2 mm (matched)', 2000.0), ('semi-infinite (static)', 1e9)):
    N = 400000
    s = np.tile([math.sin(1e-3), 0.0, math.cos(1e-3)], (N, 1)); z = np.zeros(N); L = np.zeros(N); alive = np.ones(N, bool)
    marks = [1000, 2000, 4000, 6000, 8000, 12000]; acc = {mk: np.zeros(4) for mk in marks}
    while alive.any() and L[alive].min() < marks[-1]:
        k = np.nonzero(alive)[0]
        ell = -np.log1p(-rs.random_sample(len(k))) / mus
        Lp = L[k].copy(); zp = z[k].copy()
        z[k] += ell * s[k, 2]; L[k] += ell
        for mk in marks:                                   # photons whose path crosses mk on this leg, still inside there
            c = (Lp < mk) & (L[k] >= mk)
            zc = zp + (mk - Lp) * s[k, 2]
            c &= (zc >= 0) & (zc <= zbot)
            if c.any():
                kk = k[c]
                acc[mk] += [c.sum(), ((s[kk, 0] * s[kk, 2]) ** 2).sum(), (s[kk, 2] ** 2).sum(), zc[c].sum()]
        alive[k] &= (z[k] >= 0) & (z[k] <= zbot)
        k = np.nonzero(alive)[0]
        s[k] = rotate(s[k], pf.sample_ct(rs, len(k), np), 2 * math.pi * rs.random_sample(len(k)))
    out = {mk: (int(v[0]), 15 * v[1] / v[0], 3 * v[2] / v[0], v[3] / v[0]) for mk, v in acc.items() if v[0] > 0}
    print(label)
    for mk in marks:
        if mk in out:
            n, a, b, zm = out[mk]
            print(f'  path {mk / 1000:4.1f} mm: {n:6d} photons inside; 15 <(s_x s_z)^2> = {a:.3f}; 3 <s_z^2> = {b:.3f}; mean depth {zm:.0f} um')
