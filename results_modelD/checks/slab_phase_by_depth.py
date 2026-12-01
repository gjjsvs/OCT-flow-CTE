"""Where in the channel does model D overestimate the Doppler phase variance? (CPU; Claude, 1 Dec 2026)

Same walk as slab_doppler_mc.py (blood GK, Poiseuille 2 mm channel, photons in straight down, broad detection at the
top, bulk phase Omega = -K0 Sum_legs s_x dv). Each leg's phase and length are assigned to the 100 um depth bin of its
midpoint: Omega = Sum_b Omega_b, so Var(Omega) = Sum_b Cov(Omega, Omega_b) exactly. For detected photons with path
length 8-12 mm: per bin, Cov(Omega, Omega_b) from the MC against model D's local value 2 K0^2 l2 v'(z_b)^2 / 15 times
the MC's own mean path length in the bin. A ratio D / MC above 1 concentrated at the walls supports the wall mechanism
(photons that survive next to an absorbing wall move inward, into weaker shear); a uniform ratio does not.
Usage: python results_modelD/checks/slab_phase_by_depth.py [--n 1000000] [--bottom matched|static]
"""
import os, sys, math, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
from phasefn import GK
from model_b import K0
from invert_global import vprof

p = argparse.ArgumentParser()
p.add_argument('--n', type=int, default=1_000_000)
p.add_argument('--batch', type=int, default=200_000)
p.add_argument('--bottom', default='matched')
p.add_argument('--smin', type=float, default=8000.0)
p.add_argument('--smax', type=float, default=12000.0)
a = p.parse_args()
pf = GK.matched(0.49, 0.96); mus = 35e-3; Dch = 2000.0
l2 = 1.0 / (mus * (1 - pf.g2))
nb = 20; be = np.linspace(0, Dch, nb + 1); zc = 0.5 * (be[1:] + be[:-1])
v = lambda z: vprof(z)
vp = 4 * 5000.0 * (Dch - 2 * zc) / Dch ** 2
rs = np.random.RandomState(31)


def rotate(s, ct, ph):
    st = np.sqrt(np.clip(1 - ct * ct, 0, None)); ux, uy, uz = s.T
    den = np.sqrt(np.clip(1 - uz * uz, 1e-12, None))
    nx = st * (ux * uz * np.cos(ph) - uy * np.sin(ph)) / den + ux * ct
    ny = st * (uy * uz * np.cos(ph) + ux * np.sin(ph)) / den + uy * ct
    nz = -st * np.cos(ph) * den + uz * ct
    o = np.stack([nx, ny, nz], 1); return o / np.linalg.norm(o, axis=1, keepdims=True)


cov = np.zeros(nb); lsum = np.zeros(nb); var = 0.0; cnt = 0
for b0 in range(0, a.n, a.batch):
    N = min(a.batch, a.n - b0)
    s = np.tile([math.sin(1e-3), 0.0, math.cos(1e-3)], (N, 1)); z = np.zeros(N); L = np.zeros(N)
    Ob = np.zeros((N, nb)); Lb = np.zeros((N, nb)); alive = np.ones(N, bool)
    ell = -np.log1p(-rs.random_sample(N)) / mus; z += ell * s[:, 2]; L += ell
    if a.bottom == 'matched':
        alive &= z <= Dch
    while alive.any():
        k = np.nonzero(alive)[0]
        s[k] = rotate(s[k], pf.sample_ct(rs, len(k), np), 2 * math.pi * rs.random_sample(len(k)))
        ell = -np.log1p(-rs.random_sample(len(k))) / mus
        z0 = z[k]; z1 = z0 + ell * s[k, 2]; out_top = z1 < 0
        inn = ~out_top
        zm = 0.5 * (z0 + z1); bi = np.clip((zm / (Dch / nb)).astype(np.int64), 0, nb - 1)
        inch = inn & (zm >= 0) & (zm <= Dch)
        kk = k[inch]
        np.add.at(Ob, (kk, bi[inch]), -K0 * s[kk, 0] * (v(z1[inch]) - v(z0[inch])))
        np.add.at(Lb, (kk, bi[inch]), ell[inch])
        L[k] += np.where(out_top, z0 / np.maximum(-s[k, 2], 1e-12), ell); z[k] = z1
        ex = k[out_top]
        if len(ex):
            sel = ex[(L[ex] >= a.smin) & (L[ex] < a.smax)]
            if len(sel):
                Om = Ob[sel].sum(1)
                cov += (Om[:, None] * Ob[sel]).sum(0); lsum += Lb[sel].sum(0); var += (Om ** 2).sum(); cnt += len(sel)
        alive[k] = ~out_top & (L[k] < a.smax) & ((z1 <= Dch) if a.bottom == 'matched' else True)
    print(f'batch {b0 // a.batch + 1} done, {cnt} photons so far', flush=True)
cov /= cnt; lsum /= cnt; var /= cnt
pred = 2 * K0 ** 2 * l2 * vp ** 2 / 15 * lsum
print(f'{a.bottom}: {cnt} detected photons with path {a.smin / 1e3:g}-{a.smax / 1e3:g} mm; Var(Omega) MC {var:.4e}, '
      f'Sum of bin covariances {cov.sum():.4e}, model D local {pred.sum():.4e}, ratio D / MC {pred.sum() / var:.3f}')
print('bin (um) | mean path in bin (um) | Cov(Omega, Omega_b) MC | model D local | ratio D / MC')
for i in range(nb):
    print(f'{be[i]:5.0f}-{be[i + 1]:5.0f} | {lsum[i]:7.1f} | {cov[i]:.3e} | {pred[i]:.3e} | {pred[i] / cov[i] if cov[i] > 0 else float("nan"):.2f}')
