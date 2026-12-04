"""Broad-detection slab Monte Carlo with finer tallies, as the reference for cte_slab.py (CPU; Claude, 3 Dec 2026).

The walk of results_modelD/checks/slab_doppler_mc.py, unchanged: blood phase function (GK alpha 0.49, g 0.96), mu_s
35/mm, Poiseuille channel 2 mm, 5 mm/s along x; photons enter straight down, every event uses the full phase function,
every photon leaving through the top is detected; backdrop 'matched' (photons lost below the channel) or 'static' (the
same medium at rest, semi-infinite). Bulk Doppler frequency Omega = -K0 Sum_legs s_x (v(z_end) - v(z_start)).
Tallies per path-length bin (100 um): photons, Sum Omega^2, Sum Omega^4, Sum cos(Omega tau), each for the exit leg
without phase (x, as slab_doppler_mc.py) and with it (i); and per path window (--win) the covariance of Omega (x) with
its part accumulated in each 50 um depth bin (each leg's phase is divided exactly over the depth bins it crosses,
not assigned to its midpoint as in slab_phase_by_depth.py) and the mean path length per depth bin.
--cones 0.9,0.98: also photons, Sum Omega^2, Sum Omega^4 (x) per path-length bin for the photons that leave within a
cone about the normal (direction cosine above each value); the walk and the other tallies are unchanged.
--wlat 60,120,240: lateral selection, as a beam would make it. Each detected photon is weighted by exp(-rho^2 / w^2),
rho the lateral distance of its last collision from the point of entry (the overlap of an illuminating and a detecting
Gaussian mode of 1/e^2 intensity radius w, both along the normal, by translation invariance); weighted sums of 1,
Omega^2, Omega^4 (x) and of the squared weights (errors) per path-length bin, for all exit directions and for the exit
cone with direction cosine above 0.9. The walk and the other tallies are unchanged.
--profile skewexp | blunt3 | skew<s>: another flow profile in the channel (as mc_gated.MCG.v and kernel_closure.xprofile,
maximum 5 mm/s), to check the solver away from the parabola; default pois: the code as before.
Usage: python cte_slab_mc.py --bottom matched --seed 101 --n 1000000 --out results_cte/mc/slab_matched_s101.npz
"""
import os, math, argparse, time
import numpy as np
from phasefn import GK
from model_b import K0
from invert_global import vprof

ap = argparse.ArgumentParser()
ap.add_argument('--n', type=int, default=1_000_000)
ap.add_argument('--batch', type=int, default=200_000)
ap.add_argument('--bottom', default='matched')
ap.add_argument('--seed', type=int, default=101)
ap.add_argument('--out', required=True)
ap.add_argument('--win', default='1000,2000,4000,6000,8000,12000', help='edges of the path windows of the depth tallies (um)')
ap.add_argument('--cones', default='', help='direction cosines of exit cones about the normal, e.g. 0.9,0.98')
ap.add_argument('--wlat', default='', help='radii w (um) of Gaussian lateral weights exp(-rho^2 / w^2), e.g. 60,120,240')
ap.add_argument('--profile', default='pois', help='pois | skewexp | blunt3 | skew<s>')
a = ap.parse_args()
pf = GK.matched(0.49, 0.96); mus = 35e-3; Dch = 2000.0
edges = np.arange(0.0, 12200.0 + 1, 100.0); nb = len(edges) - 1
taus = np.r_[0, np.geomspace(2e-6, 2e-3, 60)]
zb = np.linspace(0.0, Dch, 41); nd = len(zb) - 1; dzb = Dch / nd
win = np.array([float(x) for x in a.win.split(',')]); nw = len(win) - 1
if a.profile == 'pois':
    v = lambda z: vprof(z)
elif a.profile.startswith('skew') and a.profile != 'skewexp':
    v = lambda z: vprof(z, Dch, 5000.0, float(a.profile[4:]))
else:
    _raw = {'skewexp': lambda x: (1 - x) * (1 - np.exp(-x / 0.1)), 'blunt3': lambda x: 1 - np.abs(2 * x - 1) ** 3}[a.profile]
    _nrm = float(_raw(np.linspace(0.0, 1.0, 20001)).max())
    v = lambda z: np.where((z > 0) & (z < Dch), 5000.0 * _raw(np.asarray(z, float) / Dch) / _nrm, 0.0)
rs = np.random.RandomState(a.seed)


def rotate(s, ct, ph):
    st = np.sqrt(np.clip(1 - ct * ct, 0, None)); ux, uy, uz = s.T
    den = np.sqrt(np.clip(1 - uz * uz, 1e-12, None))
    nx = st * (ux * uz * np.cos(ph) - uy * np.sin(ph)) / den + ux * ct
    ny = st * (uy * uz * np.cos(ph) + ux * np.sin(ph)) / den + uy * ct
    nz = -st * np.cos(ph) * den + uz * ct
    o = np.stack([nx, ny, nz], 1); return o / np.linalg.norm(o, axis=1, keepdims=True)


T = {k: np.zeros(nb) for k in ('cnt', 's2x', 's4x', 's2i', 's4i')}
T['cosx'] = np.zeros((nb, len(taus))); T['cosi'] = np.zeros((nb, len(taus)))
T['wcnt'] = np.zeros(nw); T['wcov'] = np.zeros((nw, nd)); T['wcov2'] = np.zeros((nw, nd)); T['wlen'] = np.zeros((nw, nd))
T['wvar'] = np.zeros(nw)
cones = np.array([float(x) for x in a.cones.split(',')]) if a.cones else np.zeros(0)
if len(cones): T['ccnt'] = np.zeros((len(cones), nb)); T['cs2'] = np.zeros((len(cones), nb)); T['cs4'] = np.zeros((len(cones), nb))
wlat = np.array([float(x) for x in a.wlat.split(',')]) if a.wlat else np.zeros(0); LCONE = (0.0, 0.9)
for kk in ('lw', 'l2', 'l4', 'lww', 'lw2', 'lw4') if len(wlat) else ():       # Sum W, W Om^2, W Om^4, W^2, W^2 Om^2, W^2 Om^4
    T[kk] = np.zeros((len(wlat), len(LCONE), nb))
t0 = time.time(); done = 0
for b0 in range(0, a.n, a.batch):
    N = min(a.batch, a.n - b0)
    s = np.tile([math.sin(1e-3), 0.0, math.cos(1e-3)], (N, 1)); z = np.zeros(N); L = np.zeros(N)
    Om = np.zeros(N); Ob = np.zeros((N, nd), np.float32); Lb = np.zeros((N, nd), np.float32); alive = np.ones(N, bool)
    ell = -np.log1p(-rs.random_sample(N)) / mus
    z1 = ell * s[:, 2]                                                # first flight: no Doppler (s_x = 0 for the beam)
    Lb += (np.clip(z1[:, None], zb[None, :-1], zb[None, 1:]) - zb[None, :-1]) / s[:, 2][:, None]
    z += z1; L += ell
    if len(wlat): X = ell * s[:, 0]; Y = ell * s[:, 1]                # lateral position (only for --wlat)
    if a.bottom == 'matched': alive &= z <= Dch
    while alive.any():
        k = np.nonzero(alive)[0]
        s[k] = rotate(s[k], pf.sample_ct(rs, len(k), np), 2 * math.pi * rs.random_sample(len(k)))
        ell = -np.log1p(-rs.random_sample(len(k))) / mus
        z0 = z[k]; z1 = z0 + ell * s[k, 2]; out = z1 < 0; sx = s[k, 0]; sz = s[k, 2]
        ex = k[out]
        if len(ex):
            Lx = L[ex] + z0[out] / np.maximum(-sz[out], 1e-12)
            ox = Om[ex]; oi = ox + K0 * sx[out] * v(z0[out])          # exit leg: -K0 s_x (v(0) - v(z0))
            bi = np.digitize(Lx, edges) - 1; ok = (bi >= 0) & (bi < nb)
            np.add.at(T['cnt'], bi[ok], 1.0)
            np.add.at(T['s2x'], bi[ok], ox[ok] ** 2); np.add.at(T['s4x'], bi[ok], ox[ok] ** 4)
            np.add.at(T['s2i'], bi[ok], oi[ok] ** 2); np.add.at(T['s4i'], bi[ok], oi[ok] ** 4)
            np.add.at(T['cosx'], bi[ok], np.cos(ox[ok, None] * taus[None, :]))
            np.add.at(T['cosi'], bi[ok], np.cos(oi[ok, None] * taus[None, :]))
            for ic, mc in enumerate(cones):
                oc = ok & (-sz[out] > mc)
                np.add.at(T['ccnt'][ic], bi[oc], 1.0); np.add.at(T['cs2'][ic], bi[oc], ox[oc] ** 2); np.add.at(T['cs4'][ic], bi[oc], ox[oc] ** 4)
            if len(wlat):
                r2 = X[ex] ** 2 + Y[ex] ** 2; o2 = ox ** 2
                for iw, ww in enumerate(wlat):
                    W = np.exp(-r2 / ww ** 2)
                    for ic, mc in enumerate(LCONE):
                        oc = ok & (-sz[out] > mc) & (W > 1e-12); b_ = bi[oc]; w_ = W[oc]; q_ = o2[oc]
                        for kk, vv in (('lw', w_), ('l2', w_ * q_), ('l4', w_ * q_ ** 2), ('lww', w_ ** 2), ('lw2', w_ ** 2 * q_), ('lw4', w_ ** 2 * q_ ** 2)):
                            T[kk][iw, ic] += np.bincount(b_, weights=vv, minlength=nb)
            wi = np.digitize(Lx, win) - 1; okw = (wi >= 0) & (wi < nw)
            if okw.any():
                e2 = ex[okw]; o2 = ox[okw]; w2 = wi[okw]
                zc = np.clip(z0[out][okw][:, None], zb[None, :-1], zb[None, 1:]) - zb[None, :-1]   # exit leg, path only
                lb = Lb[e2] + zc / np.maximum(-sz[out][okw], 1e-12)[:, None]
                np.add.at(T['wcnt'], w2, 1.0); np.add.at(T['wvar'], w2, o2 ** 2)
                cc = o2[:, None] * Ob[e2]
                np.add.at(T['wcov'], w2, cc); np.add.at(T['wcov2'], w2, cc ** 2); np.add.at(T['wlen'], w2, lb)
        inn = ~out; ki = k[inn]; z0i = z0[inn]; z1i = z1[inn]
        Om[ki] += -K0 * sx[inn] * (v(z1i) - v(z0i))
        # the leg's phase and length per depth bin: walk through the bins it crosses (mostly one or two)
        zlo = np.clip(np.minimum(z0i, z1i), 0.0, Dch); zhi = np.clip(np.maximum(z0i, z1i), 0.0, Dch)
        fac = -K0 * sx[inn] * np.where(z1i >= z0i, 1.0, -1.0); asz = np.maximum(np.abs(sz[inn]), 1e-12)
        b = np.minimum((zlo / dzb).astype(np.int64), nd - 1); bmax = np.minimum((zhi / dzb).astype(np.int64), nd - 1)
        idx = np.nonzero(zhi > zlo)[0]
        while len(idx):
            bb = b[idx]; za = np.maximum(zlo[idx], zb[bb]); zc = np.minimum(zhi[idx], zb[bb + 1])
            Ob[ki[idx], bb] += (fac[idx] * (v(zc) - v(za))).astype(np.float32)
            Lb[ki[idx], bb] += ((zc - za) / asz[idx]).astype(np.float32)
            b[idx] += 1; idx = idx[b[idx] <= bmax[idx]]
        L[k] += ell; z[k] = z1
        if len(wlat): X[ki] += ell[inn] * sx[inn]; Y[ki] += ell[inn] * s[ki, 1]
        alive[k] = inn & (L[k] < edges[-1]) & ((z1 <= Dch) if a.bottom == 'matched' else True)
    done += N
    print(f'{a.bottom} seed {a.seed}: {done} photons, {time.time() - t0:.0f} s', flush=True)
os.makedirs(os.path.dirname(a.out), exist_ok=True)
np.savez(a.out, profile=a.profile, nphot=a.n, edges=edges, taus=taus, zb=zb, win=win, seed=a.seed, bottom=a.bottom, cones=cones, wlat=wlat, lcone=np.array(LCONE), **T)
print('saved', a.out, flush=True)
