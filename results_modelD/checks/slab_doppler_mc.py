"""Where does model D's rate excess in the matched slab come from? (CPU; Claude, 1 Dec 2026)

Simple Monte Carlo with the blood phase function (GK alpha 0.49, g 0.96, mu_s 35/mm) and the Poiseuille channel
(2 mm, v_max 5 mm/s along x): photons enter straight down at the axis, every event uses the full phase function, and
the bulk Doppler phase Omega = -K0 Sum_legs s_x (v(z_end) - v(z_start)) is accumulated (the end terms are left out,
as for OCT's in and out directions along z). Detection: every photon leaving through the top, at any position and
direction (broad detection, no beam, no gate estimator, no cap). g(s, tau) = <cos(Omega tau)> over photons with path
length s (bins of 200 um). Two backdrops: matched (photons lost below 2 mm) and static (semi-infinite, v = 0 below).
Model D is evaluated for the same detection (point=False: no transverse factor). If model D agrees with this MC in the
matched slab, its excess against the gated MC comes from the narrow-beam detection or the gated estimator; if not,
from the transport physics of model D in a thin shear layer.
Usage: python results_modelD/checks/slab_doppler_mc.py [--n 1000000]
"""
import os, sys, math, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
from phasefn import GK
from model_b import K0
from model_d import CorrDiff
from run_model_c import _medium
from invert_global import vprof
from ehf_core import rate

p = argparse.ArgumentParser()
p.add_argument('--n', type=int, default=1_000_000)
p.add_argument('--batch', type=int, default=250_000)
a = p.parse_args()
pf = GK.matched(0.49, 0.96); mus = 35e-3; Dch = 2000.0
pdf, med = _medium('blood', 0.49, 2000.0)
taus = np.r_[0, np.geomspace(2e-6, 2e-3, 40)]
edges = np.arange(1000.0, 12200.0, 200.0); sc = 0.5 * (edges[1:] + edges[:-1])


def rotate(s, ct, ph):
    st = np.sqrt(np.clip(1 - ct * ct, 0, None)); ux, uy, uz = s.T
    den = np.sqrt(np.clip(1 - uz * uz, 1e-12, None))
    nx = st * (ux * uz * np.cos(ph) - uy * np.sin(ph)) / den + ux * ct
    ny = st * (uy * uz * np.cos(ph) + ux * np.sin(ph)) / den + uy * ct
    nz = -st * np.cos(ph) * den + uz * ct
    o = np.stack([nx, ny, nz], 1); return o / np.linalg.norm(o, axis=1, keepdims=True)


v = lambda z: vprof(z)
for bottom in ('matched', 'static'):
    rs = np.random.RandomState(21 if bottom == 'matched' else 22)
    acc = np.zeros((len(sc), len(taus))); cnt = np.zeros(len(sc)); m2 = np.zeros(len(sc)); m4 = np.zeros(len(sc))
    for b0 in range(0, a.n, a.batch):
        N = min(a.batch, a.n - b0)
        s = np.tile([math.sin(1e-3), 0.0, math.cos(1e-3)], (N, 1)); z = np.zeros(N); L = np.zeros(N)
        Om = np.zeros(N); alive = np.ones(N, bool)
        # first flight from the surface (straight in, no Doppler: s_x = 0)
        ell = -np.log1p(-rs.random_sample(N)) / mus; z += ell * s[:, 2]; L += ell
        alive &= (z <= Dch) if bottom == 'matched' else alive
        while alive.any():
            k = np.nonzero(alive)[0]
            s[k] = rotate(s[k], pf.sample_ct(rs, len(k), np), 2 * math.pi * rs.random_sample(len(k)))
            ell = -np.log1p(-rs.random_sample(len(k))) / mus
            z0 = z[k]; z1 = z0 + ell * s[k, 2]
            out_top = z1 < 0
            # leg to the next event, or to the surface (exit leg: end term, not counted)
            Om[k] = np.where(out_top, Om[k], Om[k] - K0 * s[k, 0] * (v(z1) - v(z0)))
            ltot = np.where(out_top, z0 / np.maximum(-s[k, 2], 1e-12), ell)
            L[k] += ltot; z[k] = z1
            ex = k[out_top]
            if len(ex):
                bi = np.digitize(L[ex], edges) - 1; ok = (bi >= 0) & (bi < len(sc))
                np.add.at(cnt, bi[ok], 1.0)
                np.add.at(acc, bi[ok], np.cos(Om[ex][ok, None] * taus[None, :]))
                np.add.at(m2, bi[ok], Om[ex][ok] ** 2); np.add.at(m4, bi[ok], Om[ex][ok] ** 4)
            alive[k] = ~out_top & (L[k] < edges[-1]) & ((z1 <= Dch) if bottom == 'matched' else True)
        print(f'{bottom}: batch {b0 // a.batch + 1} done', flush=True)
    gmc = acc / np.maximum(cnt[:, None], 1)
    rmc = rate(gmc, taus)
    M = CorrDiff(med.mus, pdf, v, bottom=bottom)
    Rd = M.R(taus, point=False)
    gd = np.stack([np.interp(sc, M.s, Rd[it]) for it in range(len(taus))], 1); gd = gd / gd[:, :1]
    rd = rate(gd, taus)
    w2 = m2 / np.maximum(cnt, 1); kurt = m4 / np.maximum(cnt, 1) / np.maximum(w2, 1e-300) ** 2
    t1 = taus[1]; w2d = 2 * (1 - gd[:, 1]) / t1 ** 2                  # model D <Omega^2> from the small-tau slope
    print(f'{bottom}: path length (mm) / photons / rate MC (1/ms) / rate model D / ratio D / MC / <Omega^2> D / MC / kurtosis MC (Gaussian 3)')
    for sv in (3000, 4000, 5000, 6000, 8000, 10000, 12000):
        i = np.argmin(abs(sc - sv))
        if i < len(sc):
            print(f'   {sc[i] / 1e3:5.1f}  {int(cnt[i]):7d}  {rmc[i] / 1e3:6.2f}  {rd[i] / 1e3:6.2f}  {rd[i] / rmc[i]:.3f}  '
                  f'{w2d[i] / w2[i]:.3f}  {kurt[i]:.2f}', flush=True)
