"""Continuous-path phase-space Monte Carlo (stage B) for the OCT field correlation of a moving backscattering
plane in transverse shear flow, 3D, independent in/out photon populations (same estimator as mc_core.py):

    G_j(tau) = Int d^2x A_in(x; tau) A_det(x; tau),   A = < sum over plane crossings of  w exp(-i tau psi) >
    psi      = k s_x v(Z_j) - sum_events dk_x v(z_e),   dk = k (s' - s)

Scattering events form a Poisson process along the path (rate mus per unit path length) at their actual
positions, each moving with the local velocity v(z_e) of the parabolic profile; the backscattering plane at
Z_j moves with v(Z_j).

kin='parax' : paraxial rays, z always increasing, Poisson events per unit depth, transverse kick dK ~ N(0, 2/rho0^2)
              per axis (no rotation). Continuum limit of the stage-A screen model; weight 1 per crossing.
kin='exact' : 3D rays with unit direction s, exponential free paths, rotation at fixed |k| by polar angle theta
              with momentum transfer q = 2k sin(theta/2) drawn from p(q) ~ q exp(-q^2 rho0^2/4) (q < 2k): the exact
              scalar Born phase function of a medium with Gaussian index correlation exp(-r^2/rho0^2), i.e. the same
              medium as the screens (g identical). Light may travel upward; every crossing of a plane counts, with
              fluence weight 1/|s_z| (capped at 1/szmin). Photons leaving through z < 0 or z > zstop are dropped.
              pf: any phase function from phasefn.py (default GaussBorn of the same medium; stage C: HG, GK, Mie).
              mua: optional absorption, crossing weight exp(-mua * path length) (default 0, as before).
"""
import math
import numpy as np
from typing import Any
from mc_core import sinh_edges, LAM0, NIDX
from phasefn import GaussBorn


def _scatter_add(xp, H, idx, val):
    if xp is np:
        np.add.at(H, idx, val)
        return
    try:
        import cupyx
        cupyx.scatter_add(H, idx, val)
    except (ImportError, AttributeError):
        xp.add.at(H, idx, val)


class MCT:
    def __init__(self, mus, g, Zp, Dch=2000.0, vmax=5e3, w0=30.0, zf=1000.0, zstop=None, kin='exact', xp=np,
                 bin_a=10.0, bin_dt=0.1, xmax=6000.0, szmin=0.02, maxiter=20000, pf=None, mua=0.0):
        assert kin in ('parax', 'exact')
        self.xp, self.kin = xp, kin
        self.k = 2 * math.pi * NIDX / LAM0
        self.rho0 = 2 / (self.k * math.sqrt(2 * (1 - g)))
        self.sq = math.sqrt(2) / self.rho0                  # std per axis of the momentum transfer (1/um)
        self.mus, self.g = mus * 1e-3, g
        self.Zp = np.asarray(Zp, float)
        self.Dch, self.vmax, self.w0, self.zf = Dch, vmax, w0, zf
        self.zstop = float(zstop if zstop else self.Zp.max())
        self.edges = sinh_edges(bin_a, bin_dt, xmax)
        self.nb1 = len(self.edges) - 1
        w = np.diff(self.edges)
        self.area = (w[:, None] * w[None, :]).ravel()
        self.nb = self.nb1 ** 2
        self.E = xp.asarray(self.edges)
        self.xmax, self.szmin, self.maxiter = xmax, szmin, maxiter
        self.pf = pf if pf is not None else GaussBorn(self.k, self.rho0)
        self.mua = mua * 1e-3

    def v(self, z):
        xp = self.xp
        u = 2 * z / self.Dch - 1
        return xp.where((z > 0) & (z < self.Dch), self.vmax * (1 - u * u), 0.0)

    def _bin(self, x, y):
        xp = self.xp
        ix = xp.searchsorted(self.E, x) - 1; iy = xp.searchsorted(self.E, y) - 1
        ok = (ix >= 0) & (ix < self.nb1) & (iy >= 0) & (iy < self.nb1)
        return xp.where(ok, ix * self.nb1 + iy, 0), ok

    def _launch(self, rs, B):
        """Gaussian beam, waist w0 at z = zf: Wigner function sampled at the waist, rays traced back to z = 0."""
        xp, k = self.xp, self.k
        X = rs.standard_normal((2, B)) * (self.w0 / 2)
        K = rs.standard_normal((2, B)) * (1 / self.w0)
        if self.kin == 'parax':
            return X - K / k * self.zf, K
        st = K / k
        sz = xp.sqrt(1 - (st ** 2).sum(axis=0))
        s = xp.concatenate([st, sz[None]], axis=0)
        r = xp.concatenate([X - st * (self.zf / sz), xp.zeros((1, B))], axis=0)
        return r, s

    def _rotate(self, rs, s):
        """New directions: polar angle from the phase function self.pf, uniform azimuth (exact, any angle)."""
        xp, k = self.xp, self.k
        B = s.shape[1]
        ct = self.pf.sample_ct(rs, B, xp); st = xp.sqrt(xp.clip(1 - ct * ct, 0, None))
        ph = 2 * math.pi * rs.random_sample(B)
        a = xp.where(xp.abs(s[0]) < 0.9, 1.0, 0.0)          # helper axis: x unless s is close to x
        ax = xp.stack([a, 1 - a, xp.zeros_like(a)])
        e1 = xp.cross(s.T, ax.T).T
        e1 /= xp.sqrt((e1 ** 2).sum(axis=0))
        e2 = xp.cross(s.T, e1.T).T
        sn = ct * s + st * (xp.cos(ph) * e1 + xp.sin(ph) * e2)
        return sn / xp.sqrt((sn ** 2).sum(axis=0))

    def run(self, taus, nphot, batch, seed=1, chunk_elems=1 << 23, verbose=True) -> dict[str, Any]:
        xp, k = self.xp, self.k
        Zp = xp.asarray(self.Zp); vp = self.v(Zp); P = len(self.Zp)
        T = len(taus); TA = xp.asarray(np.asarray(taus, float))
        Hre = xp.zeros((2, P * T * self.nb)); Him = xp.zeros((2, P * T * self.nb))
        th2 = xp.zeros((2, P)); wsum = xp.zeros((2, P))
        stats = dict(events=0.0, top=0.0, bottom=0.0, side=0.0, capped=0.0, lost=0.0)
        rs = [xp.random.RandomState(seed * 1000 + 23), xp.random.RandomState(seed * 1000 + 59)]
        tidx = xp.arange(T)
        done = 0
        while done < nphot:
            B = min(batch, nphot - done)
            for p in (0, 1):
                r = rs[p]
                if self.kin == 'parax':
                    X, K = self._launch(r, B); z = xp.zeros(B)
                else:
                    R, s = self._launch(r, B)
                S = xp.zeros(B); Lp = xp.zeros(B)
                it = 0
                while True:
                    n_alive = (z.shape[0] if self.kin == 'parax' else R.shape[1])
                    if n_alive == 0 or it >= self.maxiter:
                        stats['capped'] += n_alive if p == 0 else 0; break
                    it += 1
                    ell = (-xp.log(1 - r.random_sample(n_alive)) / self.mus) if self.mus > 0 else xp.full(n_alive, 1e12)
                    if self.kin == 'parax':
                        z0 = z; z1 = z + ell; dzp = xp.ones(n_alive)
                    else:
                        z0 = R[2]; z1 = R[2] + s[2] * ell; dzp = s[2]
                    zl = xp.minimum(z0, z1); zh = xp.minimum(xp.maximum(z0, z1), self.zstop)
                    lo = xp.searchsorted(Zp, zl, side='right'); hi = xp.searchsorted(Zp, zh, side='right')
                    nc = xp.maximum(hi - lo, 0)
                    tot = int(nc.sum())
                    if tot > 0:
                        cs = xp.cumsum(nc)
                        step = max(1, chunk_elems // T)
                        for c0 in range(0, tot, step):
                            ci = xp.arange(c0, min(tot, c0 + step))
                            ph_i = xp.searchsorted(cs, ci, side='right')          # photon of each crossing
                            slot = lo[ph_i] + (ci - (cs[ph_i] - nc[ph_i]))
                            Zc = Zp[slot]
                            if self.kin == 'parax':
                                t_ = (Zc - z0[ph_i])
                                xc = X[0, ph_i] + K[0, ph_i] / k * t_; yc = X[1, ph_i] + K[1, ph_i] / k * t_
                                wc = xp.ones(len(ci)) if self.mua <= 0 else xp.exp(-self.mua * Zc)
                                sx = K[0, ph_i] / k; s2 = (K[:, ph_i] ** 2).sum(axis=0) / k ** 2
                            else:
                                szc = s[2, ph_i]; t_ = (Zc - z0[ph_i]) / szc
                                xc = R[0, ph_i] + s[0, ph_i] * t_; yc = R[1, ph_i] + s[1, ph_i] * t_
                                wc = 1 / xp.maximum(xp.abs(szc), self.szmin); sx = s[0, ph_i]
                                if self.mua > 0:
                                    wc = wc * xp.exp(-self.mua * (Lp[ph_i] + t_))
                                s2 = s[0, ph_i] ** 2 + s[1, ph_i] ** 2
                            psi = k * sx * vp[slot] - S[ph_i]
                            b, ok = self._bin(xc, yc)
                            wc = wc * ok
                            if p == 0:
                                stats['lost'] += float(len(ci) - int(ok.sum()))
                            _scatter_add(xp, th2[p], slot, wc * s2); _scatter_add(xp, wsum[p], slot, wc)
                            ph = -psi[:, None] * TA[None, :]
                            flat = ((slot[:, None] * T + tidx[None, :]) * self.nb + b[:, None]).ravel()
                            _scatter_add(xp, Hre[p], flat, (wc[:, None] * xp.cos(ph)).ravel())
                            _scatter_add(xp, Him[p], flat, (wc[:, None] * xp.sin(ph)).ravel())
                    # move, terminate, scatter
                    if self.kin == 'parax':
                        X = X + K / k * ell; z = z1
                        alive = z < self.zstop
                        X, K, z, S = X[:, alive], K[:, alive], z[alive], S[alive]
                        if p == 0: stats['bottom'] += float(n_alive - int(alive.sum()))
                        if z.shape[0] == 0: continue
                        dK = r.standard_normal(K.shape) * self.sq
                        S = S + dK[0] * self.v(z); K = K + dK
                        if p == 0: stats['events'] += float(z.shape[0])
                    else:
                        R = R + s * ell
                        top = R[2] < 0; bot = R[2] > self.zstop
                        side = (xp.abs(R[0]) > self.xmax) | (xp.abs(R[1]) > self.xmax)
                        alive = ~(top | bot | side)
                        if p == 0:
                            stats['top'] += float(top.sum()); stats['bottom'] += float((bot & ~top).sum())
                            stats['side'] += float((side & ~top & ~bot).sum())
                        Lp = Lp + ell
                        R, s, S, Lp = R[:, alive], s[:, alive], S[alive], Lp[alive]
                        if R.shape[1] == 0: continue
                        sn = self._rotate(r, s)
                        S = S + k * (sn[0] - s[0]) * self.v(R[2]); s = sn
                        if p == 0: stats['events'] += float(R.shape[1])
            done += B
            if verbose:
                print(f'  {done}/{nphot} photons', flush=True)
        Are = Hre.reshape(2, P, T, self.nb) / nphot; Aim = Him.reshape(2, P, T, self.nb) / nphot
        area = xp.asarray(self.area)
        A0 = Are[0] + 1j * Aim[0]; A1 = Are[1] + 1j * Aim[1]
        G = (A0 * A1 / area).sum(axis=-1)
        rms = xp.sqrt(th2.sum(axis=0) / xp.maximum(wsum.sum(axis=0), 1e-300))
        get = (lambda u: u.get()) if hasattr(G, 'get') else (lambda u: u)
        G = np.asarray(get(G))
        st = {kk: vv / nphot for kk, vv in stats.items()}
        return dict(G=G, P0=np.real(G[:, 0]), Z=self.Zp, taus=np.asarray(taus), rms_angle=np.asarray(get(rms)),
                    lost=st['lost'], events_per_photon=st['events'], frac_top=st['top'], frac_bottom=st['bottom'],
                    frac_side=st['side'], frac_capped=st['capped'])
