"""Forced detection for model C: a lower-variance estimator of the same model (Claude, 1 Dec 2026; asked by Gijs).

Why. The chain noise of model C is extremely heavy-tailed (results_modelC/chain_noise/SUMMARY_chain_noise.md): the
score W_n = w0 p(cup) X(z1, zn, d) of the analog chains (model_c_path.WidePaths) is dominated by the rare chains whose
last vertex lands, by chance, inside the narrow overlap X of the dressed in and out beams (rms radius 30-90 um when
both ends are shallower than 300 um).

What. At every vertex k (k = 1 for the first wide event) the score of the next vertex is replaced by its expectation
over the next leg, estimated by sampling the next vertex r' directly where X is large:
    E_k = Int d^3r' w0 [mu_w exp(-mu_w l) q(s_k -> s) / l^2] p(s . up) X(z1, z', |rho'|),
l = |r' - r_k|, s = (r' - r_k) / l, q = p / (1 - b_f(0)) on wide turns (the analog leg density in position space),
rho' the lateral offset of r' from the first vertex (the line x = y = 0 of the chain frame; X depends only on it).
r' is drawn as z' from a piecewise-constant proposal along the line (the integrand at rho' = 0, mixed with a uniform
part so that it is positive everywhere) and rho' from the exact radial profile of X(z1, z', .) (tabulated by Hankel
transform of I^(kappa, z1) I^(kappa, z') on a 25 um grid of node pairs, azimuth uniform). The weight is the exact
integrand over the proposal density, so the estimator is unbiased; the tables only shape the proposal. Next vertices
closer than R_ex to r_k (where 1 / l^2 would make the weight unbounded) keep the analog score: the analog chain's own
next vertex is scored as before if its leg is shorter than R_ex. Both parts together cover the next-vertex space once.
Decorrelation of a forced score: the chain's leg factors up to r_k, the forced leg r_k -> r', the end factors at z1 and
z', Doppler phase P_k + (s_x - s_in,x) v(z_k) - s_x v(z'); Z_g = (L_k + l + z') / 2. Straight legs, no end delay
(the defaults of model C).

The chains are the same as WidePaths.run with the same seed and batch (the forced sampling uses its own random
stream), and run() here returns both the analog H (identical to WidePaths.run) and the forced Hf, so the two
estimators can be compared on the same chains. Frozen-path libraries are not supported yet (nstore).
Usage: F = ForcedPaths(mus_mm, pdf, vfun, thc_deg=20, zmed=2000, gpu=False); out = F.run(taus, nchain, batch, Lmax=..)
"""
import math
import numpy as np
from scipy.special import j0
from model_c_path import WidePaths, cp
from model_b import K0


class ForcedPaths(WidePaths):
    def __init__(self, *args, R_ex=50.0, ng=64, umix=0.2, nforce=1, dzt=25.0, nrho=600, rmax=None, **kw):
        super().__init__(*args, **kw)
        assert not self.leg_diff and not self.end_delay, 'forced detection: straight legs, no end delay'
        self.R_ex, self.ng, self.umix, self.nforce = float(R_ex), int(ng), float(umix), int(nforce)
        self._tables(dzt, nrho, rmax or 3.0 * self.zmed)

    # ------------------------------------------------------------------ radial profile tables of X
    def _tables(self, dzt, nrho, rmax):
        xp = self.xp; D = self.WE.D; kk = D.kap
        wk = np.gradient(kk) * kk / (2 * math.pi)
        zt = np.arange(0.0, self.zmed + dzt / 2, dzt); nzt = len(zt)
        It = np.array([D.I[min(int(round(z / D.dz)), len(D.z) - 1)] for z in zt])          # (nzt, nk)
        u = np.linspace(0, 1, nrho); rho = rmax * u ** 2
        J = j0(np.outer(rho, kk))                                                          # (nrho, nk)
        X = np.empty((nzt * nzt, nrho))
        for i in range(nzt):                                                               # pairs (i, j)
            X[i * nzt:(i + 1) * nzt] = ((It[i][None, :] * It) * wk[None, :]) @ J.T
        # cut each profile where its integral reaches the exact total I1(0) In(0): beyond, the kappa quadrature leaves
        # only an oscillating residue (weighted by 2 pi rho it would dominate the proposal of the narrow shallow pairs)
        nexp = (It[:, None, 0] * It[None, :, 0]).ravel()
        dens = 2 * math.pi * rho[None, :] * X
        cum = np.concatenate([np.zeros((len(X), 1)), np.cumsum(0.5 * (dens[:, 1:] + dens[:, :-1]) * np.diff(rho)[None, :],
                                                                axis=1)], axis=1)
        reach = cum >= (1 - 1e-3) * nexp[:, None]
        jcut = np.where(reach.any(axis=1), reach.argmax(axis=1), nrho - 1)
        X = np.where(np.arange(nrho)[None, :] <= jcut[:, None], np.clip(X, 0.0, None), 0.0)
        dens = 2 * math.pi * rho[None, :] * X
        cdf = np.concatenate([np.zeros((len(X), 1)), np.cumsum(0.5 * (dens[:, 1:] + dens[:, :-1]) * np.diff(rho)[None, :],
                                                                axis=1)], axis=1)
        norm = cdf[:, -1].copy()
        self.tab_norm_check = norm / nexp                                                  # should be ~1
        self.rcut = rho[jcut]
        cdf = cdf / norm[:, None]
        cdf = cdf + 1e-12 * np.arange(nrho)[None, :]                                       # strictly increasing
        cdf = cdf / cdf[:, -1:]
        self.zt, self.dzt, self.nzt, self.rho_t, self.nrho = zt, dzt, nzt, xp.asarray(rho), nrho
        self.Xt = xp.asarray(X / norm[:, None])                                            # per-area density
        self.cdf_flat = xp.asarray((cdf + np.arange(len(cdf))[:, None]).ravel())           # globally monotone

    def _sample_rho(self, ip, u):
        """rho' ~ 2 pi rho Xt[ip] (node pair ip), and the per-area density at the sample."""
        xp = self.xp; nr = self.nrho
        j = xp.searchsorted(self.cdf_flat, ip + u, side='right') - 1
        j = xp.clip(j, ip * nr, ip * nr + nr - 2)
        c0, c1 = self.cdf_flat[j], self.cdf_flat[j + 1]
        f = xp.clip((ip + u - c0) / xp.maximum(c1 - c0, 1e-300), 0, 1)
        jr = j - ip * nr
        r0, r1 = self.rho_t[jr], self.rho_t[jr + 1]
        rho = r0 + f * (r1 - r0)
        Xf = self.Xt.ravel()
        g = Xf[j] * (1 - f) + Xf[j + 1] * f
        return rho, g

    # ------------------------------------------------------------------ forced scores from vertices (r_k, s_in)
    def _forced(self, rngf, z1, w0, xk, yk, zk, sin, Ls, lgk, Pk, tau_d, lge, Lmax):
        """One forced sample per vertex (repeated nforce times by the caller). Returns weight W (tau = 0), Z_g, the
        tau-dependent factor exp(lgt) cos(K0 tau ph) (n, ntau)."""
        xp = self.xp; n = len(zk); zs = self.zmed; ng = self.ng; R = self.R_ex
        lam = self.muw
        # proposal along the line x = y = 0: integrand at rho' = 0 on ng cell centres
        zc = (xp.arange(ng) + 0.5) * (zs / ng)
        dx = -xk[:, None]; dy = -yk[:, None]; dz = zc[None, :] - zk[:, None]
        ll = xp.sqrt(dx ** 2 + dy ** 2 + dz ** 2)
        ct = (sin[:, 0:1] * dx + sin[:, 1:2] * dy + sin[:, 2:3] * dz) / xp.maximum(ll, 1e-9)
        cu = -dz / xp.maximum(ll, 1e-9)
        h = (lam * xp.exp(-lam * ll) * self._p(ct.ravel()).reshape(ct.shape) / self.wide_frac / xp.maximum(ll, 1e-9) ** 2
             * self._p(cu.ravel()).reshape(cu.shape) * xp.exp(-lam * (z1[:, None] + zc[None, :])))
        h = h * (ll >= R) * (ct < self.cthc) * (cu < self.cthc) * ((Ls[:, None] + ll + zc[None, :]) <= Lmax)
        hs = h.sum(axis=1)
        cell = zs / ng
        pw = xp.where(hs[:, None] > 0, h / xp.maximum(hs[:, None], 1e-300), 1.0 / ng)
        pmix = (1 - self.umix) * pw + self.umix / ng                                       # cell probabilities
        cdf = xp.cumsum(pmix, axis=1); cdf = cdf / cdf[:, -1:]
        u = rngf.random(n)
        ic = xp.minimum((cdf < u[:, None]).sum(axis=1), ng - 1)
        zp = (ic + rngf.random(n)) * cell
        gz = pmix[xp.arange(n), ic] / cell
        # lateral offset from the exact radial profile of X at the nearest node pair
        i1 = xp.clip(xp.rint(z1 / self.dzt).astype(xp.int64), 0, self.nzt - 1)
        i2 = xp.clip(xp.rint(zp / self.dzt).astype(xp.int64), 0, self.nzt - 1)
        rho, grho = self._sample_rho(i1 * self.nzt + i2, rngf.random(n))
        # defensive part: with probability eps a uniform disc of radius Rd, so the proposal is positive everywhere
        eps, Rd = 0.05, 2.0 * zs
        disc = rngf.random(n) < eps
        rho = xp.where(disc, Rd * xp.sqrt(rngf.random(n)), rho)
        Xp = self.Xt.reshape(self.nzt * self.nzt, self.nrho)
        jr = xp.clip(xp.searchsorted(self.rho_t, rho) - 1, 0, self.nrho - 2)
        fr = xp.clip((rho - self.rho_t[jr]) / (self.rho_t[jr + 1] - self.rho_t[jr]), 0, 1)
        ipr = i1 * self.nzt + i2
        gtab = Xp[ipr, jr] * (1 - fr) + Xp[ipr, jr + 1] * fr                              # table density at rho
        grho = (1 - eps) * gtab + eps * (rho < Rd) / (math.pi * Rd ** 2)
        ph_ = 2 * math.pi * rngf.random(n)
        xr = rho * xp.cos(ph_); yr = rho * xp.sin(ph_)
        dx = xr - xk; dy = yr - yk; dz = zp - zk
        l = xp.sqrt(dx ** 2 + dy ** 2 + dz ** 2); lsafe = xp.maximum(l, 1e-9)
        s = xp.stack([dx / lsafe, dy / lsafe, dz / lsafe], 1)
        ct = (sin * s).sum(axis=1); cu = -s[:, 2]
        ok = (l >= R) & (ct < self.cthc) & (cu < self.cthc) & ((Ls + l + zp) <= Lmax) & (grho > 0)
        X = self._X(z1, zp, rho)
        W = (w0 * lam * xp.exp(-lam * l) * self._p(ct) / self.wide_frac / lsafe ** 2 * self._p(cu) * X
             / (gz * xp.maximum(grho, 1e-300)))
        W = xp.where(ok, W, 0.0)
        Zg = 0.5 * (Ls + l + zp)
        lgt = lgk + self._lgm(zk, zp, l, s[:, 0], tau_d) + self._lin(lge, z1, 5.0) + self._lin(lge, zp, 5.0)
        ph = Pk + (s[:, 0] - sin[:, 0]) * self._v(zk) - s[:, 0] * self._v(zp)
        fac = xp.exp(lgt) * xp.cos(K0 * tau_d[None, :] * ph[:, None])
        self._last = dict(rk=xp.sqrt(xk ** 2 + yk ** 2), zk=zk, zp=zp, rho=rho, l=l, z1=z1, disc=disc)
        return W, Zg, fac

    # ------------------------------------------------------------------ run: analog H and forced Hf on the same chains
    def run(self, taus, nchain=2 ** 20, batch=2 ** 14, Lmax=4100.0, dZ=10.0, nclass=3, nmax=400, seed=1, mix=0.5,
            log=None, fseed=None, record=False):
        xp = self.xp
        taus = np.asarray(taus, float); nt = len(taus); tau_d = xp.asarray(taus)
        lge = xp.asarray(self.lge_table(self.vfun, taus))
        edges0 = -dZ / 2; nb = int(math.floor((Lmax / 2 - edges0) / dZ))
        Zc = edges0 + dZ * (np.arange(nb) + 0.5)
        H = xp.zeros((nclass, nt, nb)); Hf = xp.zeros((nclass, nt, nb))
        nbat = int(math.ceil(nchain / batch))
        Hb = np.zeros((nbat, nclass, nb)); Hbf = np.zeros((nbat, nclass, nb))
        rng = cp.random.default_rng(seed) if xp is not np else np.random.default_rng(seed)
        fs = seed + 7919 if fseed is None else fseed
        rngf = cp.random.default_rng(fs) if xp is not np else np.random.default_rng(fs)
        lam = self.muw; zs = self.zmed; R = self.R_ex
        down = xp.asarray([0.0, 0.0, 1.0])
        recs = []                                     # diagnostics: (kind, batch, Zg, W, r_k, z_k, z', rho', l, z1)
        def keep(kind, ib, W, Zg, g):
            if record:
                m = W != 0
                cols = [W[m], Zg[m]] + [g[k][m] for k in ('rk', 'zk', 'zp', 'rho', 'l', 'z1')]
                recs.append(np.column_stack([np.full(int(m.sum()), kind), np.full(int(m.sum()), ib)] + [self._host(c) for c in cols]))

        def deposit(Ht, Hbt, W, Zg, fac, order):
            bi = xp.floor((Zg - edges0) / dZ).astype(xp.int64)
            W = xp.where((bi < nb) & (bi >= 0), W, 0.0); bi = xp.clip(bi, 0, nb - 1)
            c = min(order, nclass + 1) - 2
            Wt = W[:, None] * fac
            for it in range(nt):
                Ht[c, it] += xp.bincount(bi, weights=Wt[:, it], minlength=nb)
            Hbt[c] += xp.bincount(bi, weights=W, minlength=nb)

        for ib in range(nbat):
            n = batch
            u = rng.random(n); pick = rng.random(n) < mix
            z1 = xp.where(pick, u * zs, -xp.log1p(-u * (1 - math.exp(-lam * zs))) / lam)
            f = mix / zs + (1 - mix) * lam * xp.exp(-lam * z1) / (1 - math.exp(-lam * zs))
            w0 = 1.0 / (f * self.ppi)
            Hbat = xp.zeros((nclass, nb)); Hbatf = xp.zeros((nclass, nb))
            # forced scores of vertex 2 from the first vertex (incoming direction down, nothing accumulated yet)
            for _ in range(self.nforce):
                Wf, Zgf, fac = self._forced(rngf, z1, w0, xp.zeros(n), xp.zeros(n), z1, xp.tile(down, (n, 1)), z1.copy(),
                                            xp.zeros((n, nt)), xp.zeros(n), tau_d, lge, Lmax)
                deposit(Hf, Hbatf, Wf / self.nforce, Zgf, fac, 2); keep(1, ib, Wf / self.nforce, Zgf, self._last)
            s = self._sample_dir(xp.tile(down, (n, 1)), rng)
            z = z1.copy(); x = xp.zeros(n); y = xp.zeros(n); Ls = z1.copy()
            P = s[:, 0] * self._v(z1)
            lg = xp.zeros((n, nt))
            for order in range(2, nmax + 1):
                ell = -xp.log1p(-rng.random(len(z1))) / lam
                se, xn, yn, zn, inside = self._leg(s, x, y, z, ell, rng)
                ok = inside & (Ls + ell + zn <= Lmax)
                if not bool(ok.any()):
                    break
                sel = xp.nonzero(ok)[0]
                z1, f, w0, s, se, z, zn, xn, yn, Ls, P, lg, ell = (
                    a[sel] for a in (z1, f, w0, s, se, z, zn, xn, yn, Ls, P, lg, ell))
                lg += self._lgm(z, zn, ell, s[:, 0], tau_d)
                x = xn; y = yn; z = zn; Ls = Ls + ell
                cup = -se[:, 2]
                wide = cup < self.cthc
                if bool(wide.any()):
                    k = xp.nonzero(wide)[0]
                    d = xp.sqrt(x[k] ** 2 + y[k] ** 2)
                    W = w0[k] * self._p(cup[k]) * self._X(z1[k], z[k], d)
                    ph = P[k] - s[k, 0] * self._v(z[k])
                    lgt = lg[k] + self._lin(lge, z1[k], 5.0) + self._lin(lge, z[k], 5.0)
                    fac = xp.exp(lgt) * xp.cos(K0 * tau_d[None, :] * ph[:, None])
                    Zg = 0.5 * (Ls[k] + z[k])
                    deposit(H, Hbat, W, Zg, fac, order)                                   # analog, as WidePaths.run
                    deposit(Hf, Hbatf, xp.where(ell[k] < R, W, 0.0), Zg, fac, order)      # forced: analog part l < R
                    if record:
                        rk = xp.sqrt(x[k] ** 2 + y[k] ** 2)
                        keep(0, ib, xp.where(ell[k] < R, W, 0.0), Zg, dict(rk=rk, zk=z[k], zp=z[k], rho=rk, l=ell[k], z1=z1[k]))
                        keep(2, ib, W, Zg, dict(rk=rk, zk=z[k], zp=z[k], rho=rk, l=ell[k], z1=z1[k]))
                # forced scores of vertex order + 1 from this vertex (incoming direction se, before the next turn)
                if order + 1 <= nmax:
                    for _ in range(self.nforce):
                        Wf, Zgf, fac = self._forced(rngf, z1, w0, x, y, z, se, Ls, lg, P, tau_d, lge, Lmax)
                        deposit(Hf, Hbatf, Wf / self.nforce, Zgf, fac, order + 1); keep(1, ib, Wf / self.nforce, Zgf, self._last)
                sn = self._sample_dir(se, rng)
                P = P + (sn[:, 0] - s[:, 0]) * self._v(z)
                s = sn
            Hb[ib] = self._host(Hbat) / (batch * dZ); Hbf[ib] = self._host(Hbatf) / (batch * dZ)
            if log and (ib % 8 == 0 or ib == nbat - 1):
                log(f'batch {ib + 1}/{nbat}')
        return dict(Zc=Zc, H=self._host(H) / (nbat * batch * dZ), Hf=self._host(Hf) / (nbat * batch * dZ), Hb=Hb, Hbf=Hbf,
                    taus=taus, dZ=dZ, edges0=edges0, nb=nb, R_ex=R, nforce=self.nforce,
                    recs=np.concatenate(recs) if recs else np.zeros((0, 10)))
