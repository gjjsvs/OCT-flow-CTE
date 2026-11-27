"""Model C (path-integral version): wide-angle events to all orders (Claude, 27 Nov 2026).

Replaces the slab discrete-ordinates solver (model_c.py, SlabCTE, kept for reference), which failed on ray effects:
the flight factor exp(-i kappa.s_perp l) has kappa l up to ~200, so neither discrete azimuths nor a P_N expansion
(J_m(kappa s_perp l) needs m up to ~kappa l) reproduce the J0 cancellation at affordable cost.

Same physics as model B (model_b.py), but all orders n >= 2 of wide events (> theta_c), by Monte Carlo over chains
of wide events in real space. The beam overlap is exact through X(z1, zn, d) = Int kappa dkappa/(2 pi) I^1 I^n J0(kappa d)
(dressed in/out beams), as in B. Sampling (analog in the wide kernel):
  z1 ~ f(z1) (mixture of uniform on [0, zmed] and exp(-mu_w z1)); s_1 ~ p_w(s_0 -> s)/(1 - b_f(0)), s_0 = down;
  l_i ~ mu_w exp(-mu_w l); s_{i+1} ~ p_w(s_i -> s)/(1 - b_f(0)).
Intermediate vertices then carry weight 1, and the score at vertex n >= 2 (final wide event into the detection
direction, up) is, in EHF units (divided by mus p(pi)),
  W_n = p_w(s_{n-1} -> up) X(z1, zn, d_n) / (f(z1) p(pi)),
deposited at Z_g = L/2, L = z1 + Sum l_i + zn (in/out legs vertical and undelayed, as in B). G(Z_g) = Sum W / (dZ N).
Decorrelation per score (as B.G): cos(k tau P_n) gamma_end(z1) gamma_end(zn) Prod gamma_mid(leg), with
  P_n = Sum_{i=1..n} (s_{i,x} - s_{i-1,x}) v(z_i),  s_0 = down, s_n = up.
Chains die when they leave 0 <= z <= zmed (transparent top and matched bottom) or when L can no longer be <= Lmax.
n = 1 is not computed here (model A with b_<theta_c, from run_model_b.py / ehf_delay).
"""
import math
import numpy as np
from model_b import WideEvents, K0
from phasefn import _TH

try:
    import cupy as cp
    from cupyx.scipy.special import j0 as _j0_gpu
    HAVE_CUPY = True
except Exception:                                     # pragma: no cover
    cp = None; HAVE_CUPY = False


class WidePaths:
    def __init__(self, mus_mm, pdf_theta, vfun, thc_deg=60.0, zmed=2000.0, w0=30.0, nleg=8, gpu=True):
        self.WE = WideEvents(mus_mm, pdf_theta, vfun, thc_deg=thc_deg, zmed=zmed, w0=w0, nleg=nleg)
        WE = self.WE
        self.xp = cp if (gpu and HAVE_CUPY) else np
        xp = self.xp
        self.mus, self.muw, self.bf0, self.ppi = WE.mus, WE.muw, WE.bf0, WE.pi
        self.thc = math.radians(thc_deg); self.cthc = math.cos(self.thc); self.zmed = zmed; self.nleg = nleg
        self.vfun = vfun
        # p per sr on a uniform theta grid (lookup), inverse CDF of the wide part p sin(theta), theta > thc
        th = np.linspace(0, math.pi, 40001)
        p = np.interp(th, _TH, WE.p)
        self.p_th = xp.asarray(p); self.dth = th[1] - th[0]
        m = th >= self.thc
        thw = th[m]; cw = p[m] * np.sin(thw)
        cdf = np.concatenate([[0], np.cumsum(0.5 * (cw[1:] + cw[:-1]) * np.diff(thw))])
        self.wide_frac = 2 * math.pi * cdf[-1]                       # should equal 1 - b_f(0)
        u = np.linspace(0, 1, 2 ** 17)
        self.inv_th = xp.asarray(np.interp(u, cdf / cdf[-1], thw))
        # velocity table (1 um)
        zv = np.arange(0, zmed + 1.0, 1.0); self.v_tab = xp.asarray(vfun(zv)); self.dzv = 1.0
        # dressed intensity table and kappa weights
        self.I_tab = xp.asarray(WE.D.I); self.dzI = WE.D.dz
        kk = WE.D.kap; self.kap = xp.asarray(kk); self.wk = xp.asarray(np.gradient(kk) * kk / (2 * math.pi))
        # forward kernel b_f(rho)
        self.bf_tab = xp.asarray(WE.bf); self.drho = WE.drho
        self.zg_tab = np.arange(0.0, zmed + 0.1, 5.0)

    # ------------------------------------------------------------------ table lookups (device arrays)
    def _lin(self, tab, x, dx):
        xp = self.xp
        i = xp.clip(x / dx, 0, tab.shape[0] - 1.000001); i0 = i.astype(xp.int32); f = i - i0
        if tab.ndim == 1:
            return tab[i0] * (1 - f) + tab[i0 + 1] * f
        return tab[i0] * (1 - f)[:, None] + tab[i0 + 1] * f[:, None]

    def _v(self, z):
        return self._lin(self.v_tab, z, self.dzv)

    def _p(self, c):
        return self._lin(self.p_th, self.xp.arccos(self.xp.clip(c, -1, 1)), self.dth)

    def _b(self, r):
        return self._lin(self.bf_tab, self.xp.abs(r), self.drho)

    def _X(self, z1, zn, d, chunk=8192):
        xp = self.xp; out = xp.empty(len(z1))
        for i0 in range(0, len(z1), chunk):
            s = slice(i0, i0 + chunk)
            arg = self.kap[None, :] * d[s, None]
            J = _j0_gpu(arg) if xp is not np else __import__('scipy.special', fromlist=['j0']).j0(arg)
            out[s] = (self._lin(self.I_tab, z1[s], self.dzI) * self._lin(self.I_tab, zn[s], self.dzI) * J
                      * self.wk[None, :]).sum(axis=1)
        return out

    def _sample_dir(self, s, rng):
        """New direction at wide angle from s (n, 3), azimuth uniform, theta from the wide inverse CDF."""
        xp = self.xp; n = s.shape[0]
        u = rng.random(n); idx = (u * (len(self.inv_th) - 1)).astype(xp.int64)
        th = self.inv_th[idx]; ph = 2 * math.pi * rng.random(n)
        ct, st = xp.cos(th), xp.sin(th); cph, sph = xp.cos(ph), xp.sin(ph)
        ux, uy, uz = s[:, 0], s[:, 1], s[:, 2]
        den = xp.sqrt(xp.clip(1 - uz * uz, 0, None)); pole = den < 1e-6
        dens = xp.where(pole, 1.0, den)
        nx = st * (ux * uz * cph - uy * sph) / dens + ux * ct
        ny = st * (uy * uz * cph + ux * sph) / dens + uy * ct
        nz = -st * cph * den + uz * ct
        sg = xp.where(uz >= 0, 1.0, -1.0)
        nx = xp.where(pole, st * cph, nx); ny = xp.where(pole, st * sph, ny); nz = xp.where(pole, sg * ct, nz)
        out = xp.stack([nx, ny, nz], 1)
        return out / xp.linalg.norm(out, axis=1, keepdims=True)

    # ------------------------------------------------------------------ run
    def run(self, taus, nchain=2 ** 22, batch=2 ** 16, Lmax=4100.0, dZ=10.0, nclass=3, nmax=400, seed=1,
            mix=0.5, log=None):
        """Returns dict: Zc (bin centres), H (nclass, ntau, nbin) G per unit Z_g for orders 2, 3, ..., >= nclass+1,
        Hb (nbatch, nclass, nbin) tau = 0 per batch (for errors), nscore, mean order."""
        xp = self.xp; WE = self.WE
        taus = np.asarray(taus, float); nt = len(taus)
        tau_d = xp.asarray(taus)
        # gamma_end table (z, tau), log
        ge = np.stack([WE._gamma_end(self.zg_tab, t) if t > 0 else np.ones(len(self.zg_tab)) for t in taus], 1)
        lge = xp.asarray(np.log(np.maximum(ge, 1e-300)))
        edges0 = -dZ / 2; nb = int(math.floor((Lmax / 2 - edges0) / dZ))
        Zc = edges0 + dZ * (np.arange(nb) + 0.5)
        H = xp.zeros((nclass, nt, nb)); nbat = int(math.ceil(nchain / batch))
        Hb = np.zeros((nbat, nclass, nb))
        rng = cp.random.default_rng(seed) if xp is not np else np.random.default_rng(seed)
        lam = self.muw; zs = self.zmed
        tl = (xp.arange(self.nleg) + 0.5) / self.nleg
        tot_scores = 0; ord_w = 0.0; w_sum = 0.0
        for ib in range(nbat):
            n = batch
            # z1 from the mixture density f
            u = rng.random(n); pick = rng.random(n) < mix
            z1 = xp.where(pick, u * zs, -xp.log1p(-u * (1 - math.exp(-lam * zs))) / lam)
            f = mix / zs + (1 - mix) * lam * xp.exp(-lam * z1) / (1 - math.exp(-lam * zs))
            s = self._sample_dir(xp.tile(xp.asarray([0.0, 0.0, 1.0]), (n, 1)), rng)
            z = z1.copy(); x = xp.zeros(n); y = xp.zeros(n); Ls = z1.copy()
            P = s[:, 0] * self._v(z1)
            lg = xp.zeros((n, nt))
            idx = xp.arange(n)
            w0 = 1.0 / (f * self.ppi)
            Hbat = xp.zeros((nclass, nb))
            for order in range(2, nmax + 1):
                ell = -xp.log1p(-rng.random(len(idx))) / lam
                zn = z + ell * s[:, 2]
                ok = (zn >= 0) & (zn <= zs) & (Ls + ell + zn <= Lmax)
                if not bool(ok.any()):
                    break
                sel = xp.nonzero(ok)[0]
                idx, z1, f, w0, s, z, zn, x, y, Ls, P, lg, ell = (a[sel] for a in (idx, z1, f, w0, s, z, zn, x, y,
                                                                                     Ls, P, lg, ell))
                # leg decorrelation (velocity relative to the leg's end)
                zl = z[:, None] + (zn - z)[:, None] * tl[None, :]
                dv = xp.abs(self._v(zn)[:, None] - self._v(zl.ravel()).reshape(zl.shape))
                cs = xp.sqrt(xp.clip(1 - s[:, 0] ** 2, 0, 1))
                r = tau_d[None, None, :] * (dv * cs[:, None])[:, :, None]
                lg -= self.mus * ell[:, None] * (self.bf0 - self._b(r.ravel()).reshape(r.shape)).mean(axis=1)
                x = x + ell * s[:, 0]; y = y + ell * s[:, 1]; z = zn; Ls = Ls + ell
                # score: final wide event into the up direction
                cup = -s[:, 2]
                wide = cup < self.cthc
                if bool(wide.any()):
                    k = xp.nonzero(wide)[0]
                    d = xp.sqrt(x[k] ** 2 + y[k] ** 2)
                    W = w0[k] * self._p(cup[k]) * self._X(z1[k], z[k], d)
                    Zg = 0.5 * (Ls[k] + z[k])
                    bi = xp.floor((Zg - edges0) / dZ).astype(xp.int64)
                    W = xp.where(bi < nb, W, 0.0); bi = xp.minimum(bi, nb - 1)     # drop scores past the last bin
                    ph = P[k] - s[k, 0] * self._v(z[k])
                    lgt = lg[k] + self._lin(lge, z1[k], 5.0) + self._lin(lge, z[k], 5.0)
                    Wt = W[:, None] * xp.exp(lgt) * xp.cos(K0 * tau_d[None, :] * ph[:, None])
                    c = min(order, nclass + 1) - 2
                    for it in range(nt):
                        H[c, it] += xp.bincount(bi, weights=Wt[:, it], minlength=nb)
                    Hbat[c] += xp.bincount(bi, weights=W, minlength=nb)
                    tot_scores += len(k); ord_w += float((W * order).sum()); w_sum += float(W.sum())
                # next wide event
                sn = self._sample_dir(s, rng)
                P = P + (sn[:, 0] - s[:, 0]) * self._v(z)
                s = sn
            Hb[ib] = (cp.asnumpy(Hbat) if xp is not np else Hbat) / (batch * dZ)
            if log and (ib % 8 == 0 or ib == nbat - 1):
                log(f'batch {ib + 1}/{nbat}, scores {tot_scores}')
        Hn = (cp.asnumpy(H) if xp is not np else H) / (nbat * batch * dZ)
        return dict(Zc=Zc, H=Hn, Hb=Hb, taus=taus, nscore=tot_scores, mean_order=ord_w / max(w_sum, 1e-300),
                    wide_frac=self.wide_frac, one_minus_bf0=1 - self.bf0)
