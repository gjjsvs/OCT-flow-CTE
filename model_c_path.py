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
n = 1 is not computed here (model A with b_<theta_c: ehf_delay, see run_model_c.py).

Narrow-angle transport in the chains (options, 1 Dec 2026; both off by default, which reproduces the runs above):
  leg_diff : the narrow events (< theta_c) also turn the direction between wide events. Each mid leg (arc length l)
             is flown in nsub sub-steps with small-angle kicks, |dtheta|^2 ~ Exp(mean D_th l / nsub) at the
             sub-step boundaries (half steps at both ends), D_th = mu_s Int_{theta < theta_c} 2 (1 - cos theta) p dOmega,
             so that the narrow part adds D_th / 2 to the transport rate (total mu_s (1 - g)). The gate still uses
             the arc length; the next wide direction and the score angle are taken from the end direction. The
             narrow Doppler term of a leg is lumped at the end vertex, (s_end - s_start)_x v(z_end), the reference
             velocity of gamma_mid, so P_n and the library keys (sxo) keep their form: only the geometry changes.
             Without this option the legs are straight and the chains have transport rate mu_s (1 - g) - D_th / 2.
  end_delay: path delay of the dressed in/out legs, sigma = (1/2) Int theta_s^2 dz with mean D_th z^2 / 4 (z = z1 or
             zn), drawn from a gamma distribution with shape 3/2 (mean and variance of the Brownian-angle delay,
             var = D_th^2 z^4 / 24); Z_g = (L + sigma_1 + sigma_n) / 2. Model A includes this delay for n = 1.

Frozen paths (for inversion): the chain geometry and the tau = 0 weights W do not depend on v(z) or tau. run(nstore=...)
records the first nstore chains (vertex depths, outgoing direction x-components, leg lengths, scores);
prune_paths keeps the scores that carry a fraction frac of the weight per Z_g bin; eval_paths evaluates G(Z_g, tau)
for any v(z) from the stored paths (deterministic and smooth in v; P is linear in v).
"""
import math
import numpy as np
from model_b import WideEvents, K0
from phasefn import _TH, _trapz

try:
    import cupy as cp
    from cupyx.scipy.special import j0 as _j0_gpu
    HAVE_CUPY = True
except Exception:                                     # pragma: no cover
    cp = None; HAVE_CUPY = False

PATH_KEYS = ('gid', 'n', 'z', 'ell', 'sxo', 'W', 'Zg')
EXTRA_KEYS = ('d',)   # lateral distance of the vertex from the chain's first vertex (X(z1, zn, d) of the score; 3 Dec 2026)
LD_KEYS = ('zdeep',)  # with leg_diff (4 Dec 2026): deepest point of the leg arriving at the vertex (its start, sub-step
                      # corners and end; z1 at the first vertex), so that a library can be cut to a matched backdrop


class WidePaths:
    def __init__(self, mus_mm, pdf_theta, vfun, thc_deg=60.0, zmed=2000.0, w0=30.0, nleg=8, gpu=True,
                 leg_diff=False, nsub=8, end_delay=False, bf_nr=4001):
        self.WE = WideEvents(mus_mm, pdf_theta, vfun, thc_deg=thc_deg, zmed=zmed, w0=w0, nleg=nleg, bf_nr=bf_nr)
        self.bf_nr = self.WE.bf_nr
        WE = self.WE
        self.xp = cp if (gpu and HAVE_CUPY) else np
        xp = self.xp
        self.mus, self.muw, self.bf0, self.ppi = WE.mus, WE.muw, WE.bf0, WE.pi
        self.thc = math.radians(thc_deg); self.cthc = math.cos(self.thc); self.zmed = zmed; self.nleg = nleg
        self.vfun = vfun
        mn = _TH <= self.thc                                          # narrow-angle diffusion (per um path)
        self.Dth = float(self.mus * 2 * math.pi * _trapz((2 * (1 - np.cos(_TH)) * WE.p * np.sin(_TH))[mn], _TH[mn]))
        self.leg_diff, self.nsub, self.end_delay = bool(leg_diff), int(nsub), bool(end_delay)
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
        self.dzv = 1.0; self.zv = np.arange(0, zmed + 1.0, 1.0); self.v_tab = xp.asarray(vfun(self.zv))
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

    def _v(self, z, vtab=None):
        return self._lin(self.v_tab if vtab is None else vtab, z, self.dzv)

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

    def lge_table(self, vfun, taus):
        """log gamma_end(z, tau) on zg_tab for the in/out leg to a wide event at depth z (= log of WE._gamma_end)."""
        WE = self.WE; zz = WE.zz; dz = zz[1] - zz[0]; vz = vfun(zz); ze = self.zg_tab; ve = vfun(ze)
        m = zz[None, :] <= ze[:, None]
        out = np.zeros((len(ze), len(taus)))
        for it, t in enumerate(taus):
            if t == 0:
                continue
            integ = (WE.bf0 - WE._b(t * (ve[:, None] - vz[None, :]))) * m
            out[:, it] = -WE.mus * integ.sum(axis=1) * dz - (ve * t) ** 2 / (2 * WE.w0 ** 2)
        return out

    def _lgm(self, za, zb, ell, sx, tau, vtab=None):
        """log gamma_mid of legs za -> zb (length ell, direction x-component sx) at lag tau; (n,) or (n, ntau)."""
        xp = self.xp
        tl = (xp.arange(self.nleg) + 0.5) / self.nleg
        zl = za[:, None] + (zb - za)[:, None] * tl[None, :]
        dv = xp.abs(self._v(zb, vtab)[:, None] - self._v(zl.ravel(), vtab).reshape(zl.shape))
        cs = xp.sqrt(xp.clip(1 - sx ** 2, 0, 1))
        if getattr(tau, 'ndim', 0) == 0:
            r = tau * dv * cs[:, None]
            return -self.mus * ell * (self.bf0 - self._b(r.ravel()).reshape(r.shape)).mean(axis=1)
        r = tau[None, None, :] * (dv * cs[:, None])[:, :, None]
        return -self.mus * ell[:, None] * (self.bf0 - self._b(r.ravel()).reshape(r.shape)).mean(axis=1)

    def _sample_dir(self, s, rng):
        """New direction at wide angle from s (n, 3), azimuth uniform, theta from the wide inverse CDF."""
        xp = self.xp; n = s.shape[0]
        u = rng.random(n); idx = (u * (len(self.inv_th) - 1)).astype(xp.int64)
        th = self.inv_th[idx]; ph = 2 * math.pi * rng.random(n)
        return self._rotate(s, th, ph)

    def _leg(self, s, x, y, z, ell, rng, track=False):
        """Flight of arc length ell from (x, y, z) in direction s. Returns end direction, end position and whether the
        flight stayed in 0 <= z <= zmed. Straight without leg_diff; with it, nsub sub-steps with narrow-angle kicks
        (|dtheta|^2 ~ Exp(mean Dth ell / nsub), azimuth uniform) between them and half steps at both ends.
        track=True also returns the largest depth along the flight (the polyline's corners and ends; no extra random
        numbers, so the flight itself is unchanged)."""
        xp = self.xp; zs = self.zmed
        if not self.leg_diff:
            zn = z + ell * s[:, 2]
            out = (s, x + ell * s[:, 0], y + ell * s[:, 1], zn, (zn >= 0) & (zn <= zs))
            return out + (xp.maximum(z, zn),) if track else out
        m = self.nsub; h = ell / m; n = len(z)
        zm = z
        x = x + 0.5 * h * s[:, 0]; y = y + 0.5 * h * s[:, 1]; z = z + 0.5 * h * s[:, 2]
        ok = (z >= 0) & (z <= zs)
        if track:
            zm = xp.maximum(zm, z)
        for i in range(m):
            th = xp.sqrt(-self.Dth * h * xp.log1p(-rng.random(n)))
            s = self._rotate(s, th, 2 * math.pi * rng.random(n))
            st = h if i < m - 1 else 0.5 * h
            x = x + st * s[:, 0]; y = y + st * s[:, 1]; z = z + st * s[:, 2]
            ok &= (z >= 0) & (z <= zs)
            if track:
                zm = xp.maximum(zm, z)
        return (s, x, y, z, ok, zm) if track else (s, x, y, z, ok)

    def _delay(self, z, rng):
        """Delay of a dressed in/out leg to depth z: gamma(3/2) with mean Dth z^2 / 4 (Exp(1) + N(0,1)^2 / 2)."""
        xp = self.xp; n = len(z)
        g = -xp.log1p(-rng.random(n)) + 0.5 * rng.standard_normal(n) ** 2
        return (self.Dth * z * z / 4) * g / 1.5

    def _rotate(self, s, th, ph):
        """Directions s (n, 3) turned by polar angle th about s, azimuth ph."""
        xp = self.xp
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

    def _host(self, a):
        return cp.asnumpy(a) if self.xp is not np else a

    # ------------------------------------------------------------------ run
    def run(self, taus, nchain=2 ** 24, batch=2 ** 16, Lmax=4100.0, dZ=10.0, nclass=3, nmax=400, seed=1,
            mix=0.5, nstore=0, log=None, checkpoints=(), zbelow=None, ngrp=8):
        """Returns dict: Zc (bin centres), H (nclass, ntau, nbin) G per unit Z_g for orders 2, 3, ..., >= nclass+1,
        Hb (nbatch, nclass, nbin) tau = 0 per batch (for errors), mean order; with nstore > 0 also 'paths' (the first
        nstore chains, rounded up to whole batches, sorted by chain and vertex) and Hs (H of those chains only).
        checkpoints: chain counts (multiples of batch) at which the running H is also returned, as H_cp (ncp, nclass,
        ntau, nbin) with n_cp, for the convergence in the number of chains (1 Dec 2026; no effect on the sampling).
        zbelow (um; 4 Dec 2026, default None = off): also return Hbelow, the part of H from scores whose path has been
        deeper than zbelow (first vertex, any later vertex, or, with leg_diff, any sub-step of a leg), and H and
        Hbelow per group of batches (Hg, Hgb: (ngrp, nclass, ntau, nbin), contiguous groups, normalised per group).
        With leg_diff and nstore > 0 the paths also hold zdeep (LD_KEYS: deepest point of each vertex's incoming leg,
        sub-steps included; no effect on the sampling), so that kernel_mus can cut a static library to the matched
        backdrop exactly (mu_2 = 0: every chain with a point below D gets weight 0).
        In a medium deeper than zbelow, H - Hbelow is the same chains' estimate of the medium cut at zbelow (matched
        backdrop), since paths that stay above zbelow carry the same weight in both; no effect on the sampling."""
        xp = self.xp
        taus = np.asarray(taus, float); nt = len(taus)
        tau_d = xp.asarray(taus)
        lge = xp.asarray(self.lge_table(self.vfun, taus))
        edges0 = -dZ / 2; nb = int(math.floor((Lmax / 2 - edges0) / dZ))
        Zc = edges0 + dZ * (np.arange(nb) + 0.5)
        H = xp.zeros((nclass, nt, nb)); Hs = xp.zeros((nclass, nt, nb))
        nbat = int(math.ceil(nchain / batch)); nsb = int(math.ceil(nstore / batch)) if nstore > 0 else 0
        ldst = self.leg_diff and nsb > 0                 # store zdeep per vertex (LD_KEYS)
        Hb = np.zeros((nbat, nclass, nb))
        rec = []; cps = set(int(c) for c in checkpoints); Hcp = []; ncp = []
        rng = cp.random.default_rng(seed) if xp is not np else np.random.default_rng(seed)
        lam = self.muw; zs = self.zmed
        ord_w = 0.0; w_sum = 0.0
        tag = zbelow is not None
        if tag:
            ngrp = max(1, min(int(ngrp), nbat))
            Hbl = xp.zeros((nclass, nt, nb)); Hg = xp.zeros((ngrp, nclass, nt, nb)); Hgb = xp.zeros((ngrp, nclass, nt, nb))
            ngc = np.zeros(ngrp)
        for ib in range(nbat):
            n = batch; store = ib < nsb
            u = rng.random(n); pick = rng.random(n) < mix
            z1 = xp.where(pick, u * zs, -xp.log1p(-u * (1 - math.exp(-lam * zs))) / lam)
            f = mix / zs + (1 - mix) * lam * xp.exp(-lam * z1) / (1 - math.exp(-lam * zs))
            s = self._sample_dir(xp.tile(xp.asarray([0.0, 0.0, 1.0]), (n, 1)), rng)
            z = z1.copy(); x = xp.zeros(n); y = xp.zeros(n); Ls = z1.copy()
            d1 = self._delay(z1, rng) if self.end_delay else xp.zeros(n)     # in-leg delay
            P = s[:, 0] * self._v(z1)
            lg = xp.zeros((n, nt))
            idx = xp.arange(n)
            w0 = 1.0 / (f * self.ppi)
            Hbat = xp.zeros((nclass, nb))
            if tag:
                zm = z1.copy(); gi = ib * ngrp // nbat; ngc[gi] += n      # deepest point so far; batch group
            if store:
                rec.append([self._host(a) for a in (idx + ib * batch, xp.ones(n, xp.int32), z1, xp.zeros(n), s[:, 0],
                                                     xp.zeros(n), xp.zeros(n), xp.zeros(n)) + ((z1,) if ldst else ())])
            for order in range(2, nmax + 1):
                ell = -xp.log1p(-rng.random(len(idx))) / lam
                if tag or (store and ldst):                 # track draws no random numbers: the flight is unchanged
                    se, xn, yn, zn, inside, zl = self._leg(s, x, y, z, ell, rng, track=True)
                else:
                    se, xn, yn, zn, inside = self._leg(s, x, y, z, ell, rng)   # se: direction at the leg's end
                    zl = None
                ok = inside & (Ls + ell + zn + d1 <= Lmax)
                if not bool(ok.any()):
                    break
                sel = xp.nonzero(ok)[0]
                idx, z1, f, w0, s, se, z, zn, xn, yn, Ls, P, lg, ell, d1 = (
                    a[sel] for a in (idx, z1, f, w0, s, se, z, zn, xn, yn, Ls, P, lg, ell, d1))
                if zl is not None:
                    zl = zl[sel]
                if tag:
                    zm = xp.maximum(zm[sel], zl)
                lg += self._lgm(z, zn, ell, s[:, 0], tau_d)                   # leg decorrelation
                x = xn; y = yn; z = zn; Ls = Ls + ell
                # score: final wide event into the up direction
                cup = -se[:, 2]
                wide = cup < self.cthc
                Wall = xp.zeros(len(idx)); Zrec = 0.5 * (Ls + z + d1)
                if bool(wide.any()):
                    k = xp.nonzero(wide)[0]
                    d = xp.sqrt(x[k] ** 2 + y[k] ** 2)
                    W = w0[k] * self._p(cup[k]) * self._X(z1[k], z[k], d)
                    Zg = Zrec[k] + (0.5 * self._delay(z[k], rng) if self.end_delay else 0.0)
                    Zrec[k] = Zg
                    bi = xp.floor((Zg - edges0) / dZ).astype(xp.int64)
                    W = xp.where(bi < nb, W, 0.0); bi = xp.minimum(bi, nb - 1)     # drop scores past the last bin
                    Wall[k] = W
                    ph = P[k] - s[k, 0] * self._v(z[k])
                    lgt = lg[k] + self._lin(lge, z1[k], 5.0) + self._lin(lge, z[k], 5.0)
                    Wt = W[:, None] * xp.exp(lgt) * xp.cos(K0 * tau_d[None, :] * ph[:, None])
                    c = min(order, nclass + 1) - 2
                    if tag:
                        below = (zm[k] > zbelow).astype(Wt.dtype)
                    for it in range(nt):
                        h = xp.bincount(bi, weights=Wt[:, it], minlength=nb)
                        H[c, it] += h
                        if store:
                            Hs[c, it] += h
                        if tag:
                            hb = xp.bincount(bi, weights=Wt[:, it] * below, minlength=nb)
                            Hbl[c, it] += hb; Hg[gi, c, it] += h; Hgb[gi, c, it] += hb
                    Hbat[c] += xp.bincount(bi, weights=W, minlength=nb)
                    ord_w += float((W * order).sum()); w_sum += float(W.sum())
                # next wide event (from the leg's end direction; the Doppler update below uses the start direction s,
                # i.e. the narrow kicks of the leg are lumped at this vertex, see the module docstring)
                sn = self._sample_dir(se, rng)
                if store:
                    rec.append([self._host(a) for a in (idx + ib * batch, xp.full(len(idx), order, xp.int32), z, ell,
                                                         sn[:, 0], Wall, Zrec, xp.sqrt(x ** 2 + y ** 2))
                                + ((zl,) if ldst else ())])
                P = P + (sn[:, 0] - s[:, 0]) * self._v(z)
                s = sn
            Hb[ib] = self._host(Hbat) / (batch * dZ)
            if (ib + 1) * batch in cps:
                Hcp.append(self._host(H) / ((ib + 1) * batch * dZ)); ncp.append((ib + 1) * batch)
            if log and (ib % 16 == 0 or ib == nbat - 1):
                log(f'batch {ib + 1}/{nbat}')
        out = dict(Zc=Zc, H=self._host(H) / (nbat * batch * dZ), Hb=Hb, taus=taus,
                   mean_order=ord_w / max(w_sum, 1e-300), wide_frac=self.wide_frac, dZ=dZ, edges0=edges0, nb=nb)
        if nsb:
            keys = PATH_KEYS + EXTRA_KEYS + (LD_KEYS if ldst else ())
            cols = [np.concatenate([r[i] for r in rec]) for i in range(len(keys))]
            o = np.lexsort((cols[1], cols[0]))
            dt = (np.int64, np.int32, np.float32, np.float32, np.float32, np.float64, np.float32, np.float32, np.float32)
            out['paths'] = {kk: cols[i][o].astype(dt[i]) for i, kk in enumerate(keys)}
            out['paths']['nchain'] = nsb * batch
            out['Hs'] = self._host(Hs) / (nsb * batch * dZ)
        if cps:
            out['H_cp'] = np.array(Hcp); out['n_cp'] = np.array(ncp, np.int64)
        if tag:
            out.update(Hbelow=self._host(Hbl) / (nbat * batch * dZ), zbelow=float(zbelow),
                       Hg=self._host(Hg) / (ngc[:, None, None, None] * dZ), Hgb=self._host(Hgb) / (ngc[:, None, None, None] * dZ),
                       ngc=ngc)
        return out

    # ------------------------------------------------------------------ frozen paths
    @staticmethod
    def prune_paths(paths, edges0, dZ, nb, frac=0.999):
        """Keep, per Z_g bin, the largest scores carrying a fraction frac of the tau = 0 weight (rescaled to the bin
        total); drop chain vertices after a chain's last kept score and chains without one."""
        W = paths['W']; bi = np.clip(np.floor((paths['Zg'] - edges0) / dZ).astype(np.int64), 0, nb - 1)
        sc = np.nonzero(W > 0)[0]
        o = sc[np.lexsort((-W[sc], bi[sc]))]                    # by bin, then descending weight
        b = bi[o]; w = W[o]
        tot = np.bincount(b, weights=w, minlength=nb)
        start = np.searchsorted(b, np.arange(nb))
        cs = np.cumsum(w); base = np.where(start > 0, cs[np.maximum(start - 1, 0)], 0.0)
        within = cs - base[b]                                    # cumulative weight within the bin
        keep_o = (within - w) < frac * tot[b]                    # include the score that crosses frac
        kept = np.bincount(b[keep_o], weights=w[keep_o], minlength=nb)
        scale = np.where(kept > 0, tot / np.maximum(kept, 1e-300), 0.0)
        keep = np.zeros(len(W), bool); keep[o[keep_o]] = True
        Wn = np.where(keep, W * scale[bi], 0.0)
        first = np.r_[True, paths['gid'][1:] != paths['gid'][:-1]]
        ch = np.cumsum(first) - 1
        last = np.zeros(ch[-1] + 1, np.int64)
        np.maximum.at(last, ch[keep], paths['n'][keep])
        ret = paths['n'] <= last[ch]
        out = {kk: paths[kk][ret] for kk in PATH_KEYS + tuple(k for k in EXTRA_KEYS + LD_KEYS if k in paths)}
        out['W'] = Wn[ret]; out['nchain'] = paths['nchain']
        return out

    def evaluator(self, paths, taus, edges0, dZ, nb, nclass=3, chunk=None):
        """PathEval for repeated evaluation of the same library (inversion); chunk: see PathEval."""
        return PathEval(self, paths, taus, edges0, dZ, nb, nclass, chunk)

    def eval_paths_chunked(self, paths, vfun, taus, edges0, dZ, nb, chunk, nclass=3):
        """As eval_paths, but block by block (whole chains, at most chunk vertices): only one block is on the device
        at a time. For one-off evaluations of libraries too large for eval_paths or a resident PathEval."""
        out = 0.0
        for a, b in zip(*(lambda c: (c[:-1], c[1:]))(chain_cuts(paths['gid'], chunk))):
            sub = {k: paths[k][a:b] for k in PATH_KEYS}; sub['nchain'] = paths['nchain']
            out = out + PathEval(self, sub, taus, edges0, dZ, nb, nclass)(vfun)
            del sub
            if self.xp is not np:
                cp.get_default_memory_pool().free_all_blocks()
        return out

    def eval_paths(self, paths, vfun, taus, edges0, dZ, nb, nclass=3):
        """G(Z_g, tau) per unit Z_g from stored paths for flow profile vfun: (nclass, ntau, nb), as run()['H']."""
        xp = self.xp
        taus = np.asarray(taus, float)
        vtab = xp.asarray(vfun(self.zv))
        lge = xp.asarray(self.lge_table(vfun, taus))
        gid = xp.asarray(paths['gid']); n = xp.asarray(paths['n'])
        z = xp.asarray(paths['z'], dtype=xp.float64); ell = xp.asarray(paths['ell'], dtype=xp.float64)
        sxo = xp.asarray(paths['sxo'], dtype=xp.float64); W = xp.asarray(paths['W'])
        first = xp.concatenate([xp.ones(1, bool), gid[1:] != gid[:-1]])
        pos = xp.arange(len(z)); st = xp.nonzero(first)[0][xp.cumsum(first) - 1]       # chain start index
        prev = xp.maximum(pos - 1, 0)
        sprev = xp.where(first, 0.0, sxo[prev])                  # x-component of the incoming direction
        v = self._v(z, vtab)
        a = (sxo - sprev) * v
        ca = xp.cumsum(a); A = ca - (ca[st] - a[st])             # segmented inclusive cumsum
        Psc = (A - a) - sprev * v                                # Doppler path variable of a score at this vertex
        sc = xp.nonzero(W > 0)[0]
        z1 = z[st]
        bi = xp.clip(xp.floor((xp.asarray(paths['Zg'], dtype=xp.float64)[sc] - edges0) / dZ).astype(xp.int64), 0, nb - 1)
        cls = xp.minimum(n[sc], nclass + 1) - 2
        key = cls * nb + bi
        za = z[prev]
        out = np.zeros((nclass, len(taus), nb))
        for it, t in enumerate(taus):
            lgm = xp.where(first, 0.0, self._lgm(za, z, ell, sprev, float(t), vtab))
            cl = xp.cumsum(lgm); Lc = cl - (cl[st] - lgm[st])
            lgt = Lc[sc] + self._lin(lge[:, it], z1[sc], 5.0) + self._lin(lge[:, it], z[sc], 5.0)
            wt = W[sc] * xp.exp(lgt) * xp.cos(K0 * t * Psc[sc])
            out[:, it, :] = self._host(xp.bincount(key, weights=wt, minlength=nclass * nb)).reshape(nclass, nb)
        return out / (paths['nchain'] * dZ)


def chain_cuts(gid, chunk):
    """Indices that split a library (vertices sorted by chain id gid) into blocks of whole chains with at most chunk
    vertices each (a chain longer than chunk forms its own block); [0, len(gid)] for chunk None."""
    gid = np.asarray(gid); nv = len(gid)
    if chunk is None or nv <= chunk:
        return [0, nv]
    starts = np.concatenate([[0], np.nonzero(gid[1:] != gid[:-1])[0] + 1])        # chain starts
    cuts = [0]
    while cuts[-1] < nv:
        if cuts[-1] + chunk >= nv:
            cuts.append(nv); break
        t = np.searchsorted(starts, cuts[-1] + chunk, side='right') - 1           # last chain start <= cut + chunk
        if starts[t] > cuts[-1]:
            cuts.append(int(starts[t]))
        else:                                                                      # one chain longer than chunk
            u = np.searchsorted(starts, cuts[-1], side='right')
            cuts.append(int(starts[u]) if u < len(starts) else nv)
    return cuts


class PathEval:
    """Frozen-path library on the device, for repeated G(Z_g, tau) evaluations with different v(z) (inversion).
    Same result as WidePaths.eval_paths; the v-independent index work is done once, and the leg velocity
    differences are computed once per call instead of once per lag.
    chunk (vertices): the library is split at chain boundaries into blocks of at most chunk vertices, evaluated one
    after another, so that the per-call work arrays (about 0.4 kB per vertex) are those of one block; the stored
    arrays are about 0.1 kB per vertex. chunk=None: one block (as before 1 Dec 2026). The result does not depend on
    chunk up to rounding."""
    def __init__(self, C, paths, taus, edges0, dZ, nb, nclass=3, chunk=None):
        self.C, self.xp = C, C.xp
        self.taus = np.asarray(taus, float); self.nb, self.nclass, self.dZ, self.nchain = nb, nclass, dZ, paths['nchain']
        cuts = chain_cuts(paths['gid'], chunk)
        self.blocks = [_PathBlock(C, {k: paths[k][a:b] for k in ('gid', 'n', 'z', 'ell', 'sxo', 'W', 'Zg')},
                                  edges0, dZ, nb, nclass) for a, b in zip(cuts[:-1], cuts[1:])]

    def __call__(self, vfun):
        C, xp = self.C, self.xp
        vtab = xp.asarray(vfun(C.zv))
        lge = xp.asarray(C.lge_table(vfun, self.taus))
        out = np.zeros((self.nclass, len(self.taus), self.nb))
        for B in self.blocks:
            B.add(vtab, lge, self.taus, out)
        return out / (self.nchain * self.dZ)


class _PathBlock:
    """Device arrays of one block of whole chains of a PathEval library."""
    def __init__(self, C, paths, edges0, dZ, nb, nclass):
        xp = C.xp; self.C, self.xp, self.nb, self.nclass = C, xp, nb, nclass
        gid = xp.asarray(paths['gid']); n = xp.asarray(paths['n'])
        self.z = xp.asarray(paths['z'], dtype=xp.float64); self.ell = xp.asarray(paths['ell'], dtype=xp.float64)
        sxo = xp.asarray(paths['sxo'], dtype=xp.float64); W = xp.asarray(paths['W'], dtype=xp.float64)
        first = xp.concatenate([xp.ones(1, bool), gid[1:] != gid[:-1]])
        pos = xp.arange(len(self.z)); self.st = xp.nonzero(first)[0][xp.cumsum(first) - 1]
        self.prev = xp.maximum(pos - 1, 0); self.first = first
        self.sxo = sxo; self.sprev = xp.where(first, 0.0, sxo[self.prev])
        self.cs = xp.sqrt(xp.clip(1 - self.sprev ** 2, 0, 1))
        sc = xp.nonzero(W > 0)[0]; self.sc = sc; self.Wsc = W[sc]
        self.z1 = self.z[self.st][sc]; self.zsc = self.z[sc]
        bi = xp.clip(xp.floor((xp.asarray(paths['Zg'], dtype=xp.float64)[sc] - edges0) / dZ).astype(xp.int64), 0, nb - 1)
        self.key = (xp.minimum(n[sc], nclass + 1) - 2) * nb + bi
        self.za = self.z[self.prev]                                             # leg start depths

    def add(self, vtab, lge, taus, out):
        C, xp = self.C, self.xp
        tl = (xp.arange(C.nleg) + 0.5) / C.nleg
        zl = (self.za[:, None] + (self.z - self.za)[:, None] * tl[None, :])    # leg sample depths (nvert, nleg)
        v = C._v(self.z, vtab)
        a = (self.sxo - self.sprev) * v
        ca = xp.cumsum(a); A = ca - (ca[self.st] - a[self.st])
        Psc = ((A - a) - self.sprev * v)[self.sc]
        dvc = xp.abs(v[:, None] - C._v(zl.ravel(), vtab).reshape(zl.shape)) * self.cs[:, None]
        del zl
        st = self.st
        for it, t in enumerate(taus):
            if t == 0:
                lgm = xp.zeros(len(self.z))
            else:
                r = t * dvc
                lgm = -C.mus * self.ell * (C.bf0 - C._b(r.ravel()).reshape(r.shape)).mean(axis=1)
                lgm = xp.where(self.first, 0.0, lgm)
            cl = xp.cumsum(lgm); Lc = cl - (cl[st] - lgm[st])
            lgt = Lc[self.sc] + C._lin(lge[:, it], self.z1, 5.0) + C._lin(lge[:, it], self.zsc, 5.0)
            wt = self.Wsc * xp.exp(lgt) * xp.cos(K0 * t * Psc)
            out[:, it, :] += C._host(xp.bincount(self.key, weights=wt, minlength=self.nclass * self.nb)).reshape(self.nclass, self.nb)
