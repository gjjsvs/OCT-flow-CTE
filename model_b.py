"""Model B: expansion in the number of wide-angle events (Claude, 26 Nov 2026).

Phase function split at theta_c (60 deg): p = p_f (theta < theta_c, paraxial dressing of every leg) + p_w (explicit
wide events). G = Sum_{n=1..3} G^(n); n = 1 is model A (ehf_delay) with the forward kernel b_<theta_c.

Legs between wide events are treated in the radiance (Wigner) picture:
  dressed intensity  I^(kappa, z) = I^_free(kappa, z) exp(-mus Int_0^z [1 - b_f(kappa (z - z')/k)] dz')   (small-angle
  transport; b_f(0) = fraction of scattering below theta_c, so the kappa = 0 part decays with mu_w = mus (1 - b_f(0))),
  I^_free(kappa, z) = exp(-kappa^2 w(z)^2 / 8) (Gaussian beam, unit power). The detection weight is the same function
  (reciprocity). Each leg decorrelates through the forward kicks (segment identity: a kick at l carries the phase
  -k tau dtheta_x [v(z_end) - v(z_l)]):  gamma_leg = exp(-mus Int dl [b_f(0) - b_f(tau |v_end - v(z_l)| sqrt(1 - s_x^2))]),
  the in/out legs also by the beam transit factor exp(-(v tau)^2 / (2 w0^2)) at the wide event. The wide events add the
  Doppler phase tau q.v: k tau s_1x (v(z_1) - v(z_2)) for n = 2.
Normalisation: the n = 1 incoherent product mus p(pi) Int I_in I_det d^2rho, divided by the EHF value C(Z, 0), must be a
depth-independent constant K; G^(n>1) are scaled by 1/K so that they are in EHF units.
"""
import math
import numpy as np
from scipy.special import j0
from ehf_core import NIDX, LAM0
from phasefn import _TH, _trapz

K0 = 2 * math.pi * NIDX / LAM0


def kernel_cut(pdf_theta, thc_deg, rmax=200.0, nr=4001):
    """b_c(rho) = Int_0^thc p sin th J0(k sin th rho) dth / Int_0^pi p sin th dth (cf. ehf_phasefn.phat_table)."""
    th = _TH; w = pdf_theta * np.sin(th); tot = _trapz(w, th)
    f = th <= math.radians(thc_deg)
    rho = np.linspace(0, rmax, nr); out = np.empty(nr)
    for i0 in range(0, nr, 400):
        r = rho[i0:i0 + 400, None]
        out[i0:i0 + 400] = _trapz(w[f][None, :] * j0(K0 * np.sin(th[f])[None, :] * r), th[f], axis=1)
    return rho, out / tot


class Dressed:
    """Dressed beam intensity in kappa space on a z grid: I^(kappa, z), unit power."""
    def __init__(self, mus_mm, rho, b, zmax, dz=5.0, w0=30.0, zf=1000.0, nk=900, kmax=None, kfine=2e-5):
        self.mus = mus_mm * 1e-3; self.rho, self.b = rho, b
        self.z = np.arange(0.0, zmax + dz / 2, dz); self.dz = dz
        zR = math.pi * w0 ** 2 * NIDX / LAM0
        self.wz = w0 * np.sqrt(1 + ((self.z - zf) / zR) ** 2)
        km = kmax or 12.0 / w0                                            # sinh grid: spacing kfine near 0
        self.kap = kfine * np.sinh(np.linspace(0, math.asinh(km / kfine), nk))
        self.w0 = w0
        self.I = np.empty((len(self.z), nk))
        for iz, z in enumerate(self.z):
            zp = self.z[: iz + 1]
            arg = self.kap[:, None] * (z - zp[None, :]) / K0
            bb = np.interp(arg, rho, b, right=0.0)
            integ = 1 - bb
            S = (integ.sum(axis=1) - 0.5 * (integ[:, 0] + integ[:, -1])) * dz if iz > 0 else np.zeros(nk)
            self.I[iz] = np.exp(-self.kap ** 2 * self.wz[iz] ** 2 / 8 - self.mus * S)

    def at(self, z):
        return np.array([np.interp(z, self.z, self.I[:, i]) for i in range(len(self.kap))]).T

    def overlap(self, z1, z2, d):
        """X = Int d^2rho I(rho, z1) I(rho + d, z2) = Int kappa dkappa/(2 pi) I^1 I^2 J0(kappa d)."""
        I1 = self.at(np.atleast_1d(z1)); I2 = self.at(np.atleast_1d(z2))
        kk = self.kap
        return _trapz(kk[None, :] * I1 * I2 * j0(kk[None, :] * np.atleast_1d(d)[:, None]), kk, axis=1) / (2 * math.pi)


def p_per_sr(pdf_theta):
    """Phase function per steradian on phasefn._TH, normalised to Int p dOmega = 1."""
    return pdf_theta / (2 * math.pi * _trapz(pdf_theta * np.sin(_TH), _TH))


class WideEvents:
    """G^(n) (n = 2, 3) of model B in EHF units (divided by mus p(pi), cf. Dressed: EHF C(Z,0) = Int I^2 d^2rho).

    mus_mm, pdf on _TH, flow profile vfun(z) (um/s), medium (scatterers) in 0 <= z <= zmed. Dressed legs with b_<thc.
    """
    def __init__(self, mus_mm, pdf_theta, vfun, thc_deg=60.0, zmed=2000.0, dzI=5.0, w0=30.0, nleg=8, bf_nr=4001):
        # bf_nr: points of the b_f(rho) table on 0-200 um (4 Dec 2026). The default 4001 (0.05 um) gives the dressed
        # beam a sign-indefinite numerical floor of ~3e-7 of its peak far off axis; 40001 (0.005 um) lowers it to
        # ~3e-9 (results_modelC/x_floor/SUMMARY_x_floor.md). Off by default: the default reproduces earlier runs.
        self.mus = mus_mm * 1e-3; self.thc = math.radians(thc_deg); self.zmed = zmed; self.w0 = w0
        self.p = p_per_sr(pdf_theta); self.pi = float(self.p[-1]); self.bf_nr = int(bf_nr)
        self.rho, self.bf = kernel_cut(pdf_theta, thc_deg, nr=self.bf_nr)
        self.bf0 = float(self.bf[0]); self.muw = self.mus * (1 - self.bf0)
        self.drho = self.rho[1] - self.rho[0]
        self.D = Dressed(mus_mm, self.rho, self.bf, zmed, dz=dzI, w0=w0)
        self.vfun = vfun; self.nleg = nleg
        zz = self.D.z; self.zz = zz
        self.vz = vfun(zz)

    # fast table lookups
    def _b(self, r):
        i = np.minimum(np.abs(r) / self.drho, len(self.rho) - 1.000001); i0 = i.astype(int); f = i - i0
        return self.bf[i0] * (1 - f) + self.bf[np.minimum(i0 + 1, len(self.rho) - 1)] * f

    def _pth(self, c):
        th = np.arccos(np.clip(c, -1, 1))
        return np.interp(th, _TH, self.p)

    def _I(self, z):
        dz = self.D.dz; i = np.clip(z / dz, 0, len(self.D.z) - 1.000001); i0 = i.astype(int); f = (i - i0)[:, None]
        return self.D.I[i0] * (1 - f) + self.D.I[i0 + 1] * f

    def _X(self, z1, zn, d, chunk=4096):
        kk = self.D.kap; out = np.empty(len(z1))
        wk = np.gradient(kk) * kk / (2 * math.pi)
        for i0 in range(0, len(z1), chunk):
            s = slice(i0, i0 + chunk)
            out[s] = (self._I(z1[s]) * self._I(zn[s]) * j0(kk[None, :] * d[s, None]) * wk[None, :]).sum(axis=1)
        return out

    def _gamma_end(self, ze, tau):
        """In/out leg to a wide event at depth ze: transit x forward-kick decorrelation."""
        zz = self.zz; dz = zz[1] - zz[0]
        ve = self.vfun(ze)
        out = np.empty(len(ze))
        for i0 in range(0, len(ze), 2048):
            s = slice(i0, i0 + 2048)
            m = zz[None, :] <= ze[s, None]
            integ = (self.bf0 - self._b(tau * (ve[s, None] - self.vz[None, :]))) * m
            out[s] = np.exp(-self.mus * integ.sum(axis=1) * dz - (ve[s] * tau) ** 2 / (2 * self.w0 ** 2))
        return out

    def _gamma_mid(self, za, zb, ell, sx, tau):
        """Oblique leg from depth za to zb (length ell, direction x-component sx)."""
        t = (np.arange(self.nleg) + 0.5) / self.nleg
        zl = za[:, None] + (zb - za)[:, None] * t[None, :]
        r = tau * np.abs(self.vfun(zb)[:, None] - self.vfun(zl)) * np.sqrt(np.clip(1 - sx ** 2, 0, 1))[:, None]
        return np.exp(-self.mus * ell * (self.bf0 - self._b(r)).mean(axis=1))

    def sample(self, n, Zg, npts=2 ** 14, seed=0):
        """QMC sample of the path variables for n wide events at gate depth Zg: returns dict with weights (tau = 0,
        EHF units), depths z_i, directions s_i, lengths."""
        from scipy.stats import qmc
        dim = 3 if n == 2 else 6
        U = qmc.Sobol(dim, scramble=True, seed=seed).random(npts)
        z1 = U[:, 0] * Zg; jac = Zg * np.ones(npts)
        if n == 2:
            c1 = -0.5 + U[:, 1]; ph1 = 2 * math.pi * U[:, 2]; jac *= 2 * math.pi * 1.0
            s1 = np.stack([np.sqrt(1 - c1 ** 2) * np.cos(ph1), np.sqrt(1 - c1 ** 2) * np.sin(ph1), c1], 1)
            l1 = 2 * (Zg - z1) / (1 + c1)
            z2 = z1 + l1 * c1
            w = self._pth(c1) * self._pth(-c1) * 2 / (1 + c1) * np.exp(-self.muw * l1)
            ok = (z2 >= 0) & (z2 <= self.zmed)
            d = l1 * np.sqrt(1 - c1 ** 2)
            S = [s1]; Ls = [l1]; zs = [z1, z2]
            pw = self.mus ** 2
        else:
            c1 = -1 + 1.5 * U[:, 1]; ph1 = 2 * math.pi * U[:, 2]
            c2 = -0.5 + 1.5 * U[:, 3]; ph2 = 2 * math.pi * U[:, 4]
            jac *= (2 * math.pi * 1.5) ** 2
            s1 = np.stack([np.sqrt(1 - c1 ** 2) * np.cos(ph1), np.sqrt(1 - c1 ** 2) * np.sin(ph1), c1], 1)
            s2 = np.stack([np.sqrt(1 - c2 ** 2) * np.cos(ph2), np.sqrt(1 - c2 ** 2) * np.sin(ph2), c2], 1)
            c12 = (s1 * s2).sum(1)
            l1max = 2 * (Zg - z1) / (1 + c1)
            l1 = U[:, 5] * l1max; jac *= l1max
            l2 = (2 * (Zg - z1) - l1 * (1 + c1)) / (1 + c2)
            z2 = z1 + l1 * c1; z3 = z2 + l2 * c2
            w = self._pth(c1) * self._pth(c12) * self._pth(-c2) * 2 / (1 + c2) * np.exp(-self.muw * (l1 + l2))
            ok = (c12 < math.cos(self.thc)) & (l2 >= 0) & (z2 >= 0) & (z2 <= self.zmed) & (z3 >= 0) & (z3 <= self.zmed)
            dv = l1[:, None] * s1 + l2[:, None] * s2
            d = np.sqrt(dv[:, 0] ** 2 + dv[:, 1] ** 2)
            S = [s1, s2]; Ls = [l1, l2]; zs = [z1, z2, z3]
            pw = self.mus ** 3
        w = np.where(ok, w * jac / npts, 0.0)
        keep = w > 0
        sel = {kk: vv[keep] for kk, vv in dict(z1=zs[0], zn=zs[-1], d=d).items()}
        X = self._X(sel['z1'], sel['zn'], sel['d'])
        W = w[keep] * X * pw / (self.mus * self.pi)
        return dict(W=W, zs=[z[keep] for z in zs], S=[s[keep] for s in S], L=[l[keep] for l in Ls])

    def G(self, n, Zg, taus, npts=2 ** 14, seed=0, frac=0.999):
        sm = self.sample(n, Zg, npts, seed)
        W = sm['W']
        if W.sum() <= 0:
            return np.zeros(len(taus)), sm
        o = np.argsort(W)[::-1]; cs = np.cumsum(W[o]) / W.sum()
        kp = o[: int(np.searchsorted(cs, frac)) + 1]                       # points carrying frac of the weight
        Wk = W[kp] * (W.sum() / W[kp].sum())
        zs = [z[kp] for z in sm['zs']]; S = [s[kp] for s in sm['S']]; L = [l[kp] for l in sm['L']]
        k = K0
        out = np.empty(len(taus))
        sx = [s[:, 0] for s in S]
        for it, tau in enumerate(taus):
            if tau == 0:
                out[it] = Wk.sum(); continue
            ph = k * tau * (sx[0] * self.vfun(zs[0]))
            for i in range(1, len(S)):
                ph += k * tau * (sx[i] - sx[i - 1]) * self.vfun(zs[i])
            ph -= k * tau * sx[-1] * self.vfun(zs[-1])
            g = self._gamma_end(zs[0], tau) * self._gamma_end(zs[-1], tau)
            for i in range(len(S)):
                g *= self._gamma_mid(zs[i], zs[i + 1], L[i], sx[i], tau)
            out[it] = (Wk * g * np.cos(ph)).sum()
        return out, sm
