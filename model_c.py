"""Model C: wide-angle correlation transport to all orders (Claude, 26 Nov 2026).

Hybrid (delta-M-like) solution of the correlation transfer equation with a path-length gate. The phase function is
split at theta_c: the forward part p_f dresses every flight paraxially (as model B), the wide part p_r (> theta_c) is
transported explicitly on a slab grid. Orders n = number of wide events (n = 1 is model A, n = 2, 3 model B's
explicit terms); this solver gives every order n >= 2 by a Neumann series and is used for n >= 4.

Variables: transverse Fourier kappa (vector: magnitude grid x psi in {0, 90 deg}, averaged), depth cells z_i,
directions (mu Gauss-Legendre x phi uniform), path-length Fourier omega (gate). Per order:
  emission density   E_1(z, s) = mus p_r(s.z) I^_in(kappa, z) gamma_in(z, tau) e^{-i omega z} e^{i tau k s_x v(z)}
  flight             L(z, s')  = Int dl E(z - l mu', s') e^{-(mu_w + i omega + i kappa.s'_perp) l} Dress(l; tau)
  next event         E_{n+1}(z, s) = mus e^{i tau k s_x v} Int ds' p_r(s.s') e^{-i tau k s'_x v} L(z, s')
  detection          G^(n+1) = Int dz Int ds' L_n(z, s') mus p_r(-s'_z) e^{-i tau k s'_x v} I^_det(kappa, z) gamma_out
                     e^{-i omega z},  over kappa: Int d^2kappa / (2 pi)^2;  EHF units: / (mus p(pi)).
Dress = exp(-mus Int_flight dl [b_f(0) - b_f(tau |v(z_end) - v(z_l)| sqrt(1 - s_x^2))]) depends on the flight's end
point; it is interpolated linearly between endpoint-velocity nodes v_q, each of which separates into a stable one-sided
recursion along z.  Gate: G(Z_g) = 2 G_L(L = 2 Z_g) (cf. model B), L resolution dL.
"""
import math
import numpy as np
from numpy.polynomial.legendre import leggauss
from model_b import WideEvents, K0


class SlabCTE:
    def __init__(self, mus_mm, pdf, vfun, thc_deg=60.0, zmed=2000.0, dz=20.0, nmu=24, nphi=32, nkap=16,
                 kmin=1e-4, kmax=0.2, dL=40.0, Lper=12000.0, nv=9, w0=30.0, eta_per=3.0):
        self.WE = WideEvents(mus_mm, pdf, vfun, thc_deg=thc_deg, zmed=zmed, w0=w0)
        WE = self.WE
        self.mus, self.muw, self.thc = WE.mus, WE.muw, math.radians(thc_deg)
        self.vfun = vfun; self.dz = dz
        self.z = (np.arange(int(round(zmed / dz))) + 0.5) * dz; self.vz = vfun(self.z)
        x, w = leggauss(nmu); self.mu, self.wmu = x, w
        self.phi = 2 * math.pi * np.arange(nphi) / nphi; self.nphi = nphi
        st = np.sqrt(1 - self.mu ** 2)
        self.sx = st[:, None] * np.cos(self.phi)[None, :]; self.sy = st[:, None] * np.sin(self.phi)[None, :]
        self.wd = (w[:, None] * (2 * math.pi / nphi)) * np.ones((1, nphi))          # direction weights
        # wide kernel in phi modes, renormalised per outgoing mu to the exact wide fraction (1 - b_f(0))
        dphi = self.phi
        cosT = self.mu[:, None, None] * self.mu[None, :, None] + st[:, None, None] * st[None, :, None] * np.cos(dphi)[None, None, :]
        pr = WE._pth(cosT) * (np.arccos(np.clip(cosT, -1, 1)) > self.thc)
        frac = 1 - WE.bf0
        tot = (pr * self.wmu[None, :, None]).sum(axis=(1, 2)) * (2 * math.pi / nphi)
        pr *= (frac / tot)[:, None, None]
        self.Pm = np.fft.fft(pr, axis=2).real                                        # (mu, mu', m), symmetric in phi
        self.pr_up = WE._pth(-self.mu[:, None] * np.ones((1, nphi))) * (np.arccos(np.clip(-self.mu, -1, 1)) > self.thc)[:, None]
        self.pr_down = WE._pth(self.mu[:, None] * np.ones((1, nphi))) * (np.arccos(np.clip(self.mu, -1, 1)) > self.thc)[:, None]
        # kappa: sinh-spaced magnitudes, weights for Int kappa dkappa / (2 pi); psi in {0, 90 deg}
        t = np.linspace(0, math.asinh(kmax / kmin), nkap); kap = kmin * np.sinh(t)
        wk = np.gradient(kap) * kap / (2 * math.pi)
        self.kap, self.wk = kap, wk
        Iz = np.array([np.interp(self.z, WE.D.z, WE.D.I[:, i]) for i in range(len(WE.D.kap))]).T   # (z, kD)
        self.Ik = np.array([[np.interp(k, WE.D.kap, Iz[iz]) for k in kap] for iz in range(len(self.z))])  # (z, kap)
        # path-length Fourier grid (real signal: rfft)
        self.nL = int(round(Lper / dL)); self.dL = dL
        self.om = 2 * math.pi * np.fft.rfftfreq(self.nL, d=dL)
        self.eta = eta_per / Lper                                                     # damping against path-length aliasing
        self.omc = self.om - 1j * self.eta
        self.nv = nv; self.w0 = w0

    # ---------------------------------------------------------------- per-tau precomputation
    def _dress_nodes(self, tau):
        """For endpoint-velocity nodes v_q: cumulative dressing integral C_q(z, direction) = Int_0^z [b0 - b(...)] dz'
        (per unit depth; divided by |mu| later) and interpolation weights lam(z_i, q)."""
        WE = self.WE
        vq = np.linspace(0, max(self.vz.max(), 1e-9), self.nv)
        cs = np.sqrt(np.clip(1 - self.sx ** 2, 0, 1))                                # (mu, phi)
        C = WE.bf0 - WE._b(tau * np.abs(vq[:, None, None, None] - self.vz[None, :, None, None]) * cs[None, None])
        # (q, z, mu, phi): dressing rate per unit path / mus for a flight ending at velocity v_q
        x = np.interp(self.vz, vq, np.arange(self.nv)); q0 = np.clip(np.floor(x).astype(int), 0, self.nv - 2)
        fq = x - q0
        lam = np.zeros((len(self.z), self.nv)); lam[np.arange(len(self.z)), q0] = 1 - fq; lam[np.arange(len(self.z)), q0 + 1] = fq
        return C, lam

    def _flight(self, E, C, lam, kx, ky, om):
        """L(z, s) from emission E (b, z, mu, phi) with batch b over (kappa, omega); kx, ky, om (b,)."""
        nz = len(self.z); dz = self.dz
        L = np.zeros_like(E)
        for sel, order in ((self.mu > 0, range(nz)), (self.mu < 0, range(nz - 1, -1, -1))):
            amu = np.abs(self.mu[sel])[None, :, None]                                    # (1, mh, 1)
            a0 = self.muw + 1j * om[:, None, None] + 1j * (kx[:, None, None] * self.sx[sel][None] + ky[:, None, None] * self.sy[sel][None])
            fq = C[:, :, sel]                                                             # (q, z, mh, phi): dressing rate per depth
            Es = E[:, :, sel]                                                             # (b, z, mh, phi)
            ell = dz / amu                                                                # path through one cell
            I = np.zeros((self.nv,) + Es.shape[:1] + Es.shape[2:], complex)               # edge radiance (q, b, mh, phi)
            for i in order:
                x = (a0[None] + self.mus * fq[:, i][:, None]) * ell[None]                 # (q, b, mh, phi)
                T = np.exp(-x)
                small = np.abs(x) < 1e-4
                xs = np.where(small, 1.0, x)
                ph1 = np.where(small, 1 - x / 2, -np.expm1(-xs) / xs)
                ph2 = np.where(small, 0.5 - x / 6, (xs - 1 + np.exp(-xs)) / xs ** 2)
                src = (Es[:, i] * ell)[None]
                Lq = I * ph1 + src * ph2                                                  # cell-average radiance
                L[:, i][:, sel] = np.tensordot(lam[i], Lq, axes=(0, 0))
                I = I * T + src * ph1
        return L

    def _scatter(self, L, tau):
        ph = np.exp(1j * tau * K0 * self.sx[None] * self.vz[:, None, None])           # (z, mu, phi)
        X = L * np.conj(ph)[None] * self.wd[None, None]
        Xm = np.fft.fft(X, axis=-1)
        Ym = np.einsum('abm,nzbm->nzam', self.Pm, Xm)
        return self.mus * np.fft.ifft(Ym, axis=-1) * ph[None]

    def solve(self, tau, nmax=12, kchunk=4):
        """Order-resolved G^(n)(L-Fourier) for n = 1..nmax, summed over kappa; returns (nmax, n_omega) complex.
        Row 0 = single wide event (exact backscatter into the detection mode), row n-1 = n wide events."""
        WE = self.WE
        C, lam = self._dress_nodes(tau)
        gin = WE._gamma_end(self.z, tau); gout = gin
        ph = np.exp(1j * tau * K0 * self.sx[None] * self.vz[:, None, None])            # Doppler at an event
        out = np.zeros((nmax, len(self.om)), complex)
        # n = 1: Int dz mus p(pi) I_in I_det gamma_in gamma_out exp(-2 i omega z), Int d^2kappa/(2 pi)^2 (radial)
        e2 = np.exp(-2j * self.omc[:, None] * self.z[None, :])
        w1 = (self.Ik ** 2 * self.wk[None, :]).sum(axis=1) * gin * gout * self.dz        # (z,)
        out[0] = self.mus * WE.pi * (e2 * w1[None, :]).sum(axis=1)
        kv = [(k, ik, psi) for ik, k in enumerate(self.kap) for psi in (0.0, math.pi / 2)]
        for c0 in range(0, len(kv), kchunk):
            ch = kv[c0:c0 + kchunk]
            kx = np.repeat([k * math.cos(ps) for k, _, ps in ch], len(self.om))
            ky = np.repeat([k * math.sin(ps) for k, _, ps in ch], len(self.om))
            om = np.tile(self.omc, len(ch))
            ik = np.repeat([i for _, i, _ in ch], len(self.om))
            Ik = self.Ik[:, ik].T                                                         # (b, z)
            wk = self.wk[ik] / 2                                                          # psi average
            ez = np.exp(-1j * om[:, None] * self.z[None, :])                              # in/out legs' path
            E = (self.mus * self.pr_down[None, None] * (Ik * gin[None, :] * ez)[:, :, None, None] * ph[None])
            for n in range(2, nmax + 1):
                Lf = self._flight(E, C, lam, kx, ky, om)
                det = (Lf * self.wd[None, None] * self.mus * self.pr_up[None, None] * np.conj(ph)[None]).sum(axis=(2, 3))
                gn = (det * Ik * gout[None, :] * ez).sum(axis=1) * self.dz * wk
                out[n - 1] += gn.reshape(len(ch), len(self.om)).sum(axis=0)
                if n < nmax:
                    E = self._scatter(Lf, tau)
        return out / (self.mus * WE.pi)

    def gate(self, Gom, Zg):
        """G(Z_g) = 2 G_L(2 Z_g): inverse real FFT over the path-length grid, linear interpolation."""
        Lg = np.arange(self.nL) * self.dL
        win = np.exp(-0.5 * (self.om * self.dL) ** 2)                                     # band limit: sd dL in path
        GL = np.fft.irfft(Gom * win, n=self.nL, axis=-1) / self.dL * np.exp(self.eta * Lg)  # undo the damping
        return 2 * np.array([np.interp(2 * Zg, Lg, g) for g in np.atleast_2d(GL)])
