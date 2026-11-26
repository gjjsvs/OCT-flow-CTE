"""Fast 3D paraxial EHF with an arbitrary phase function (Claude, 24 Nov 2026).

b(rho) = 2D Fourier (Hankel) transform of the small-angle phase function (ehf_phasefn.phat_table) is fitted by a sum
of Gaussians, b(rho) ~ Sum_m a_m exp(-rho^2/s_m^2). Each term separates in x and y, so the layer sum stays a matrix
product as in ehf_core._curve3d, with inner dimension (layers x terms). Plane velocity v(Z) (layering fix).

EHFfast(mus, g, dz, nz, kernel=(rho, b)).curves(js, v_layers, v_planes, taus) -> |g|(tau) for planes js.
kernel=None gives the Gaussian-Born screens exp(-rho^2/rho0^2) (identical to ehf_core.EHF geom='3d').
"""
import math
import numpy as np
from ehf_core import NIDX, LAM0

K0 = 2 * math.pi * NIDX / LAM0


def fit_mixture(rho, b, M=20, smin=0.05, smax=40.0, lam=1e-6):
    """Ridge least-squares Gaussian mixture for b(rho) on rho < 60 um; returns (a, s, max abs error)."""
    s = np.geomspace(smin, smax, M)
    sel = rho < 60
    A = np.exp(-(rho[sel, None] / s[None, :]) ** 2)
    a = np.linalg.solve(A.T @ A + lam * np.eye(M), A.T @ b[sel])
    return a, s, float(np.max(np.abs(A @ a - b[sel])))


def sgrid(centre, fine, extent, dt=1 / 6):
    a = fine / dt
    n = int(math.ceil(math.asinh(extent / a) / dt))
    t = np.arange(-n, n + 1) * dt
    return centre + a * np.sinh(t), a * np.cosh(t) * dt


class EHFfast:
    def __init__(self, mus, g, dz, nz, w0=30.0, zf=1000.0, kernel=None, M=20, nfine=10, nsig=8):
        self.k = K0
        self.rho0 = 2 / (K0 * math.sqrt(2 * (1 - g)))
        self.mus = mus * 1e-3; self.dz = dz; self.nz = nz
        self.zc = (np.arange(nz) + 0.5) * dz
        self.Zb = (np.arange(nz) + 1) * dz
        zR = math.pi * w0 ** 2 * NIDX / LAM0
        c = -1 / (zf + 1j * zR)
        self.gam, self.kap = K0 * c.imag, K0 * c.real
        if kernel is None:
            self.a, self.s, self.kerr = np.array([1.0]), np.array([self.rho0]), 0.0
        else:
            self.a, self.s, self.kerr = fit_mixture(*kernel, M=M)
        self.nfine, self.nsig = nfine, nsig
        # width scale of b for the grid: rho where b falls to 1/e of b(0)
        r = np.linspace(0, 50, 5001); bb = (np.exp(-(r[:, None] / self.s) ** 2) @ self.a)
        self.bw = float(r[np.argmax(bb < bb[0] / math.e)]) if kernel is not None else self.rho0

    def curve(self, j, v, vplane, taus):
        k, gam = self.k, self.gam
        Z = self.Zb[j]; L = j + 1
        zl = self.zc[:L][:, None, None]                    # (L,1,1)
        vl = np.asarray(v[:L], float)[:, None, None]
        a = self.a[None, :, None]; s2 = (self.s ** 2)[None, :, None]
        s = self.kap + k / Z
        sig = 1 / math.sqrt((gam ** 2 + s ** 2) / (4 * gam))
        tw = self.bw * min(1.0, math.sqrt(3 / max(self.mus * Z, 1e-12)))
        fine = min(sig, tw) / self.nfine
        md = self.mus * self.dz
        pref = (k / (2 * math.pi * Z)) ** 2
        yy, wy = sgrid(0.0, fine, self.nsig * sig)
        envy = -gam * yy ** 2 / 4 - (s * yy) ** 2 / (4 * gam)
        ry = yy[None, None, :] * (1 - zl / Z)               # (L,1,ny)
        by = np.exp(-ry ** 2 / s2).reshape(L * len(self.a), -1)   # (L*M, ny)
        out = np.zeros(len(taus))
        for it, tau in enumerate(taus):
            xd = -vplane * tau; u = k * xd / Z
            off = abs(s * u / (gam ** 2 + s ** 2) - xd)
            if off > self.nsig * sig:
                continue
            xx, wx = sgrid(xd, fine, off + self.nsig * sig)
            envx = -gam * xx ** 2 / 4 - (s * xx - u) ** 2 / (4 * gam)
            rx = xx[None, None, :] * (1 - zl / Z) + (xd * zl / Z + vl * tau)   # (L,1,nx)
            bx = (a * np.exp(-rx ** 2 / s2)).reshape(L * len(self.a), -1)      # (L*M, nx)
            E = L - bx.T @ by
            W = np.exp(envx[:, None] + envy[None, :] - md * E)
            out[it] = float((W * W[::-1, ::-1] * (wx[:, None] * wy[None, :])).sum()) * pref
        return out

    def g1(self, js, v, vplanes, taus):
        """|g(tau)| (normalised to tau = 0) for planes js; v = velocity of every layer, vplanes per plane."""
        G = np.array([self.curve(j, v, vp, taus) for j, vp in zip(js, vplanes)])
        return np.abs(G) / G[:, :1], G[:, 0]
