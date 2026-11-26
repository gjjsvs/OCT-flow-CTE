"""Shared EHF (Markov second-moment) model: OCT field correlation of a backscattering plane in transverse
shear flow behind moving Gaussian phase screens (paraxial; exact for the split-step geometry with
independent in/out screens). Used by compare_focus.py, invert_peel.py and mc_stage*.py.

vplane (optional, curve()): velocity of the backscattering plane. Default v[j] = v(Z - dz/2), the velocity of the
  last layer, which underestimates shallow rates (first order in dz; stage B). vplane = v(Z) removes that error.

geom='2d' (default): one transverse coordinate x, as in splitstep_gpu.py (formula below).
geom='3d': two transverse coordinates (x, y), isotropic screens exp(-|rho|^2/rho0^2), flow along x.
  xi -> (xi_x, xi_y), rho_l,y = xi_y (1 - z_l/Z), D = 1 - exp(-|rho_l|^2/rho0^2), prefactor (k/2piZ)^2.
  Integrated on sinh-mapped grids; the layer sum is a matrix product Sum_l bx[l,ix] by[l,iy].
  Checked against the phase-space Monte Carlo (mc_core.py): rate within 0.5%, power within about 1%.

  C(tau) = (k/2piZ) Int dxi W(xi) W(2 xd - xi),   xd = -v_j tau
  W(xi)  = exp[-gam xi^2/4 - (s xi - u)^2/(4 gam)] exp{-mus dz Sum_l D(rho_l)},  s = kap + k/Z, u = k xd/Z
  rho_l  = xi (1 - z_l/Z) + xd z_l/Z + v_l tau,   z_l = (l+1/2) dz, Z = (j+1) dz
  D = 1 - exp(-rho^2/rho0^2)  ('full')   or   rho^2/rho0^2  ('quad')
"""
import math
import numpy as np
from typing import Any

LAM0, NIDX = 1.31, 1.326
MMAX = 60000


def get_xp(cpu=False):
    if cpu:
        return np
    try:
        import cupy as cp
        cp.zeros(4).sum()
        return cp
    except Exception as e:
        print('CuPy unavailable, using NumPy:', e)
        return np


def meta(z) -> dict[str, Any]:
    """Run parameters from a splitstep_gpu.py npz (with defaults for older files)."""
    fl = z.files
    g = lambda key, d: (z[key].item() if hasattr(z[key], 'item') else z[key]) if key in fl else d
    N = int(g('N', 8192)); Lx = float(g('Lx', 4096.0))
    zc = z['zc']
    return dict(mus=float(z['mus']), g=float(z['g']), nk=int(z['nk']), nreal=int(z['nreal']), N=N, Lx=Lx,
                dx=float(g('dx', Lx / N)), prop=str(g('prop', 'parax')), focus=str(g('focus', 'virtual')),
                dz=float(g('dz', zc[1] - zc[0])), w0=float(g('w0', 30.0)), zf=float(g('zf', 1000.0)),
                Dch=float(g('Dch', 2000.0)), vmax=float(g('vmax', 5e3)))


def rate(G, t):
    """1/tau_c at the 1/e crossing of |g|, interpolating ln(-ln g) vs ln tau (NaN if no crossing)."""
    r = np.full(len(G), np.nan)
    for j, gg in enumerate(G):
        if not np.all(np.isfinite(gg)):
            continue
        i = np.where(gg < np.exp(-1))[0]
        if len(i) == 0 or i[0] == 0:
            continue
        i = i[0]
        y1 = np.log(-np.log(min(gg[i - 1], 0.999))); y2 = np.log(-np.log(max(gg[i], 1e-300)))
        x1, x2 = np.log(t[i - 1]), np.log(t[i])
        r[j] = 1 / np.exp(x1 + (0 - y1) * (x2 - x1) / (y2 - y1)) if y2 != y1 else 1 / t[i]
    return r


def bands(g):
    B4 = 0.4 / (2 * (1 - g))
    return [(0, 0.09, 'single'), (0.09, 0.3, 'weak'), (0.3, 2.5, 'gap'), (2.5, B4, 'EHF small-angle'), (B4, 1e9, 'transport')]


def medium_label(mus, g):
    if abs(g - 0.96) < 1e-6 and mus > 20:
        return f'whole blood (µs = {mus:g}/mm, g = {g:g})'
    return f'µs = {mus:g}/mm, g = {g:g}'


class EHF:
    def __init__(self, mus, g, dz, nz, w0=30.0, zf=1000.0, focus='true', xp=np, geom='2d'):
        assert geom in ('2d', '3d')
        self.geom = geom
        self.xp = xp
        self.k = 2 * math.pi * NIDX / LAM0
        self.rho0 = 2 / (self.k * math.sqrt(2 * (1 - g)))
        self.mus = mus * 1e-3                         # 1/um
        self.dz, self.nz, self.w0 = dz, nz, w0
        self.zc = (np.arange(nz) + 0.5) * dz
        self.Zb = (np.arange(nz) + 1) * dz
        self.zR = math.pi * w0 ** 2 * NIDX / LAM0
        if focus == 'true':                           # waist w0 at z = +zf
            c = -1 / (zf + 1j * self.zR); self.zw = zf
        else:                                         # beam of the original runs: virtual waist at z = -zf
            c = 1 / (zf - 1j * self.zR); self.zw = -zf
        self.gam, self.kap = self.k * c.imag, self.k * c.real
        self.ZC = xp.asarray(self.zc)
        self.nclip = 0

    def wz(self, Z):
        return self.w0 * math.sqrt(1 + ((Z - self.zw) / self.zR) ** 2)

    def curve(self, j, v, taus, kinds=('full',), vplane=None):
        """C(tau) for backscattering plane j given the velocity profile v (um/s, numpy, len >= j+1).
        Layer l < j moves with v[l]; screen j and the scatterers at Z = (j+1) dz move with v[j].
        Returns array (len(kinds), len(taus)); C at tau = 0 is the signal power per unit scatterer density."""
        if self.geom == '3d':
            return self._curve3d(j, v, taus, kinds, vplane=vplane)
        xp, k, gam = self.xp, self.k, self.gam
        Z = self.Zb[j]
        zl = self.ZC[:j + 1][:, None]
        vl = xp.asarray(np.asarray(v[:j + 1], dtype=np.float64))[:, None]
        vj = float(v[j]) if vplane is None else float(vplane)
        s = self.kap + k / Z
        sig = 1 / math.sqrt((gam ** 2 + s ** 2) / (4 * gam))
        tw = self.rho0 * min(1.0, math.sqrt(3 / max(self.mus * Z, 1e-12)))
        dxi = min(sig, tw) / 12
        out = np.zeros((len(kinds), len(taus)))
        for it, tau in enumerate(taus):
            xd = -vj * tau; u = k * xd / Z
            off = abs(s * u / (gam ** 2 + s ** 2) - xd)
            if off > 9 * sig:
                continue
            M = int(math.ceil((off + 9 * sig) / dxi))
            if M > MMAX:
                M = MMAX; self.nclip += 1
            xi = xd + xp.arange(-M, M + 1, dtype=xp.float64) * dxi
            env = -gam * xi ** 2 / 4 - (s * xi - u) ** 2 / (4 * gam)
            q: Any = None                                   # set and used only when mus > 0
            if self.mus > 0:
                rho = xi[None, :] * (1 - zl / Z) + (xd * zl / Z + vl * tau)
                q = (rho / self.rho0) ** 2
            for ik, kind in enumerate(kinds):
                if self.mus > 0:
                    E = (1 - xp.exp(-q)).sum(axis=0) if kind == 'full' else q.sum(axis=0)
                    W = xp.exp(env - self.mus * self.dz * E)
                else:
                    W = xp.exp(env)
                out[ik, it] = float((W * W[::-1]).sum()) * dxi * k / (2 * math.pi * Z)
        return out

    @staticmethod
    def _sgrid(centre, fine, extent, dt=1 / 6):
        """sinh-mapped nodes and trapezoid weights: spacing `fine` at the centre, about |x| dt in the tails."""
        a = fine / dt
        n = int(math.ceil(math.asinh(extent / a) / dt))
        t = np.arange(-n, n + 1) * dt
        return centre + a * np.sinh(t), a * np.cosh(t) * dt

    def _curve3d(self, j, v, taus, kinds, nfine=12, nsig=9, vplane=None):
        xp, k, gam, rho0 = self.xp, self.k, self.gam, self.rho0
        Z = self.Zb[j]
        zl = self.ZC[:j + 1][:, None]
        vl = xp.asarray(np.asarray(v[:j + 1], dtype=np.float64))[:, None]
        vj = float(v[j]) if vplane is None else float(vplane)
        s = self.kap + k / Z
        sig = 1 / math.sqrt((gam ** 2 + s ** 2) / (4 * gam))
        tw = rho0 * min(1.0, math.sqrt(3 / max(self.mus * Z, 1e-12)))
        fine = min(sig, tw) / nfine
        md, L = self.mus * self.dz, j + 1
        pref = (k / (2 * math.pi * Z)) ** 2
        yh, wyh = self._sgrid(0.0, fine, nsig * sig)
        yy, wy = xp.asarray(yh), xp.asarray(wyh)
        envy = -gam * yy ** 2 / 4 - (s * yy) ** 2 / (4 * gam)
        ry = yy[None, :] * (1 - zl / Z)
        by = xp.exp(-(ry / rho0) ** 2)
        qy = ((ry / rho0) ** 2).sum(axis=0)
        out = np.zeros((len(kinds), len(taus)))
        for it, tau in enumerate(taus):
            xd = -vj * tau; u = k * xd / Z
            off = abs(s * u / (gam ** 2 + s ** 2) - xd)
            if off > 9 * sig:
                continue
            xh, wxh = self._sgrid(xd, fine, off + nsig * sig)
            xx, wx = xp.asarray(xh), xp.asarray(wxh)
            envx = -gam * xx ** 2 / 4 - (s * xx - u) ** 2 / (4 * gam)
            rx = xx[None, :] * (1 - zl / Z) + (xd * zl / Z + vl * tau)
            env = envx[:, None] + envy[None, :]
            wt = wx[:, None] * wy[None, :]
            for ik, kind in enumerate(kinds):
                if self.mus > 0:
                    if kind == 'full':
                        E = L - xp.exp(-(rx / rho0) ** 2).T @ by
                    else:
                        E = ((rx / rho0) ** 2).sum(axis=0)[:, None] + qy[None, :]
                    W = xp.exp(env - md * E)
                else:
                    W = xp.exp(env)
                out[ik, it] = float((W * W[::-1, ::-1] * wt).sum()) * pref
        return out
