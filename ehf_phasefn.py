"""3D paraxial EHF with an arbitrary phase function (Claude, 24 Nov 2026). Usage: python ehf_phasefn.py [ps1 ps5 ps10 blood]

The screen correlation exp(-rho^2/rho0^2) of the Gaussian-Born medium is replaced by the 2D Fourier (Hankel)
transform of the small-angle phase function,
    Phat(rho) = Int_{fwd} p(theta) J0(k sin(theta) rho) dOmega / Int_{4pi} p dOmega,
so the per-layer structure function becomes D(rho) = 1 - Phat(rho). Backward-hemisphere scattering acts as loss
(D(0) = backward fraction). Everything else is ehf_core.EHF._curve3d unchanged, plane velocity v(Z).
"""
import math, sys
import numpy as np
from ehf_core import EHF, rate, NIDX, LAM0
from phasefn import GaussBorn, GK, HG, mie_table, _TH

k = 2 * math.pi * NIDX / LAM0
_trapz = getattr(np, 'trapezoid', None) or getattr(np, 'trapz')


def j0(x):
    """Bessel J0 (Abramowitz & Stegun 9.4.1 / 9.4.3, |error| < 1e-7); avoids a scipy dependency."""
    x = np.abs(np.asarray(x, float)); out = np.empty_like(x); s = x <= 3
    t = (x[s] / 3) ** 2
    out[s] = 1 + t * (-2.2499997 + t * (1.2656208 + t * (-0.3163866 + t * (0.0444479 + t * (-0.0039444 + t * 0.00021)))))
    xl = x[~s]; t = 3 / xl
    f0 = 0.79788456 + t * (-0.00000077 + t * (-0.00552740 + t * (-0.00009512 + t * (0.00137237 + t * (-0.00072805 + t * 0.00014476)))))
    th = xl - 0.78539816 + t * (-0.04166397 + t * (-0.00003954 + t * (0.00262573 + t * (-0.00054125 + t * (-0.00029333 + t * 0.00013558)))))
    out[~s] = f0 * np.cos(th) / np.sqrt(xl)
    return out


def phat_table(pdf_theta, rmax=80.0, nr=8001):
    th = _TH
    w = pdf_theta * np.sin(th)
    tot = _trapz(w, th)
    f = th <= np.pi / 2
    rho = np.linspace(0, rmax, nr)
    # J0 integral over forward hemisphere, chunked
    out = np.empty(nr)
    for i0 in range(0, nr, 500):
        r = rho[i0:i0 + 500, None]
        out[i0:i0 + 500] = _trapz(w[f][None, :] * j0(k * np.sin(th[f])[None, :] * r), th[f], axis=1)
    return rho, out / tot


class EHFpf(EHF):
    def set_kernel(self, rho, P):
        self._r, self._P = rho, P

    def _curve3d(self, j, v, taus, kinds, nfine=12, nsig=9, vplane=None):
        xp, k, gam, rho0 = self.xp, self.k, self.gam, self.rho0
        Z = self.Zb[j]
        zl = self.ZC[:j + 1][:, None]
        vl = np.asarray(v[:j + 1], dtype=np.float64)[:, None]
        vj = float(v[j]) if vplane is None else float(vplane)
        s = self.kap + k / Z
        sig = 1 / math.sqrt((gam ** 2 + s ** 2) / (4 * gam))
        tw = rho0 * min(1.0, math.sqrt(3 / max(self.mus * Z, 1e-12)))
        fine = min(sig, tw) / nfine
        md = self.mus * self.dz
        pref = (k / (2 * math.pi * Z)) ** 2
        yy, wy = self._sgrid(0.0, fine, nsig * sig)
        envy = -gam * yy ** 2 / 4 - (s * yy) ** 2 / (4 * gam)
        ry = yy[None, :] * (1 - zl / Z)                       # (L, ny)
        out = np.zeros((1, len(taus)))
        for it, tau in enumerate(taus):
            xd = -vj * tau; u = k * xd / Z
            off = abs(s * u / (gam ** 2 + s ** 2) - xd)
            if off > 9 * sig:
                continue
            xx, wx = self._sgrid(xd, fine, off + nsig * sig)
            envx = -gam * xx ** 2 / 4 - (s * xx - u) ** 2 / (4 * gam)
            rx = xx[None, :] * (1 - zl / Z) + (xd * zl / Z + vl * tau)   # (L, nx)
            rr = np.sqrt(rx[:, :, None] ** 2 + ry[:, None, :] ** 2)
            E = (1 - np.interp(rr, self._r, self._P, right=0.0)).sum(axis=0)
            W = np.exp(envx[:, None] + envy[None, :] - md * E)
            out[0, it] = float((W * W[::-1, ::-1] * (wx[:, None] * wy[None, :])).sum()) * pref
        return out


def vprof(z, vmax=5e3, D=2000.0):
    u = 2 * np.asarray(z) / D - 1
    return np.where((z > 0) & (z < D), vmax * (1 - u * u), 0.0)


taus = np.concatenate([[0], np.logspace(np.log10(2e-6), np.log10(2e-2), 26)])
n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
mie = mie_table(4.0, n_ps, NIDX, LAM0, cv=0.02)


def run(name, mus, dz, nz, depths, pfs):
    g = pfs['M'][1].g
    zc = (np.arange(nz) + 0.5) * dz
    vz = vprof(zc)
    print(f'\n== {name}: mus {mus}/mm, g {g:.4f}')
    tabs = {}
    for key, (lab, pf, pdf) in pfs.items():
        tabs[key] = phat_table(pdf)
        r, P = tabs[key]
        print(f'  {key} {lab}: Phat(0) = {P[0]:.4f} (fwd fraction), Phat(1um) = {np.interp(1, r, P):.3f}, '
              f'Phat(3um) = {np.interp(3, r, P):.3f}, Phat(10um) = {np.interp(10, r, P):.4f}')
    hdr = '  z(um)  EHF_gauss  EHF_GBhankel  EHF_' + '  EHF_'.join(k for k in pfs if k != 'G')
    print(hdr)
    rho0 = 2 / (k * math.sqrt(2 * (1 - g)))
    res = []
    for Z in depths:
        jj = int(round(Z / dz)) - 1
        Eg = EHF(mus, g, dz, nz, 30.0, 1000.0, 'true', np, geom='3d')
        C = Eg.curve(jj, vz, taus, ('full',), vplane=float(vprof(Z)))[0]
        row = [rate((np.abs(C) / C[0])[None], taus)[0]]
        for key in pfs:
            E = EHFpf(mus, g, dz, nz, 30.0, 1000.0, 'true', np, geom='3d'); E.set_kernel(*tabs[key])
            C = E.curve(jj, vz, taus, ('full',), vplane=float(vprof(Z)))[0]
            row.append(rate((np.abs(C) / C[0])[None], taus)[0])
        res.append(row)
        print(f'  {Z:5.0f}  ' + '  '.join(f'{x:9.0f}' for x in row), flush=True)
    return res


if __name__ == '__main__':
    which = sys.argv[1:] or ['ps5', 'ps10', 'blood', 'ps1']
    for w in which:
        if w.startswith('ps'):
            mus = float(w[2:]); g = mie.g
            rho0 = 2 / (k * math.sqrt(2 * (1 - g)))
            gb = GaussBorn(k, rho0); hg = HG(g)
            pfs = {'G': ('Gauss-Born', gb, np.exp(-(2 * k * np.sin(_TH / 2) * rho0) ** 2 / 4)),
                   'H': ('HG', hg, hg.pdf(_TH)),
                   'M': ('Mie', mie, mie.p)}
            depths = {1: [200, 500, 1000, 1500], 5: [200, 500, 1000, 1500, 1900], 10: [100, 200, 500, 1000, 1500, 1900]}[int(mus)]
            run(w, mus, 10.0, 200, depths, pfs)
        else:
            g = 0.96; rho0 = 2 / (k * math.sqrt(2 * (1 - g)))
            gb = GaussBorn(k, rho0); hg = HG(g); gk = GK.matched(1.0, g)
            pfs = {'G': ('Gauss-Born', gb, np.exp(-(2 * k * np.sin(_TH / 2) * rho0) ** 2 / 4)),
                   'H': ('HG', hg, hg.pdf(_TH)),
                   'M': ('GK a=1', gk, gk.pdf(_TH))}
            run('blood', 35.0, 5.0, 120, [30, 60, 150, 300, 450, 600], pfs)
