"""EHF with angle-dependent backscattering (Claude, 26 Nov 2026).

The EHF (Thrane-Yura-Andersen) treats the probed layer as a delta-correlated reflector: every pair of incoming and
outgoing directions is backscattered with the same strength p(180 deg). For particles with a narrow backscatter lobe
(4 um polystyrene: p drops to 0.7 p(180) at 5 deg from exact backscatter) light that arrives or leaves obliquely,
because it was forward-scattered on the way, couples less. Derivation (paraxial, independent in/out legs):

  A point scatterer at p_j with amplitude f(delta), delta = k (s_in,perp + s_out,perp) the deviation from exact
  backscatter, gives the heterodyne current  i_j = Int d^2y F(y) U_in(p_j + y) U_LO(p_j + y),  F = FT of f.
  Summing |i_j|^2 over independent scatterers and using independent in/out legs:
      G(tau) = Int d^2Delta  P(Delta) J(x_d + Delta; tau),
      P(Delta) = Int d^2delta/(2pi)^2  [p(pi - |delta|/k)/p(pi)] exp(i delta.Delta)     (Int P d^2Delta = 1),
  where J(s; tau) is the existing EHF expression (ehf_fast.EHFfast.curve) with the separation at the backscattering
  plane, x_d = -v(Z) tau along x, replaced by the 2D separation s = x_d x + Delta: wherever x_d enters (u = k s/Z, the
  lever term s z_l/Z in rho_l, and the centre of the xi grids). A flat lobe gives P = delta(Delta): the original EHF.

  Lobe model: p(pi - psi)/p(pi) = b0 + (1 - b0) exp(-psi^2/psi1^2): a flat part b0 (the sin-weighted mean of the lobe
  between psi_a and psi_b, default 8-40 deg) plus one Gaussian peak at exact backscatter (the glory peak of a sphere),
  psi1 fitted on psi < psi_a. The flat part is a delta function in Delta (one evaluation of J at Delta = 0). The peak
  gives a Gaussian P with standard deviation sqrt(2)/(k psi1) per axis, integrated with Gauss-Hermite nodes (nh per
  axis; mirror symmetry in Delta_y halves the y nodes). 4 um PS (Mie): b0 = 0.6, psi1 = 4.5 deg (fit error < 0.02 up to
  7 deg; the oscillations between 10 and 40 deg, 0.26-1.04, are replaced by their mean). Blood (GK): b0 = 1, flat.
  (An earlier signed multi-Gaussian fit of the whole lobe was ill-conditioned: cancelling terms, power ratio > 1.)
EHFback(mus, g, dz, nz, kernel=(rho, b), back=(psi, p_rel)).g1(js, v, vplanes, taus) as EHFfast."""
import math
import numpy as np
from ehf_fast import EHFfast, sgrid


def fit_lobe(psi, prel, psia_deg=8.0, psib_deg=40.0):
    """Flat part + Gaussian peak: returns (b0, psi1 [rad], max abs error on psi < psia)."""
    pa, pb = math.radians(psia_deg), math.radians(psib_deg)
    m = (psi >= pa) & (psi <= pb)
    b0 = float(np.sum(prel[m] * np.sin(psi[m])) / np.sum(np.sin(psi[m])))
    b0 = min(b0, 1.0)
    sel = psi < pa
    if 1 - b0 < 1e-3:
        return 1.0, 1.0, float(np.max(np.abs(prel[sel] - 1)))
    cands = np.radians(np.linspace(0.5, 20, 391))
    err = [np.sum((prel[sel] - b0 - (1 - b0) * np.exp(-(psi[sel] / c) ** 2)) ** 2) for c in cands]
    p1 = float(cands[int(np.argmin(err))])
    return b0, p1, float(np.max(np.abs(prel[sel] - b0 - (1 - b0) * np.exp(-(psi[sel] / p1) ** 2))))


def lobe_from_pf(pf, k):
    """p(pi - psi)/p(pi) on a psi grid from a phase-function object (mc_gated.pdf_table)."""
    from mc_gated import pdf_table
    th, p = pdf_table(pf, k)
    psi = np.pi - th; o = np.argsort(psi)
    return psi[o], p[o] / p[o][0]


class EHFback(EHFfast):
    def __init__(self, mus, g, dz, nz, back=None, nh=5, delta_tol=0.25, lobe=None, **kw):
        super().__init__(mus, g, dz, nz, **kw)
        self.nodes = [(1.0, 0.0, 0.0)]                      # (weight, dx, dy)
        self.lobe_err = 0.0
        if back is not None or lobe is not None:
            if lobe is None:
                assert back is not None
                b0, p1, self.lobe_err = fit_lobe(*back)
            else:
                b0, p1 = lobe
            self.lobe = (b0, p1)
            c, w = [b0, 1 - b0], [1e3, p1]
            xg, wg = np.polynomial.hermite_e.hermegauss(nh)     # probabilists': weight exp(-x^2/2)
            wg = wg / wg.sum()
            nodes = {}
            for cm, wm in zip(c, w):
                sd = math.sqrt(2) / (self.k * wm)
                if sd < delta_tol:
                    nodes[(0.0, 0.0)] = nodes.get((0.0, 0.0), 0.0) + cm
                    continue
                for xi_, wx in zip(xg, wg):
                    for yi, wy in zip(xg, wg):
                        if yi < -1e-12:
                            continue
                        f = 2.0 if yi > 1e-12 else 1.0          # +y and -y give the same J
                        key = (round(xi_ * sd, 9), round(yi * sd, 9))
                        nodes[key] = nodes.get(key, 0.0) + cm * wx * wy * f
            self.nodes = [(wt, dx, dy) for (dx, dy), wt in nodes.items() if abs(wt) > 1e-12]

    def curve_sep(self, j, v, vplane, taus, dx, dy):
        """EHFfast.curve with an extra static separation (dx, dy) at the backscattering plane."""
        k, gam = self.k, self.gam
        Z = self.Zb[j]; L = j + 1
        zl = self.zc[:L][:, None, None]
        vl = np.asarray(v[:L], float)[:, None, None]
        a = self.a[None, :, None]; s2 = (self.s ** 2)[None, :, None]
        s = self.kap + k / Z
        sig = 1 / math.sqrt((gam ** 2 + s ** 2) / (4 * gam))
        tw = self.bw * min(1.0, math.sqrt(3 / max(self.mus * Z, 1e-12)))
        fine = min(sig, tw) / self.nfine
        md = self.mus * self.dz
        pref = (k / (2 * math.pi * Z)) ** 2
        uy = k * dy / Z
        offy = abs(s * uy / (gam ** 2 + s ** 2) - dy)
        if offy > self.nsig * sig:
            return np.zeros(len(taus))
        yy, wy = sgrid(dy, fine, offy + self.nsig * sig)
        envy = -gam * yy ** 2 / 4 - (s * yy - uy) ** 2 / (4 * gam)
        ry = yy[None, None, :] * (1 - zl / Z) + dy * zl / Z
        by = np.exp(-ry ** 2 / s2).reshape(L * len(self.a), -1)
        out = np.zeros(len(taus))
        for it, tau in enumerate(taus):
            xd = -vplane * tau + dx; u = k * xd / Z
            off = abs(s * u / (gam ** 2 + s ** 2) - xd)
            if off > self.nsig * sig:
                continue
            xx, wx = sgrid(xd, fine, off + self.nsig * sig)
            envx = -gam * xx ** 2 / 4 - (s * xx - u) ** 2 / (4 * gam)
            rx = xx[None, None, :] * (1 - zl / Z) + (xd * zl / Z + vl * tau)
            bx = (a * np.exp(-rx ** 2 / s2)).reshape(L * len(self.a), -1)
            E = L - bx.T @ by
            W = np.exp(envx[:, None] + envy[None, :] - md * E)
            out[it] = float((W * W[::-1, ::-1] * (wx[:, None] * wy[None, :])).sum()) * pref
        return out

    def curve(self, j, v, vplane, taus):
        out = np.zeros(len(taus))
        for wt, dx, dy in self.nodes:
            out = out + wt * self.curve_sep(j, v, vplane, taus, dx, dy)
        return out


def lobe_kernel(psi, prel, psimax_deg=40.0, ntab=4000, rmax=40.0):
    """Exact (paraxial) P(Delta) for a tabulated lobe: P = c0 delta(Delta) + Ps(|Delta|), with c0 the lobe mean between
    psimax and psimax + 20 deg and Ps the Hankel transform of (p_rel - c0) tapered to zero at psimax (cos^2 taper over
    the last 10 deg). Returns (c0, r, Ps(r)) with Int Ps d^2Delta = 1 - c0."""
    from scipy.special import j0
    k = 2 * math.pi * 1.326 / 1.31
    pm = math.radians(psimax_deg)
    m = (psi >= pm) & (psi <= pm + math.radians(20))
    c0 = float(np.sum(prel[m] * np.sin(psi[m])) / np.sum(np.sin(psi[m])))
    ps = np.linspace(0, pm, 20001)
    f = np.interp(ps, psi, prel) - c0
    tap = np.where(ps > pm - math.radians(10), np.cos(0.5 * math.pi * (ps - (pm - math.radians(10))) / math.radians(10)) ** 2, 1.0)
    f *= tap
    d = k * np.sin(ps); dd = np.gradient(d)
    r = np.linspace(0, rmax, ntab)
    Ps = np.array([np.sum(f * j0(d * ri) * d * dd) for ri in r]) / (2 * math.pi)
    return c0, r, Ps


def curve_exact(E, j, v, vplane, taus, lobe, fine=0.08, ext=16.0, dt=1 / 5):
    """G = c0 J(x_d) + Int d^2Delta Ps(|Delta|) J(x_d + Delta) on sinh grids (Delta_y >= 0 folded). Slow: tests only."""
    c0, r, Ps = lobe
    xs, wxs = sgrid(0.0, fine, ext, dt)
    ys, wys = sgrid(0.0, fine, ext, dt)
    keep = ys >= -1e-12
    ys, wys = ys[keep], wys[keep] * np.where(ys[keep] > 1e-12, 2.0, 1.0)
    G = c0 * E.curve_sep(j, v, vplane, taus, 0.0, 0.0)
    for y, wy in zip(ys, wys):
        for x, wx in zip(xs, wxs):
            w = np.interp(math.hypot(x, y), r, Ps) * wx * wy
            if abs(w) < 1e-9:
                continue
            G = G + w * E.curve_sep(j, v, vplane, taus, x, y)
    return G


def polar_nodes(lobe, nang=4, fine=0.08, ext=16.0, dt=0.25, wtol=1e-6):
    """Quadrature nodes (weight, dx, dy) for G = c0 J(0) + Int d^2Delta Ps(|Delta|) J(Delta): sinh grid in r,
    Gauss-Legendre in the angle on [0, pi] (J is even in Delta_y, so the lower half-plane is folded in)."""
    c0, r, Ps = lobe
    a = fine / dt
    n = int(math.ceil(math.asinh(ext / a) / dt))
    t = (np.arange(n) + 0.5) * dt                          # midpoints in the mapped variable, r > 0
    rr = a * np.sinh(t); wr = a * np.cosh(t) * dt
    xg, wg = np.polynomial.legendre.leggauss(nang)
    th = 0.5 * math.pi * (xg + 1); wth = 0.5 * math.pi * wg * 2      # factor 2: lower half-plane
    nodes = [(c0, 0.0, 0.0)]
    for ri, wri in zip(rr, wr):
        pr = float(np.interp(ri, r, Ps)) * ri * wri
        for tj, wj in zip(th, wth):
            w = pr * wj
            if abs(w) > wtol:
                nodes.append((w, ri * math.cos(tj), ri * math.sin(tj)))
    return nodes


def panel_nodes(lobe, nang=6, rmax=16.0, panel=0.5, npan=4, wtol=0.0):
    """Accurate nodes for the oscillating lobe kernel: Gauss-Legendre on radial panels of width `panel` (npan nodes
    each) up to rmax, Gauss-Legendre in the angle on [0, pi] (lower half-plane folded in)."""
    c0, r, Ps = lobe
    xg, wg = np.polynomial.legendre.leggauss(npan)
    rr, wr = [], []
    for p0 in np.arange(0.0, rmax, panel):
        rr += list(p0 + 0.5 * panel * (xg + 1)); wr += list(0.5 * panel * wg)
    rr, wr = np.array(rr), np.array(wr)
    ag, aw = np.polynomial.legendre.leggauss(nang)
    th = 0.5 * math.pi * (ag + 1); wth = math.pi * aw            # sum = 2 pi (both half-planes)
    nodes = [(c0, 0.0, 0.0)]
    for ri, wri in zip(rr, wr):
        pr = float(np.interp(ri, r, Ps)) * ri * wri
        for tj, wj in zip(th, wth):
            if abs(pr * wj) > wtol:
                nodes.append((pr * wj, ri * math.cos(tj), ri * math.sin(tj)))
    return nodes
