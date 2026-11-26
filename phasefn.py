"""Scattering phase functions for the exact-kinematics Monte Carlo (mc_transport.py, kin='exact').
Each class samples cos(theta) for B events: sample_ct(rs, B, xp). Moments g = <cos>, g2 = <P2(cos)> from tables.

GaussBorn(k, rho0)   scalar Born phase function of a medium with Gaussian index correlation exp(-r^2/rho0^2):
                     p(q) ~ q exp(-q^2 rho0^2/4), q = 2k sin(theta/2) (the medium of the phase screens).
HG(g)                Henyey-Greenstein.
GK(alpha, ggk)       Gegenbauer kernel (Reynolds-McCormick), p ~ (1 + ggk^2 - 2 ggk mu)^-(alpha+1); alpha = 1/2 is HG.
                     Sampled with the exact inverse CDF. GK.matched(alpha, g) finds ggk for a given mean cosine.
Table(theta, p)      any tabulated p(theta) per unit solid angle, inverse-CDF sampling; Mie via mie_table().
mie_table(d, n_p, n_m, lam0, cv)  Lorenz-Mie (Bohren & Huffman series) for spheres of diameter d (um), relative
                     index n_p/n_m, vacuum wavelength lam0 (um), Gaussian size distribution with relative width cv.
"""
import math
import numpy as np

_trapz = getattr(np, 'trapezoid', None) or getattr(np, 'trapz')     # numpy 1.x and 2.x


def _moments(theta, p):
    mu = np.cos(theta); w = p * np.sin(theta)
    nrm = _trapz(w, theta)
    return _trapz(w * mu, theta) / nrm, _trapz(w * 0.5 * (3 * mu ** 2 - 1), theta) / nrm


_TH = np.pi * np.linspace(0, 1, 40001) ** 2          # fine near forward


class Table:
    x: float          # size parameter k d / 2, set by mie_table for Mie tables

    def __init__(self, theta, p, name='table'):
        theta = np.asarray(theta, float); p = np.asarray(p, float)
        w = p * np.sin(theta)
        c = np.concatenate([[0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(theta))])
        self.cdf = c / c[-1]; self.theta = theta; self.p = p; self.name = name
        self.g, self.g2 = _moments(theta, p)
        self._dev = {}

    def sample_ct(self, rs, B, xp):
        key = id(xp)
        if key not in self._dev:
            self._dev[key] = (xp.asarray(self.cdf), xp.asarray(self.theta))
        cdf, th = self._dev[key]
        return xp.cos(xp.interp(rs.random_sample(B), cdf, th))


class GK:
    def __init__(self, alpha, ggk, name=None):
        assert alpha > -0.5 and 0 < ggk < 1
        self.alpha, self.ggk = alpha, ggk
        self.name = name or f'GK(alpha={alpha:g}, gGK={ggk:.4f})'
        self.g, self.g2 = _moments(_TH, self.pdf(_TH))

    def pdf(self, theta):
        a, g = self.alpha, self.ggk
        return (1 + g * g - 2 * g * np.cos(theta)) ** (-(a + 1))

    def sample_ct(self, rs, B, xp):
        a, g = self.alpha, self.ggk
        u = rs.random_sample(B)
        lo, hi = (1 + g) ** (-2 * a), (1 - g) ** (-2 * a)
        s = (lo + u * (hi - lo)) ** (-1 / a)                 # = 1 + g^2 - 2 g mu
        return xp.clip((1 + g * g - s) / (2 * g), -1.0, 1.0)

    @classmethod
    def matched(cls, alpha, gmean):
        lo, hi = 1e-4, 0.99999
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if cls(alpha, mid).g < gmean: lo = mid
            else: hi = mid
        o = cls(alpha, 0.5 * (lo + hi)); o.name = f'GK(alpha={alpha:g}, gGK={o.ggk:.4f}; g={o.g:.4f})'
        return o


class HG(GK):
    def __init__(self, g):
        self.alpha, self.ggk, self.name = 0.5, g, f'HG(g={g:.4g})'
        self.g, self.g2 = _moments(_TH, self.pdf(_TH))

    def sample_ct(self, rs, B, xp):
        g = self.ggk; u = rs.random_sample(B)
        t = (1 - g * g) / (1 - g + 2 * g * u)
        return xp.clip((1 + g * g - t * t) / (2 * g), -1.0, 1.0)


class GaussBorn:
    def __init__(self, k, rho0):
        self.k, self.rho0, self.sq = k, rho0, math.sqrt(2) / rho0
        q = 2 * k * np.sin(_TH / 2)
        self.name = f'Gauss-Born(rho0={rho0:.3f} um)'
        self.g, self.g2 = _moments(_TH, np.exp(-(q * rho0) ** 2 / 4))

    def sample_ct(self, rs, B, xp):
        k = self.k
        q = self.sq * xp.sqrt(-2 * xp.log(1 - rs.random_sample(B)))
        bad = q >= 2 * k
        while bool(bad.any()):
            q = xp.where(bad, self.sq * xp.sqrt(-2 * xp.log(1 - rs.random_sample(B))), q); bad = q >= 2 * k
        return 1 - q * q / (2 * k * k)


# ---------------------------------------------------------------- Mie
def mie_S(m, x, mu):
    """Bohren & Huffman series: amplitude functions S1, S2 at cos(theta) = mu, and Qsca, for real or complex m."""
    nmax = int(round(x + 4.05 * x ** (1 / 3) + 2))
    mx = m * x
    nmx = int(max(nmax, abs(mx)) + 16)
    D = np.zeros(nmx + 1, dtype=complex)
    for n in range(nmx, 0, -1):
        D[n - 1] = n / mx - 1 / (D[n] + n / mx)
    psi0, psi1 = math.cos(x), math.sin(x)
    chi0, chi1 = -math.sin(x), math.cos(x)
    xi1 = complex(psi1, -chi1)
    pi0 = np.zeros_like(mu); pi1 = np.ones_like(mu)
    S1 = np.zeros(mu.shape, complex); S2 = np.zeros(mu.shape, complex); qs = 0.0
    for n in range(1, nmax + 1):
        fn = (2 * n + 1) / (n * (n + 1))
        psi = (2 * n - 1) * psi1 / x - psi0; chi = (2 * n - 1) * chi1 / x - chi0
        xi = complex(psi, -chi)
        an = ((D[n] / m + n / x) * psi - psi1) / ((D[n] / m + n / x) * xi - xi1)
        bn = ((D[n] * m + n / x) * psi - psi1) / ((D[n] * m + n / x) * xi - xi1)
        qs += (2 * n + 1) * (abs(an) ** 2 + abs(bn) ** 2)
        tau = n * mu * pi1 - (n + 1) * pi0
        S1 += fn * (an * pi1 + bn * tau); S2 += fn * (an * tau + bn * pi1)
        pi0, pi1 = pi1, ((2 * n + 1) * mu * pi1 - (n + 1) * pi0) / n
        psi0, psi1 = psi1, psi; chi0, chi1 = chi1, chi; xi1 = complex(psi1, -chi1)
    return S1, S2, 2 * qs / x ** 2


def mie_table(d, n_p, n_m, lam0, cv=0.0, nsize=41):
    """Unpolarised Mie phase function of spheres (diameter d um) in a medium n_m, size-averaged with weight
    N(d) sigma_sca(d) for a Gaussian number distribution of relative width cv."""
    m = n_p / n_m; kk = 2 * math.pi * n_m / lam0
    mu = np.cos(_TH)
    ds = [d] if cv <= 0 else d * (1 + cv * np.linspace(-3, 3, nsize))
    wn = [1.0] if cv <= 0 else np.exp(-0.5 * np.linspace(-3, 3, nsize) ** 2)
    P = np.zeros_like(_TH); csca = 0.0
    for di, wi in zip(ds, wn):
        x = kk * di / 2
        S1, S2, _ = mie_S(m, x, mu)
        P += wi * 0.5 * (np.abs(S1) ** 2 + np.abs(S2) ** 2) / kk ** 2     # differential cross-section
    t = Table(_TH, P, name=f'Mie({d:g} um, n={n_p:.4f}/{n_m:.4f}, cv={cv:g})')
    t.x = kk * d / 2
    return t
