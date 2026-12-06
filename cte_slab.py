"""Correlation transfer in a plane slab with shear flow, laterally integrated: moments of the Doppler phase of the
detected light resolved in path length, without Monte Carlo chains (CPU; Claude, 3 Dec 2026).

First step of the deterministic model of models doc section 12b. Geometry of results_modelD/checks/slab_doppler_mc.py:
medium 0 <= z <= D (flow v(z) along x) with an index-matched top; below D nothing ('matched': photons lost) or the same
medium at rest ('static', semi-infinite); light enters straight down at z = 0 and every photon leaving through the top
is detected (broad detection: transverse wavenumber kappa = 0, no beam, no gate estimator).

Equation. The field-correlation radiance at lag tau obeys the correlation transfer equation (Ackerson et al. 1992;
Dougherty et al. 1994). For laminar flow v(z) x^ the substitution psi = exp(i K0 tau s.v) phi moves the Doppler phase
from the scattering kernel to the flight between events, where it accumulates at the rate -K0 s_x s_z v'(z) per unit
path (only the shear enters). With the path length l as a variable and Laplace transformed (l -> p):
    (s_z d/dz + mu_s + p + i K0 tau s_x s_z v'(z)) phi = mu_s Int p(s.s') phi(s') ds' + Q.
Expanding in tau gives the moments of the path Doppler frequency Omega = -K0 Int s_x s_z v' dl of the detected light,
phi_k = <Omega^k> density, by repeated solution of the tau = 0 problem L phi_k = -k K0 s_x s_z v' phi_(k-1). With
s_x s_z = a(mu) cos(azimuth), a = mu sqrt(1 - mu^2), mu = s_z, the amplitudes f of the azimuthal orders m obey
    L_0 f_0 = Q,  L_1 f_1 = -K0 v' a f_0,  L_0 f_20 = -K0 v' a f_1,  L_2 f_22 = -K0 v' a f_1,
    L_1 f_31 = -3 K0 v' a (f_20 + f_22 / 2),  L_0 f_40 = -2 K0 v' a f_31
(f_0, f_20, f_40: the azimuthal means of the densities of 1, Omega^2, Omega^4). No closure in angle or in depth: the
conditioning on detection, which the local shear term of model D lacks, is in the boundary-value problems themselves.

Numerics. Discrete ordinates in mu (double Gauss, N per hemisphere; Chandrasekhar 1960; Stamnes et al. 1988) with the
phase function as a Legendre series to order 2N - 1 and the rest of the forward peak as unscattered light (delta-M,
Wiscombe 1977), so there is no split angle. In z the homogeneous slab is solved exactly by the eigenmodes of the
discrete-ordinate system at each complex p; the beam source and the detection are exponentials in z and are integrated
exactly; the flow sources -K0 v' a f are interpolated by cubics through four nodes of a grid (step dz, refined
geometrically from dz0 at both walls, where grazing directions have thin boundary layers) and integrated exactly
against the modes. Path length: p = sigma + i omega on the Bromwich line, inverted by FFT with a Gaussian window
(smoothing of G(l) exp(-sigma l) with rms s in l).
Detection ('x', as the slab MC): the exit leg adds no phase, i.e. the moment is taken at the last collision; ('i') the
exit leg included: the outgoing flux at z = 0. For OCT's exit along z the two coincide.
Resolved in the exit direction (moments(muo=..), detect_dir): the same last-collision integral for single direction
cosines muo with the normal, azimuthal mean, per unit cosine; muo = 1 is exit along z (light in and out along the
normal, laterally integrated: the transverse wavenumber 0 of the OCT geometry). Checks: test_cte_dir.py.
Units: um, s; mu_s per um; K0 from model_b. Checks: test_cte_slab.py; comparison with the slab MC: compare_cte_slab.py.
"""
import math
import numpy as np
from phasefn import _TH, _trapz
from model_b import K0


def legendre_moments(pdf_theta, lmax):
    """g_l = <P_l(cos theta)>, l = 0..lmax, of a phase function per unit solid angle tabulated on phasefn._TH."""
    mu = np.cos(_TH); w = pdf_theta * np.sin(_TH); nrm = _trapz(w, _TH)
    g = np.empty(lmax + 1); p0 = np.ones_like(mu); p1 = mu.copy(); g[0] = 1.0
    if lmax >= 1: g[1] = _trapz(w * p1, _TH) / nrm
    for l in range(2, lmax + 1):
        p0, p1 = p1, ((2 * l - 1) * mu * p1 - (l - 1) * p0) / l
        g[l] = _trapz(w * p1, _TH) / nrm
    return g


def phase_mu(pdf_theta, ct):
    """Phase function per unit cos(theta) (azimuthally integrated, normalised to 1) at cos(theta) = ct, from the table
    on phasefn._TH (as legendre_moments)."""
    nrm = _trapz(pdf_theta * np.sin(_TH), _TH)
    return np.interp(np.arccos(np.clip(ct, -1.0, 1.0)), _TH, pdf_theta) / nrm


def ylm(m, lmax, mu):
    """Normalised associated Legendre functions Y_l^m(mu), l = m..lmax (Int_-1^1 Y_l^m Y_l'^m dmu = delta_ll'):
    array (len(mu), lmax - m + 1). The azimuthal order m of the phase function is Sum_l g_l Y_l^m(mu) Y_l^m(mu')."""
    mu = np.asarray(mu, float); y = np.full_like(mu, math.sqrt(0.5))
    for k in range(1, m + 1):
        y = y * np.sqrt((2 * k + 1) / (2 * k) * (1 - mu * mu))
    out = np.empty((len(mu), lmax - m + 1)); out[:, 0] = y
    if lmax > m: out[:, 1] = math.sqrt(2 * m + 3) * mu * y
    for l in range(m + 2, lmax + 1):
        a = math.sqrt((4 * l * l - 1) / (l * l - m * m)); b = math.sqrt(((l - 1) ** 2 - m * m) / (4 * (l - 1) ** 2 - 1))
        out[:, l - m] = a * (mu * out[:, l - m - 1] - b * out[:, l - m - 2])
    return out


def _ik(x):
    """I_k(x) = Int_0^1 t^k exp(-x (1 - t)) dt, k = 0..3, complex x with Re x >= 0: array (4,) + x.shape."""
    x = np.asarray(x, complex); sm = abs(x) <= 1.0; xs = np.where(sm, 1.0, x); xq = np.where(sm, x, 0.0)
    out = np.empty((4,) + x.shape, complex); big = -np.expm1(-xs) / xs
    for k in range(4):
        term = np.full(x.shape, 1.0 / (k + 1), complex); ser = term.copy()
        for j in range(1, 20):                                       # Sum_j (-x)^j k! / (k + j + 1)!
            term = term * (-xq) / (k + j + 1); ser = ser + term
        if k: big = (1 - k * big) / xs
        out[k] = np.where(sm, ser, big)
    return out


def _phi1(x):
    """(1 - exp(-x)) / x for complex x with Re x >= 0."""
    sm = abs(x) < 1e-6; xs = np.where(sm, 1.0, x)
    return np.where(sm, 1 - x / 2, -np.expm1(-xs) / xs)


def graded(D, dz, dz0=0.1, grow=1.5):
    """Nodes on [0, D]: multiples of D / round(D / dz), with steps dz0, dz0 grow, .. up to that step at both ends."""
    n = max(4, int(round(D / dz))); u = D * np.arange(n + 1) / n
    e = [0.0]; h = dz0
    while h < D / n and e[-1] + h < 0.2 * D:
        e.append(e[-1] + h); h *= grow
    e = np.array(e); lim = e[-1] + 0.5 * (e[-1] - e[-2]) if len(e) > 1 else 0.0
    return np.r_[e, u[(u > lim) & (u < D - lim)], D - e[::-1]]


class Modes:
    """Eigenmodes of one azimuthal order at a batch of p: f = V y, dy/dz = -lam y + Vinv (q / mu); the first N modes
    decay downwards (rates ld), the last N upwards (rates ku = -lam)."""
    def __init__(self, ld, ku, V, Vinv):
        self.ld, self.ku, self.V, self.Vinv = ld, ku, V, Vinv
        self.cw = None                                               # cell weights of solve_grid, made once


class SlabCTE:
    def __init__(self, mus, gl, N=64, D=2000.0, dz=4.0, bottom='matched', L=None, scatter=True, deltam=True,
                 dz0=0.1, grow=1.5, z=None):
        """mus: scattering coefficient (1/um); gl: Legendre moments of the phase function (at least L + 2 of them);
        N ordinates per hemisphere; D slab (channel) thickness; dz, dz0, grow: grid of the flow sources (graded; or
        the nodes z); L order of the Legendre series (default 2N - 1); scatter=False: flights without scattering in
        the operator (the emission after a collision keeps the phase function), for tests of single orders."""
        assert bottom in ('matched', 'static')
        self.N, self.D, self.bottom, self.scatter = N, D, bottom, scatter
        L = 2 * N - 1 if L is None else L
        f = float(gl[L + 1]) if deltam else 0.0                      # delta-M: fraction treated as unscattered
        self.fdm = f; self.L = L
        self.gl = (np.asarray(gl[:L + 1], float) - f) / (1 - f)
        self.mus = mus * (1 - f)
        x, w = np.polynomial.legendre.leggauss(N)
        self.mup = 0.5 * (x + 1); self.wp = 0.5 * w
        self.mu = np.r_[self.mup, -self.mup]; self.wt = np.r_[self.wp, self.wp]
        self.a = self.mu * np.sqrt(1 - self.mu ** 2)                 # s_x s_z = a cos(azimuth)
        self.z = graded(D, dz, dz0, grow) if z is None else np.asarray(z, float)
        self.nz = len(self.z) - 1; self.h = np.diff(self.z)
        # cubic through the nodes sidx[n] in cell n: coefficients of t^k (Cd) and of (1 - t)^k (Cu), t = (z - z_n) / h_n
        self.sidx = np.clip(np.arange(self.nz) - 1, 0, self.nz - 3)[:, None] + np.arange(4)[None, :]
        tj = (self.z[self.sidx] - self.z[:-1, None]) / self.h[:, None]
        self.Cd = np.linalg.inv(tj[:, :, None] ** np.arange(4)[None, None, :])              # (nz, k, j)
        self.Cu = np.linalg.inv((1 - tj)[:, :, None] ** np.arange(4)[None, None, :])
        self.wz = self.h[:, None] * np.einsum('k,nkj->nj', 1.0 / np.arange(1, 5), self.Cd)   # plain integral per cell
        self.P = {}                                                   # kernels of the azimuthal orders
        self.Y1 = ylm(0, L, np.array([1.0]))[0]                       # Y_l^0 at mu = 1 (beam direction)
        self.flip = np.r_[np.arange(N, 2 * N), np.arange(N)]          # mu -> -mu

    def kernel(self, m):
        if m not in self.P:
            Y = ylm(m, self.L, self.mu); self.P[m] = (Y * self.gl[m:]) @ Y.T
        return self.P[m]

    def beam(self):
        """Azimuthally integrated phase function from the beam direction (mu = 1) to the ordinates."""
        return (ylm(0, self.L, self.mu) * self.gl) @ self.Y1

    def zint(self, F):
        """Int_0^D F dz of nodal values on the last axis (cubic rule of the grid)."""
        return (F[..., self.sidx] * self.wz).sum((-1, -2))

    # ------------------------------------------------------------------ eigenmodes
    def modes(self, p, m):
        p = np.atleast_1d(np.asarray(p, complex)); N = self.N; c = self.mus + p
        if not self.scatter:
            lam = c[:, None] / self.mu[None, :]
            eye = np.broadcast_to(np.eye(2 * N, dtype=complex), (len(p), 2 * N, 2 * N))
            return Modes(lam[:, :N], -lam[:, N:], eye, eye)
        PW = self.kernel(m) * self.wt[None, :]
        A = (c[:, None, None] * np.eye(2 * N)[None] - self.mus * PW[None]) / self.mu[None, :, None]
        lam, V = np.linalg.eig(A)
        o = np.argsort(-lam.real, axis=1)
        lam = np.take_along_axis(lam, o, 1); V = np.take_along_axis(V, o[:, None, :], 2)
        assert np.all(lam[:, N - 1].real > 0) and np.all(lam[:, N].real < 0), 'eigenvalues do not split N / N'
        return Modes(lam[:, :N], -lam[:, N:], V, np.linalg.inv(V))

    # ------------------------------------------------------------------ boundary conditions
    def _hom(self, sy, yd, yu):
        """Add the homogeneous solution: no diffuse light entering at the top; at z = D none entering from below
        ('matched') or no modes growing downwards ('static'). yd, yu: particular mode amplitudes (B, N, nz + 1),
        yd zero at z = 0 and yu zero at z = D (matched) or decaying (static). Returns the mode amplitudes."""
        N = self.N; V = sy.V
        Vdd, Vdu, Vud, Vuu = V[:, :N, :N], V[:, :N, N:], V[:, N:, :N], V[:, N:, N:]
        if self.bottom == 'static':
            a = np.linalg.solve(Vdd, -(Vdu @ yu[:, :, :1]))[:, :, 0]
            yd = yd + a[:, :, None] * np.exp(-sy.ld[:, :, None] * self.z[None, None, :])
        else:
            Ed = np.exp(-sy.ld * self.D); Eu = np.exp(-sy.ku * self.D)
            M = np.concatenate([np.concatenate([Vdd, Vdu * Eu[:, None, :]], 2),
                                np.concatenate([Vud * Ed[:, None, :], Vuu], 2)], 1)
            rhs = -np.concatenate([Vdu @ yu[:, :, :1], Vud @ yd[:, :, -1:]], 1)
            ab = np.linalg.solve(M, rhs)[:, :, 0]
            yd = yd + ab[:, :N, None] * np.exp(-sy.ld[:, :, None] * self.z[None, None, :])
            yu = yu + ab[:, N:, None] * np.exp(-sy.ku[:, :, None] * (self.D - self.z)[None, None, :])
        return yd, yu

    def _close(self, sy, yd, yu):
        """_hom, then the field: returns f at the nodes and yd at D."""
        yd, yu = self._hom(sy, yd, yu)
        return sy.V @ np.concatenate([yd, yu], 1), yd[:, :, -1]

    # ------------------------------------------------------------------ sources
    def _cellw(self, rate, C):
        """Weights (B, N, nz, 4) of the four stencil nodes in h Int_0^1 exp(-rate h (1 - t)) cubic(t) dt (C = Cd), or
        with exp(-rate h t) (C = Cu)."""
        return np.einsum('kbin,nkj->binj', _ik(rate[:, :, None] * self.h[None, None, :]), C) * self.h[None, None, :, None]

    def solve_grid(self, sy, q):
        """Source q (B, 2N, nz + 1) per unit depth at the nodes (zero below D)."""
        return self._close(sy, *self.amps_grid(sy, sy.Vinv @ (q / self.mu[None, :, None])))

    def amps_grid(self, sy, r):
        """Particular mode amplitudes yd, yu (before _hom) of the source r = Vinv (q / mu) (B, 2N, nz + 1)."""
        N, nz, h = self.N, self.nz, self.h
        rd, ru = r[:, :N], r[:, N:]
        yd = np.zeros_like(rd); yu = np.zeros_like(ru)
        if sy.cw is None:
            sy.cw = (self._cellw(sy.ld, self.Cd), np.exp(-sy.ld[:, :, None] * h[None, None, :]),
                     self._cellw(sy.ku, self.Cu), np.exp(-sy.ku[:, :, None] * h[None, None, :]))
        wd, ed, wu, eu = sy.cw
        sd = (wd * rd[:, :, self.sidx]).sum(-1)
        for n in range(nz):
            yd[:, :, n + 1] = ed[:, :, n] * yd[:, :, n] + sd[:, :, n]
        su = (wu * ru[:, :, self.sidx]).sum(-1)
        for n in range(nz - 1, -1, -1):
            yu[:, :, n] = eu[:, :, n] * yu[:, :, n + 1] - su[:, :, n]
        return yd, yu

    def solve_exp(self, sy, qv, k):
        """Source Sum_j qv[.., j] exp(-k[.., j] z), qv (B, 2N, J), k (B, J), Re k > 0; exact in z. In the static
        medium the source continues below D."""
        N = self.N; z = self.z; B = qv.shape[0]; J = qv.shape[2]
        R = sy.Vinv @ (qv / self.mu[None, :, None]); Rd, Ru = R[:, :N], R[:, N:]
        yd = np.zeros((B, N, len(z)), complex); yu = np.zeros((B, N, len(z)), complex)
        for j in range(J):
            kj = k[:, j][:, None, None]; lam = sy.ld[:, :, None]; kap = sy.ku[:, :, None]; zz = z[None, None, :]
            x = (lam - kj) * zz; pos = x.real >= 0
            hh = zz * np.exp(-np.where(pos, kj, lam) * zz) * _phi1(np.where(pos, x, -x))
            yd += Rd[:, :, j][:, :, None] * hh
            g = np.exp(-kj * zz) / (kap + kj)
            if self.bottom == 'matched':
                g = g * (-np.expm1(-(kap + kj) * (self.D - zz)))
            yu -= Ru[:, :, j][:, :, None] * g
        return self._close(sy, yd, yu)

    # ------------------------------------------------------------------ detection
    def flux_top(self, f):
        """Flux leaving through the top: Sum_up w |mu| f(z = 0)."""
        return (f[:, self.N:, 0] * (self.wp * self.mup)[None, :]).sum(1)

    def detect(self, sy0, f, ydD, c):
        """Int dz Sum_up w exp(-c z / |mu|) mu_s [P_0 W f](z, mu): light emitted upwards at its last collision that
        leaves without another one (no phase on the exit leg). f, ydD from a solve with the m = 0 modes sy0. With the
        static backdrop the emission below D is that of the decaying modes (exact for the flow sources, which end
        at D; for the beam source it neglects the first collisions below D)."""
        N = self.N
        PWu = (self.kernel(0) * self.wt[None, :])[N:]                 # rows of the up ordinates
        E = self.mus * (PWu[None] @ f)                                # (B, N, nz + 1)
        k = c[:, None] / self.mup[None, :]
        W = self._cellw(k, self.Cu) * np.exp(-k[:, :, None] * self.z[None, None, :-1])[..., None]
        out = np.einsum('i,binj,binj->b', self.wp, W, E[:, :, self.sidx])
        if self.bottom == 'static':                                   # emission below D: f = Vd yd(D) exp(-ld (z - D))
            T = self.mus * (PWu[None] @ sy0.V[:, :, :N])              # (B, N up, N modes)
            out = out + np.einsum('i,bi,bij,bj->b', self.wp, np.exp(-k * self.D),
                                  T / (k[:, :, None] + sy0.ld[:, None, :]), ydD)
        return out

    def detect_beam(self, c):
        """Single scattering: the first-collision source emitted upwards and leaving without another collision."""
        k = c[:, None] / self.mup[None, :]; qb = self.beam()[self.N:]
        g = 1.0 / (k + c[:, None])
        if self.bottom == 'matched': g = g * (-np.expm1(-(k + c[:, None]) * self.D))
        return self.mus * (g * (self.wp * qb)[None, :]).sum(1)

    def rows_dir(self, muo, pdf=None, nphi=48):
        """Rows of P_0 W for the emission into the upward directions with cosines muo (J,). pdf (the phase function per
        steradian on phasefn._TH): for light travelling downwards before the collision, the exact phase function,
        averaged over the azimuth, in place of the Legendre series. The truncated series rings at single angles (for
        blood at 180 degrees: 0.81 of the exact value at N = 96), which the forward-peaked light meets when it is
        scattered back into one direction; at these backward angles the forward peak removed by delta-M has no
        weight, so the exact function divided by 1 - f is the scaled one. Upward light keeps the series."""
        PW = ((ylm(0, self.L, -muo) * self.gl) @ ylm(0, self.L, self.mu).T) * self.wt[None, :]
        if pdf is not None:
            cph = np.cos(math.pi * (np.arange(nphi) + 0.5) / nphi)
            ct = (-muo[:, None, None] * self.mup[None, :, None]
                  + (np.sqrt(1 - muo ** 2)[:, None, None] * np.sqrt(1 - self.mup ** 2)[None, :, None]) * cph[None, None, :])
            PW[:, :self.N] = phase_mu(pdf, ct).mean(-1) / (1 - self.fdm) * self.wp[None, :]
        return PW

    def detect_dir(self, sy0, f, ydD, c, muo, pdf=None):
        """As detect, resolved in the exit direction: per unit direction cosine, at the cosines muo (J,) of the exit
        direction with the normal (0 < muo <= 1, any values; azimuthal mean), so that Sum_up w detect_dir(mu_up) =
        detect (with pdf=None; pdf: see rows_dir). Returns (B, J)."""
        N = self.N
        PWo = self.rows_dir(muo, pdf)
        E = self.mus * (PWo[None] @ f)                                # (B, J, nz + 1)
        k = c[:, None] / muo[None, :]
        W = self._cellw(k, self.Cu) * np.exp(-k[:, :, None] * self.z[None, None, :-1])[..., None]
        out = np.einsum('binj,binj->bi', W, E[:, :, self.sidx])
        if self.bottom == 'static':
            T = self.mus * (PWo[None] @ sy0.V[:, :, :N])
            out = out + np.exp(-k * self.D) * np.einsum('bij,bj->bi', T / (k[:, :, None] + sy0.ld[:, None, :]), ydD)
        return out

    def detect_beam_dir(self, c, muo, pback=None):
        """Single scattering into the exit directions muo, per unit direction cosine. pback: the exact phase function
        at cos(theta) = -muo (phase_mu) in place of the truncated Legendre series, which rings at single angles; the
        collimated beam is the one source over which it is not averaged."""
        k = c[:, None] / muo[None, :]
        qb = (ylm(0, self.L, -muo) * self.gl) @ self.Y1 if pback is None else np.asarray(pback, float) / (1 - self.fdm)
        g = 1.0 / (k + c[:, None])
        if self.bottom == 'matched': g = g * (-np.expm1(-(k + c[:, None]) * self.D))
        return self.mus * g * qb[None, :]

    # ------------------------------------------------------------------ moments
    def moments(self, p, vp, order=4, k0=K0, fields=False, cuts=None, muo=None, pdf=None):
        """Laplace transforms (path length l -> p, array) of G0(l) = detected light per unit path length and incident
        photon, and of M2 = G0 <Omega^2>, M4 = G0 <Omega^4> for the shear rate vp = dv/dz at the nodes (1/s).
        Returns a dict: G0 (flux at the top), G0x (the same from the last collisions: a check), M2x / M4x (exit leg
        without phase, as the slab MC), M2i / M4i (exit leg included); with cuts (node indices) also the depth
        density of M2x integrated between the cuts, 'late' and 'early' (see density); with muo (direction cosines of
        exit directions, array) also G0d, M2d, M4d (B, len(muo)): the same per unit direction cosine at muo, exit leg
        without phase (detect_dir). pdf (phase function per steradian on phasefn._TH): the exact phase function for
        the backward scattering into muo (rows_dir, detect_beam_dir); needed for strongly forward-peaked media."""
        p = np.atleast_1d(np.asarray(p, complex)); c = self.mus + p; B = len(p)
        s0, s1 = self.modes(p, 0), self.modes(p, 1)
        src = -k0 * (np.asarray(vp, float)[None, :] * self.a[:, None])[None]          # (1, 2N, nz + 1)
        qb = np.broadcast_to((self.mus * self.beam())[None, :, None], (B, 2 * self.N, 1))
        f0, y0 = self.solve_exp(s0, qb, c[:, None])
        out = {'G0': self.flux_top(f0), 'G0x': self.detect(s0, f0, y0, c) + self.detect_beam(c)}
        f1, _ = self.solve_grid(s1, src * f0)
        f20, y20 = self.solve_grid(s0, src * f1)
        out['M2x'] = self.detect(s0, f20, y20, c); out['M2i'] = self.flux_top(f20)
        if muo is not None:
            muo = np.atleast_1d(np.asarray(muo, float))
            pback = None if pdf is None else phase_mu(pdf, -muo)
            out['G0d'] = self.detect_dir(s0, f0, y0, c, muo, pdf) + self.detect_beam_dir(c, muo, pback)
            out['M2d'] = self.detect_dir(s0, f20, y20, c, muo, pdf)
        if cuts is not None:
            psi = self.adjoint0(s0, c)
            pt, _ = self.solve_grid(s1, (src * psi)[:, self.flip]); wa = self.wt[None, :, None] * src
            for k, C in (('late', (wa * psi * f1).sum(1)), ('early', (wa * pt[:, self.flip] * f0).sum(1))):
                cum = np.concatenate([np.zeros((B, 1)), np.cumsum((C[:, self.sidx] * self.wz).sum(-1), 1)], 1)
                out[k] = np.diff(cum[:, cuts], axis=1)
        if order >= 4:
            f22, _ = self.solve_grid(self.modes(p, 2), src * f1)
            f31, _ = self.solve_grid(s1, 3 * src * (f20 + 0.5 * f22))
            f40, y40 = self.solve_grid(s0, 2 * src * f31)
            out['M4x'] = self.detect(s0, f40, y40, c); out['M4i'] = self.flux_top(f40)
            if muo is not None: out['M4d'] = self.detect_dir(s0, f40, y40, c, muo, pdf)
        if fields:
            out['f0'], out['f1'], out['f20'] = f0, f1, f20
        return out

    # ------------------------------------------------------------------ adjoint: where the phase is accumulated
    def adjoint0(self, s0, c):
        """psi(z, mu): detected fraction (exit leg after a last collision, as detect) of light in flight at depth z
        in direction mu, before its next collision; psi = G_0^+ d with d = mu_s P_0 W exp(-c z / |mu_up|). The adjoint
        of the transport operator is the operator itself with mu -> -mu."""
        N = self.N; B = len(c)
        qv = self.mus * (self.kernel(0) * self.wt[None, :])[:, N:][self.flip]                # (2N, N exponentials)
        pt, _ = self.solve_exp(s0, np.broadcast_to(qv[None], (B, 2 * N, N)), c[:, None] / self.mup[None, :])
        return pt[:, self.flip]

    def density(self, p, vp, k0=K0, cuts=None):
        """Depth density of the second moment (detection x): M2x = Int C(z) dz with C = (C_late + C_early) / 2, where
        C(z) dz = G0 <Omega dOmega(z)>, dOmega(z) the part of a path's Doppler frequency accumulated in dz at z.
        C_late = -K0 v' Sum w a psi f_1 (the later of two phase increments at z), C_early = -K0 v' Sum w a psi_1 f_0
        (the earlier one), psi_1 = G_1^+ (-K0 v' a psi); each integrates to M2x (a check against moments()).
        Returns G0, M2x (direct), and C_late, C_early at the nodes, or their integrals between the nodes cuts."""
        p = np.atleast_1d(np.asarray(p, complex)); c = self.mus + p; B = len(p)
        s0, s1 = self.modes(p, 0), self.modes(p, 1)
        src = -k0 * (np.asarray(vp, float)[None, :] * self.a[:, None])[None]
        qb = np.broadcast_to((self.mus * self.beam())[None, :, None], (B, 2 * self.N, 1))
        f0, _ = self.solve_exp(s0, qb, c[:, None])
        f1, _ = self.solve_grid(s1, src * f0)
        f20, y20 = self.solve_grid(s0, src * f1)
        psi = self.adjoint0(s0, c)
        pt, _ = self.solve_grid(s1, (src * psi)[:, self.flip]); psi1 = pt[:, self.flip]
        wa = self.wt[None, :, None] * src
        Cl = (wa * psi * f1).sum(1); Ce = (wa * psi1 * f0).sum(1)
        out = {'G0': self.flux_top(f0), 'M2x': self.detect(s0, f20, y20, c)}
        if cuts is None:
            out['late'], out['early'] = Cl, Ce
        else:
            for k, C in (('late', Cl), ('early', Ce)):
                cum = np.concatenate([np.zeros((B, 1)), np.cumsum((C[:, self.sidx] * self.wz).sum(-1), 1)], 1)
                out[k] = np.diff(cum[:, cuts], axis=1)
        return out

    def kernel_basis(self, p, dB, k0=K0):
        """Kernel of the second moment in a basis of the profile, v(z) = Sum_k c_k B_k(z): M2x = c^T K c with
        K_kl = K0^2 Int dz B_k' Sum w a psi G_1 (B_l' a f_0), symmetrised. dB (nbasis, nz + 1): dB_k/dz at the
        nodes. Returns G0 and K (B, nbasis, nbasis); independent of the profile, one m = 1 solve per basis function."""
        p = np.atleast_1d(np.asarray(p, complex)); c = self.mus + p; B = len(p); nbf = len(dB)
        s0, s1 = self.modes(p, 0), self.modes(p, 1)
        qb = np.broadcast_to((self.mus * self.beam())[None, :, None], (B, 2 * self.N, 1))
        f0, _ = self.solve_exp(s0, qb, c[:, None]); psi = self.adjoint0(s0, c)
        K = np.empty((B, nbf, nbf), complex)
        for l in range(nbf):
            f1, _ = self.solve_grid(s1, (dB[l][None, :] * self.a[:, None])[None] * f0)
            g = ((self.wt * self.a)[None, :, None] * psi * f1).sum(1)                       # (B, nz + 1)
            K[:, :, l] = k0 ** 2 * self.zint(dB[None, :, :] * g[:, None, :])
        return {'G0': self.flux_top(f0), 'K': 0.5 * (K + K.transpose(0, 2, 1))}


# ---------------------------------------------------------------------- path length
def pgrid(T, s, cut=1e-10):
    """Bromwich line for path lengths 0..T/2: p_k = sigma + i k dw, dw = 2 pi / T, sigma = 12 / T (images of the
    period T damped by exp(-12)); Gaussian window exp(-(w s)^2 / 2) down to cut. Returns p, window."""
    dw = 2 * math.pi / T; K = int(math.ceil(math.sqrt(-2 * math.log(cut)) / (s * dw)))
    w = dw * np.arange(K + 1)
    return 12.0 / T + 1j * w, np.exp(-0.5 * (w * s) ** 2)


def to_path(Fh, win, T, nfft=None):
    """F(l) on l_j = j T / nfft from Fh at pgrid's p; F(l) exp(-sigma l) is smoothed by the Gaussian of the window.
    Returns l, F."""
    K = len(Fh) - 1; nfft = nfft or 4 * (K + 1)
    X = np.zeros(nfft // 2 + 1, complex); X[:K + 1] = np.asarray(Fh) * win
    l = np.arange(nfft) * T / nfft
    return l, nfft / T * np.fft.irfft(X, n=nfft) * np.exp(12.0 / T * l)


def run_moments(M, vp, T=24000.0, s=40.0, batch=8, order=4, log=None):
    """All of moments() on pgrid(T, s). Returns p, window, dict of arrays over p."""
    p, win = pgrid(T, s); acc = {}
    for b0 in range(0, len(p), batch):
        o = M.moments(p[b0:b0 + batch], vp, order=order)
        for k, v in o.items(): acc.setdefault(k, []).append(v)
        if log and (b0 // batch) % 10 == 0: log(f'   p {b0 + batch} / {len(p)}')
    return p, win, {k: np.concatenate(v) for k, v in acc.items()}
