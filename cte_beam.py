"""Correlation transfer in the slab at a transverse wavenumber: the lateral selection by the beam, without chains
(CPU; Claude, 4 Dec 2026). Models doc section 12b, route 3. First attempt, matched backdrop only.

cte_slab.py solves the laterally integrated problem. A beam selects light by its lateral position: an illuminating and
a detecting Gaussian mode of 1/e^2 intensity radius w, both along z, weight a path by W = exp(-rho^2 / w^2), rho the
lateral distance between entry and return (for exit along z: the position of the last collision). In the transverse
Fourier variable (f(rho) = Int d2k / (2 pi)^2 exp(i k.rho) fh(k)) this is
    Int d2rho W(rho) G(rho) = Int_0^inf exp(-u) <Gh>(k = 2 sqrt(u) / w) du,
<.> the mean over the direction of k: all wavenumbers up to a few times 2 / w, not only k = 0.

Equation at wavenumber k. The streaming operator gains the lateral term:
    (mu d/dz + c + i k sin(theta) cos(phi')) f = mu_s Int p f' + Q,      c = mu_s + p,
phi' the azimuth of the direction counted from the direction of k. It couples the azimuthal orders m and m +- 1; the
scattering stays diagonal in m. With f = Sum_m f_m cos(m phi') (even sector, m = 0..M) or Sum_m f_m sin(m phi') (odd
sector, m = 1..M), truncated at M (f_(M+1) = 0), the orders are stacked into one discrete-ordinate system of
(M + 1) * 2N (or M * 2N) unknowns, which is solved exactly in z by its eigenmodes with the routines of SlabCTE.
Flow along x at the angle phi_k from k: the phase rate is -K0 v'(z) mu sin(theta) cos(phi' + phi_k). The second
moment is quadratic in the flow direction, so M2(phi_k) = A + B cos^2(phi_k), and its mean over the direction of k is
(M2_par + M2_perp) / 2: flow along k (multiplication by cos(phi'): the even sector throughout) and flow across k
(multiplication by sin(phi'): even -> odd -> even). The beam enters along z (order 0, no lateral phase), so the source
does not depend on k.

Detection. Light leaving along z comes from the order 0 of the field at its last collision, and the exit leg has no
lateral displacement: SlabCTE.detect_dir on the order-0 block. The same holds for the light of all exit directions
(or of a cone about z) if the lateral weight is taken at the position of the last collision, which is what
cte_slab_mc.py --wlat tallies: SlabCTE.detect / detect_dir on the order-0 block (exit leg without phase).

Checks: test_cte_beam.py (k = 0 against SlabCTE; unscattered flights against Bessel functions; orders M).
"""
import copy, math
import numpy as np
from cte_slab import SlabCTE, Modes, phase_mu, K0


def couplings(M):
    """Multiplication by cos(phi') and sin(phi') in the truncated azimuthal series. Returns
    Cc (M+1, M+1): cos series -> cos series;  Cs (M, M): sin series -> sin series (multiplication by cos(phi'));
    Sce (M, M+1): cos series -> sin series;   Ssc (M+1, M): sin series -> cos series (multiplication by sin(phi')).
    Row = order out, column = order in; the sin series starts at m = 1 (index m - 1)."""
    Cc = np.zeros((M + 1, M + 1)); Cs = np.zeros((M, M)); Sce = np.zeros((M, M + 1)); Ssc = np.zeros((M + 1, M))
    for m in range(M + 1):
        if m + 1 <= M:
            Cc[m + 1, m] = 1.0 if m == 0 else 0.5                    # cos(phi) cos(m phi) -> cos((m + 1) phi)
            Sce[m, m] = 1.0 if m == 0 else 0.5                       # sin(phi) cos(m phi) -> sin((m + 1) phi)
        if m >= 1:
            Cc[m - 1, m] = 0.5                                       # -> cos((m - 1) phi)
            Ssc[m - 1, m - 1] = 0.5                                  # sin(phi) sin(m phi) -> cos((m - 1) phi) / 2
            if m + 1 <= M:
                Cs[m, m - 1] = 0.5; Ssc[m + 1, m - 1] = -0.5         # -> sin((m + 1) phi) / 2, -cos((m + 1) phi) / 2
            if m >= 2:
                Cs[m - 2, m - 1] = 0.5; Sce[m - 2, m] = -0.5         # -> sin((m - 1) phi) / 2, -sin((m - 1) phi) / 2
    return Cc, Cs, Sce, Ssc


class BeamCTE:
    def __init__(self, base, M):
        """base: a SlabCTE (matched backdrop); M: highest azimuthal order kept."""
        assert base.bottom == 'matched', 'first attempt: matched backdrop only'
        assert M >= 2 and (M <= base.L or not base.scatter)
        self.b, self.M = base, M; N0 = base.N
        self.Cc, self.Cs, self.Sce, self.Ssc = couplings(M)
        self.sin = np.sqrt(1 - base.mu ** 2)                          # sin(theta) at the 2N ordinates
        self.sec = {}
        for par, ms in (('e', list(range(M + 1))), ('o', list(range(1, M + 1)))):
            nm = len(ms); big = copy.copy(base); big.N = N0 * nm      # the stacked system: all down ordinates first
            big.mu = np.r_[np.tile(base.mup, nm), -np.tile(base.mup, nm)]
            self.sec[par] = (big, ms)

    def ix(self, a, nm):
        """Indices in the stacked vector of the block a (order ms[a]), in the order of base.mu (down, up)."""
        N0 = self.b.N; j = np.arange(N0)
        return np.r_[a * N0 + j, nm * N0 + a * N0 + j]

    def modes(self, p, kq, par):
        """Eigenmodes of the stacked system of sector par ('e', 'o') at the Laplace variables p (B,) and wavenumber kq."""
        b = self.b; big, ms = self.sec[par]; nm = len(ms); n = 2 * big.N; Nb = big.N
        p = np.atleast_1d(np.asarray(p, complex)); c = b.mus + p
        C = self.Cc if par == 'e' else self.Cs
        X = np.zeros((n, n), complex)
        for a, m in enumerate(ms):
            ia = self.ix(a, nm)
            if b.scatter: X[np.ix_(ia, ia)] -= b.mus * b.kernel(m) * b.wt[None, :]
            for a2 in range(nm):
                if C[a, a2] != 0.0: X[ia, self.ix(a2, nm)] += 1j * kq * C[a, a2] * self.sin
        A = (c[:, None, None] * np.eye(n)[None] + X[None]) / big.mu[None, :, None]
        lam, V = np.linalg.eig(A)
        o = np.argsort(-lam.real, axis=1)
        lam = np.take_along_axis(lam, o, 1); V = np.take_along_axis(V, o[:, None, :], 2)
        assert np.all(lam[:, Nb - 1].real > 0) and np.all(lam[:, Nb].real < 0), 'eigenvalues do not split half / half'
        return Modes(lam[:, :Nb], -lam[:, Nb:], V, np.linalg.inv(V))

    def mult(self, F, C, src):
        """Source of the next moment: (C F) src, F (B, 2 nm_in N, nz + 1) stacked, C (nm_out, nm_in), src (2N, nz + 1)."""
        N0 = self.b.N; B = F.shape[0]; nz1 = F.shape[-1]
        G = np.einsum('ab,xhbjz->xhajz', C, F.reshape(B, 2, C.shape[1], N0, nz1)) * src.reshape(2, 1, N0, nz1)[None]
        return G.reshape(B, 2 * C.shape[0] * N0, nz1)

    def order0(self, F):
        """The order-0 block of an even-sector field, in the layout of base (B, 2N, nz + 1)."""
        N0 = self.b.N; B = F.shape[0]
        return F.reshape(B, 2, self.M + 1, N0, F.shape[-1])[:, :, 0].reshape(B, 2 * N0, F.shape[-1])

    def moments(self, p, kq, vp, k0=K0, muo=None, pdf=None, fields=False):
        """At the Laplace variables p (B,) and the transverse wavenumber kq (1/um): G0x (light of all exit directions,
        lateral position taken at the last collision), M2par / M2perp (G0 <Omega^2> for flow along and across k,
        exit leg without phase); with muo the same per unit direction cosine at the exit cosines muo: G0d, M2dpar,
        M2dperp (B, len(muo)); muo = 1: exit along z. The mean over the direction of k is (par + perp) / 2."""
        b = self.b; p = np.atleast_1d(np.asarray(p, complex)); c = b.mus + p; B = len(p)
        bigE, msE = self.sec['e']; bigO, msO = self.sec['o']
        sE = self.modes(p, kq, 'e')
        qb = np.zeros((B, 2 * bigE.N, 1), complex); qb[:, self.ix(0, len(msE)), 0] = b.mus * b.beam()
        F0, _ = bigE.solve_exp(sE, qb, c[:, None])
        src = -k0 * np.asarray(vp, float)[None, :] * b.a[:, None]                     # (2N, nz + 1)
        F1, _ = bigE.solve_grid(sE, self.mult(F0, self.Cc, src))                     # flow along k
        F2p, _ = bigE.solve_grid(sE, 2 * self.mult(F1, self.Cc, src))
        sO = self.modes(p, kq, 'o')
        F1s, _ = bigO.solve_grid(sO, self.mult(F0, self.Sce, src))                   # flow across k
        F2s, _ = bigE.solve_grid(sE, 2 * self.mult(F1s, self.Ssc, src))
        f0, f2p, f2s = self.order0(F0), self.order0(F2p), self.order0(F2s)
        out = {'G0x': b.detect(None, f0, None, c) + b.detect_beam(c),
               'M2par': b.detect(None, f2p, None, c), 'M2perp': b.detect(None, f2s, None, c)}
        if muo is not None:
            muo = np.atleast_1d(np.asarray(muo, float)); pback = None if pdf is None else phase_mu(pdf, -muo)
            out['G0d'] = b.detect_dir(None, f0, None, c, muo, pdf) + b.detect_beam_dir(c, muo, pback)
            out['M2dpar'] = b.detect_dir(None, f2p, None, c, muo, pdf)
            out['M2dperp'] = b.detect_dir(None, f2s, None, c, muo, pdf)
        if fields: out['F0'], out['F1'], out['F1s'] = F0, F1, F1s
        return out


def lateral_weight(kk, G, w, tail=True):
    """Int d2rho exp(-rho^2 / w^2) G(rho) = Int_0^inf exp(-u) Gh(2 sqrt(u) / w) du from Gh on the wavenumbers kk
    (increasing, kk[0] = 0; G with the wavenumber on the first axis; Gh even in k). Cubic spline in k with zero slope at
    k = 0; beyond kk[-1] Gh is taken constant (tail=True: as light that returns on the axis would give) or zero.
    Returns the integral and the weight exp(-u) at the last wavenumber (how much the range cuts off)."""
    from scipy.interpolate import CubicSpline
    kk = np.asarray(kk, float); G = np.asarray(G)
    sp = CubicSpline(kk, G, axis=0, bc_type=((1, np.zeros(G.shape[1:], G.dtype)), 'not-a-knot'))
    umax = (kk[-1] * w / 2) ** 2
    x, wx = np.polynomial.legendre.leggauss(240)                      # in t = sqrt(u): u = t^2, du = 2 t dt
    t = 0.5 * math.sqrt(umax) * (x + 1); wt = 0.5 * math.sqrt(umax) * wx * 2 * t * np.exp(-t * t)
    out = np.tensordot(wt, sp(2 * t / w), axes=(0, 0))
    if tail: out = out + math.exp(-umax) * G[-1]
    return out, math.exp(-umax)
