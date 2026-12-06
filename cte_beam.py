"""Correlation transfer in the slab at a transverse wavenumber: the lateral selection by the beam, without chains
(CPU; Claude, 4-5 Dec 2026). Models doc section 12b, route 3.

cte_slab.py solves the laterally integrated problem. A beam selects light by its lateral position: an illuminating and
a detecting Gaussian mode of 1/e^2 intensity radius w, both along z, weight a path by W = exp(-rho^2 / w^2), rho the
lateral distance between entry and return (for exit along z: the position of the last collision). In the transverse
Fourier variable (f(rho) = Int d2k / (2 pi)^2 exp(i k.rho) fh(k)) this is
    Int d2rho W(rho) G(rho) = Int_0^inf exp(-u) <Gh>(k = 2 sqrt(u) / w) du,
<.> the mean over the direction of k: all wavenumbers up to a few times 1 / w, not only k = 0.

Equation at wavenumber k. The streaming operator gains the lateral term:
    (mu d/dz + c + i k sin(theta) cos(phi')) f = mu_s Int p f' + Q,      c = mu_s + p,
phi' the azimuth of the direction counted from the direction of k. It couples the azimuthal orders m and m +- 1; the
scattering stays diagonal in m. With f = Sum_m f_m cos(m phi') (even sector, m = 0..M) or Sum_m f_m sin(m phi') (odd
sector, m = 1..M), truncated at M (f_(M+1) = 0), the orders are stacked into one discrete-ordinate system of
(M + 1) * 2N (or M * 2N) unknowns, which is solved exactly in z by its eigenmodes with the routines of SlabCTE.

Half-size eigenproblem. With the ordinates ordered (down, up) the system matrix is A = [[a, b], [-b, -a]] (the kernels
and the lateral term are unchanged by mu -> -mu), so (a - b)(a + b) s = lam^2 s with s = u + v the sum of the two
halves of an eigenvector, d = u - v = (a + b) s / lam, and the mode -lam is the mirror image (v, u). The eigenvector
matrix is V = [[P, Q], [Q, P]], P = (S + D) / 2, Q = (S - D) / 2; its inverse and the boundary conditions at the two
faces reduce to matrices of half the size as well (class _Stack). `half=False` keeps the direct decomposition (check).

Flow along x at the angle phi_k from k: the phase rate is -K0 v'(z) mu sin(theta) cos(phi' + phi_k), a multiplication
by cos(phi') (within a sector) and sin(phi') (between the sectors). The moments of the Doppler frequency follow from
F_n = G n [rate F_(n-1)] (G the transport solve). M2 is quadratic in the flow direction, so its mean over the
direction of k is (M2(0) + M2(90)) / 2; M4 is quartic: M4(0) / 4 + M4(90) / 4 + M4(45) / 2. The beam enters along z
(order 0, no lateral phase), so the source does not depend on k.

Detection. Light leaving along z comes from the order 0 of the field at its last collision, and the exit leg has no
lateral displacement: SlabCTE.detect_dir on the order-0 block. The same holds for the light of all exit directions
(or of a cone about z) if the lateral weight is taken at the position of the last collision, which is what
cte_slab_mc.py --wlat tallies: SlabCTE.detect / detect_dir on the order-0 block (exit leg without phase).

The eigenmodes depend on the medium, p and k only: `moments` takes several flow profiles at once, and `fresh` copies
of the modes serve another channel depth or backdrop of the same medium (BeamCTE of another SlabCTE, `modes=`).

Checks: test_cte_beam.py (k = 0 against SlabCTE; unscattered flights against Bessel functions; orders M; half-size
against the direct decomposition; static backdrop and fourth moment at k = 0).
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


def fresh(sy):
    """Copy of a set of modes without the caches that depend on the grid and the backdrop."""
    o = Modes(sy.ld, sy.ku, sy.V, sy.Vinv); o.P, o.Q, o.bc = getattr(sy, 'P', None), getattr(sy, 'Q', None), None
    return o


class _Stack(SlabCTE):
    """SlabCTE on the stacked ordinates; boundary conditions with the half-size blocks V = [[P, Q], [Q, P]]."""
    def _hom(self, sy, yd, yu):
        if getattr(sy, 'P', None) is None: return SlabCTE._hom(self, sy, yd, yu)
        P, Q = sy.P, sy.Q
        if getattr(sy, 'bc', None) is None:
            if self.bottom == 'static': sy.bc = (np.linalg.inv(P),)
            else:
                QE = Q * np.exp(-sy.ld * self.D)[:, None, :]
                sy.bc = (np.linalg.inv(P + QE), np.linalg.inv(P - QE))
        if self.bottom == 'static':
            a = -(sy.bc[0] @ (Q @ yu[:, :, :1]))[:, :, 0]
            yd = yd + a[:, :, None] * np.exp(-sy.ld[:, :, None] * self.z[None, None, :])
        else:
            r1 = -(Q @ yu[:, :, :1]); r2 = -(Q @ yd[:, :, -1:])
            sp = (sy.bc[0] @ (r1 + r2))[:, :, 0]; sm = (sy.bc[1] @ (r1 - r2))[:, :, 0]
            yd = yd + (0.5 * (sp + sm))[:, :, None] * np.exp(-sy.ld[:, :, None] * self.z[None, None, :])
            yu = yu + (0.5 * (sp - sm))[:, :, None] * np.exp(-sy.ku[:, :, None] * (self.D - self.z)[None, None, :])
        return yd, yu

    def _close(self, sy, yd, yu):
        if getattr(sy, 'P', None) is None: return SlabCTE._close(self, sy, yd, yu)
        P, Q = sy.P, sy.Q; yd, yu = self._hom(sy, yd, yu)
        f = np.concatenate([P @ yd + Q @ yu, Q @ yd + P @ yu], 1)
        return f, yd[:, :, -1]


class BeamCTE:
    def __init__(self, base, M, half=True):
        """base: a SlabCTE (matched or static backdrop); M: highest azimuthal order kept; half: half-size eigenproblem."""
        assert M >= 2 and (M <= base.L or not base.scatter)
        self.b, self.M, self.half = base, M, half; N0 = base.N
        self.bm = copy.copy(base); self.bm.bottom = 'matched'         # detection inside the slab
        self.Cc, self.Cs, self.Sce, self.Ssc = couplings(M)
        self.sin = np.sqrt(1 - base.mu ** 2)                          # sin(theta) at the 2N ordinates
        self.sec = {}
        for par, ms in (('e', list(range(M + 1))), ('o', list(range(1, M + 1)))):
            nm = len(ms); big = copy.copy(base); big.__class__ = _Stack; big.N = N0 * nm   # all down ordinates first
            big.mu = np.r_[np.tile(base.mup, nm), -np.tile(base.mup, nm)]
            self.sec[par] = (big, ms)

    def ix(self, a, nm):
        """Indices in the stacked vector of the block a (order ms[a]), in the order of base.mu (down, up)."""
        N0 = self.b.N; j = np.arange(N0)
        return np.r_[a * N0 + j, nm * N0 + a * N0 + j]

    def _blocks(self, kq, par):
        """Down-down and down-up blocks of X = i k K - mu_s P W (the up rows are their mirror images)."""
        b = self.b; big, ms = self.sec[par]; nm = len(ms); N0 = b.N; Nb = big.N
        C = self.Cc if par == 'e' else self.Cs
        E = np.zeros((Nb, Nb), complex); F = np.zeros((Nb, Nb), complex); j = np.arange(N0)
        for a, m in enumerate(ms):
            if b.scatter:
                PW = b.kernel(m) * b.wt[None, :]
                assert np.allclose(PW[N0:, N0:], PW[:N0, :N0], rtol=0, atol=1e-12 * abs(PW).max()) and \
                    np.allclose(PW[N0:, :N0], PW[:N0, N0:], rtol=0, atol=1e-12 * abs(PW).max())
                E[a * N0:(a + 1) * N0, a * N0:(a + 1) * N0] -= b.mus * PW[:N0, :N0]
                F[a * N0:(a + 1) * N0, a * N0:(a + 1) * N0] -= b.mus * PW[:N0, N0:]
            for a2 in range(nm):
                if C[a, a2] != 0.0: E[a * N0 + j, a2 * N0 + j] += 1j * kq * C[a, a2] * self.sin[:N0]
        return E, F

    def modes(self, p, kq, par):
        """Eigenmodes of the stacked system of sector par ('e', 'o') at the Laplace variables p (B,) and wavenumber kq."""
        b = self.b; big, ms = self.sec[par]; Nb = big.N; n = 2 * Nb
        p = np.atleast_1d(np.asarray(p, complex)); c = b.mus + p; B = len(p)
        E, F = self._blocks(kq, par); mup = big.mu[:Nb]
        if not self.half:
            X = np.block([[E, F], [F, E]])
            A = (c[:, None, None] * np.eye(n)[None] + X[None]) / big.mu[None, :, None]
            lam, V = np.linalg.eig(A)
            o = np.argsort(-lam.real, axis=1)
            lam = np.take_along_axis(lam, o, 1); V = np.take_along_axis(V, o[:, None, :], 2)
            assert np.all(lam[:, Nb - 1].real > 0) and np.all(lam[:, Nb].real < 0), 'eigenvalues do not split half / half'
            return fresh(Modes(lam[:, :Nb], -lam[:, Nb:], V, np.linalg.inv(V)))
        a = (c[:, None, None] * np.eye(Nb)[None] + E[None]) / mup[None, :, None]; bb = (F / mup[:, None])[None]
        apb = a + bb
        l2, S = np.linalg.eig((a - bb) @ apb)
        lam = np.sqrt(l2)                                             # principal root: Re lam >= 0
        assert np.all(lam.real > 1e-9 * abs(lam)), 'an eigenvalue on the imaginary axis'
        D = (apb @ S) / lam[:, None, :]
        P = 0.5 * (S + D); Q = 0.5 * (S - D)
        Si = np.linalg.inv(S); Di = np.linalg.inv(D); Pi = 0.5 * (Si + Di); Qi = 0.5 * (Si - Di)
        sy = Modes(lam, lam, np.concatenate([np.concatenate([P, Q], 2), np.concatenate([Q, P], 2)], 1),
                   np.concatenate([np.concatenate([Pi, Qi], 2), np.concatenate([Qi, Pi], 2)], 1))
        sy.P, sy.Q, sy.bc = P, Q, None
        return sy

    def cmul(self, F, C):
        """C F over the azimuthal orders: F (B, 2 nm_in N, nz + 1) stacked, C (nm_out, nm_in) -> (B, 2, nm_out, N, nz + 1)."""
        N0 = self.b.N; B = F.shape[0]; nz1 = F.shape[-1]
        return np.einsum('ab,xhbjz->xhajz', C, F.reshape(B, 2, C.shape[1], N0, nz1))

    def order0(self, F):
        """The order-0 block of an even-sector field, in the layout of base (B, 2N, nz + 1)."""
        N0 = self.b.N; B = F.shape[0]
        return F.reshape(B, 2, self.M + 1, N0, F.shape[-1])[:, :, 0].reshape(B, 2 * N0, F.shape[-1])

    def _detect(self, sE, F, yD, c, muo, pdf, beam=False):
        """Detected part of an even-sector field F with the mode amplitudes yD at z = D: all exit directions (B,) and
        per unit direction cosine at muo (B, J) or None. beam: add the single scattering of the beam."""
        b = self.b; N0 = b.N; Nb = self.sec['e'][0].N; f = self.order0(F); static = b.bottom == 'static'
        g = self.bm.detect(None, f, None, c); gd = None
        if static:                                                    # emission below D: the decaying modes, order-0 rows
            V0 = sE.V[:, self.ix(0, self.M + 1), :Nb]
            k = c[:, None] / b.mup[None, :]
            T = b.mus * (((b.kernel(0) * b.wt[None, :])[N0:])[None] @ V0)
            g = g + np.einsum('i,bi,bij,bj->b', b.wp, np.exp(-k * b.D), T / (k[:, :, None] + sE.ld[:, None, :]), yD)
        if beam: g = g + b.detect_beam(c)
        if muo is not None:
            gd = self.bm.detect_dir(None, f, None, c, muo, pdf)
            if static:
                k = c[:, None] / muo[None, :]
                T = b.mus * (b.rows_dir(muo, pdf)[None] @ V0)
                gd = gd + np.exp(-k * b.D) * np.einsum('bij,bj->bi', T / (k[:, :, None] + sE.ld[:, None, :]), yD)
            if beam: gd = gd + b.detect_beam_dir(c, muo, None if pdf is None else phase_mu(pdf, -muo))
        return g, gd

    def _hier(self, sE, sO, F0, src, cs, order):
        """Moments 2 (and 4) for flow at the angle with cos, sin = cs from k: F_n = G n [rate F_(n-1)], even and odd
        parts kept apart. Returns {n: (even field, its amplitudes at D)} for n = 2 (, 4)."""
        bigE = self.sec['e'][0]; bigO = self.sec['o'][0]; cphi, sphi = cs; Fe, Fo = F0, None; out = {}
        B = F0.shape[0]; nz1 = F0.shape[-1]; N0 = self.b.N; s4 = src.reshape(2, 1, N0, nz1)[None]
        for n in range(1, order + 1):
            qe = qo = None
            if Fe is not None and cphi != 0.0: qe = cphi * self.cmul(Fe, self.Cc)
            if Fo is not None and sphi != 0.0: qe = sphi * self.cmul(Fo, self.Ssc) + (0 if qe is None else qe)
            if n < order:                                             # the last moment needs the even part only
                if Fo is not None and cphi != 0.0: qo = cphi * self.cmul(Fo, self.Cs)
                if Fe is not None and sphi != 0.0: qo = sphi * self.cmul(Fe, self.Sce) + (0 if qo is None else qo)
            Fe = yD = Fo = None
            if qe is not None: Fe, yD = bigE.solve_grid(sE, (n * qe * s4).reshape(B, 2 * bigE.N, nz1))
            if qo is not None: Fo, _ = bigO.solve_grid(sO, (n * qo * s4).reshape(B, 2 * bigO.N, nz1))
            if n in (2, 4): out[n] = (Fe, yD)
        return out

    def moments(self, p, kq, vp, order=2, k0=K0, muo=None, pdf=None, modes=None, fields=False):
        """At the Laplace variables p (B,) and the transverse wavenumber kq (1/um), for the shear rate vp (nodes of
        base.z) or a list of them: G0x (light of all exit directions, lateral position taken at the last collision),
        M2par / M2perp (G0 <Omega^2> for flow along and across k, exit leg without phase), M2x their mean (the mean
        over the direction of k); with order 4 (int, or one per profile) M4x (mean over the direction of k); with muo
        the same per unit direction cosine at the exit cosines muo: G0d, M2dpar, M2dperp, M2d, M4d (.., B, len(muo));
        muo = 1: exit along z. A list of profiles gives a leading axis for all but G0x, G0d. modes: (even, odd) modes
        of this p, kq (from `modes`, of this object or `fresh` copies from one with the same medium, N and M)."""
        b = self.b; p = np.atleast_1d(np.asarray(p, complex)); c = b.mus + p; B = len(p)
        single = not isinstance(vp, (list, tuple)); vps = [vp] if single else list(vp)
        orders = [order] * len(vps) if np.isscalar(order) else list(order)
        if muo is not None: muo = np.atleast_1d(np.asarray(muo, float))
        bigE, msE = self.sec['e']
        sE, sO = modes if modes is not None else (self.modes(p, kq, 'e'), self.modes(p, kq, 'o'))
        qb = np.zeros((B, 2 * bigE.N, 1), complex); qb[:, self.ix(0, len(msE)), 0] = b.mus * b.beam()
        F0, y0 = bigE.solve_exp(sE, qb, c[:, None])
        out = {}; out['G0x'], gd = self._detect(sE, F0, y0, c, muo, pdf, beam=True)
        if muo is not None: out['G0d'] = gd
        acc = {}; r2 = math.sqrt(0.5)
        for v, od in zip(vps, orders):
            src = -k0 * np.asarray(v, float)[None, :] * b.a[:, None]                  # (2N, nz + 1)
            h0 = self._hier(sE, sO, F0, src, (1.0, 0.0), od); h9 = self._hier(sE, sO, F0, src, (0.0, 1.0), od)
            d0 = self._detect(sE, *h0[2], c, muo, pdf); d9 = self._detect(sE, *h9[2], c, muo, pdf)
            row = {'M2par': d0[0], 'M2perp': d9[0], 'M2x': 0.5 * (d0[0] + d9[0])}
            if muo is not None: row.update({'M2dpar': d0[1], 'M2dperp': d9[1], 'M2d': 0.5 * (d0[1] + d9[1])})
            if od >= 4:
                h4 = self._hier(sE, sO, F0, src, (r2, r2), 4)
                e0 = self._detect(sE, *h0[4], c, muo, pdf); e9 = self._detect(sE, *h9[4], c, muo, pdf); e4 = self._detect(sE, *h4[4], c, muo, pdf)
                row['M4x'] = 0.25 * (e0[0] + e9[0]) + 0.5 * e4[0]
                if muo is not None: row['M4d'] = 0.25 * (e0[1] + e9[1]) + 0.5 * e4[1]
            elif max(orders) >= 4:
                row['M4x'] = np.full(B, np.nan, complex)
                if muo is not None: row['M4d'] = np.full((B, len(muo)), np.nan, complex)
            for k, x in row.items(): acc.setdefault(k, []).append(x)
        for k, x in acc.items(): out[k] = x[0] if single else np.stack(x)
        if fields: out['F0'] = F0
        return out

    def kernel_basis(self, p, kq, HB, k0=K0, pdf=None, modes=None):
        """Kernel of the second moment for exit along z in a basis of the shear rate, v'(z) = Sum_l s_l HB_l(z) (HB
        (nh, nz + 1) at the nodes of base.z; smooth functions, e.g. cubic B-splines): M2dpar = s^T Kpar s, M2dperp =
        s^T Kperp s (as `moments` with muo = 1; their mean is the mean over the direction of k). Returns G0d (B,) (exit
        along z, single scattering included) and Kpar, Kperp (B, nh, nh), not symmetrised.

        Adjoint field. With L = diag(n_m w_i) (n_0 = 2, n_m = 1: the norm of cos(m phi') times the ordinate weight) the
        stacked operator X obeys X^T = L X L^-1, and the reflection J (mu -> -mu) leaves X unchanged, so the detected
        fraction psi of light in flight (G^T d, d the detection along z: mu_s p(. -> -z) exp(-c z) in the order 0) is
        psi = L J G [J L^-1 d]: a forward solve with a beam-like source. Then
            M2_kl = 2 Int dz (-K0 HB_k) psi^T a C F1_l,     F1_l = G [(-K0 HB_l) a C F0],
        C the multiplication by cos(phi') (flow along k, even sector) or by sin(phi') (flow across k, through the odd
        sector). HB_l is a scalar function of z, so Vinv (a C F0 / mu) and V^T (C^T a psi) are formed once and each
        basis function costs a recursion over the cells in the mode amplitudes only: the cost does not grow with nh
        beyond a few matrix products. The z integral of the pairing is the cubic rule of the grid (zint): the kernel
        differs from `moments` by the quadrature, not by rounding (test_cte_kernel.py)."""
        b = self.b; p = np.atleast_1d(np.asarray(p, complex)); c = b.mus + p; B = len(p); N0 = b.N
        HB = np.asarray(HB, float); nh = len(HB); nz1 = len(b.z); muo = np.array([1.0])
        bigE, msE = self.sec['e']; bigO, msO = self.sec['o']; nE, nO = len(msE), len(msO)
        sE, sO = modes if modes is not None else (self.modes(p, kq, 'e'), self.modes(p, kq, 'o'))
        qb = np.zeros((B, 2 * bigE.N, 1), complex); qb[:, self.ix(0, nE), 0] = b.mus * b.beam()
        F0, y0 = bigE.solve_exp(sE, qb, c[:, None])
        G0d = self._detect(sE, F0, y0, c, muo, pdf, beam=True)[1][:, 0]
        qa = np.zeros((B, 2 * bigE.N, 1), complex); qa[:, self.ix(0, nE), 0] = (b.mus * b.rows_dir(muo, pdf)[0] / b.wt)[b.flip]
        Phi, _ = bigE.solve_exp(sE, qa, c[:, None])
        nrm = np.r_[1.0, 0.5 * np.ones(self.M)]                       # n_m / n_0
        psi = Phi.reshape(B, 2, nE, N0, nz1)[:, ::-1] * nrm[None, None, :, None, None] * b.wp[None, None, None, :, None]
        a4 = b.a.reshape(2, 1, N0, 1)[None]                           # (1, 2, 1, N0, 1)
        out = {}
        for key, big, sy, Cin, Cout in (('Kpar', bigE, sE, self.Cc, self.Cc), ('Kperp', bigO, sO, self.Sce, self.Ssc)):
            Nb = big.N
            R = sy.Vinv @ ((self.cmul(F0, Cin) * a4).reshape(B, 2 * Nb, nz1) / big.mu[None, :, None])   # source of F1 per unit (-K0 HB)
            Tv = (np.einsum('ab,xhajz->xhbjz', Cout, psi) * a4).reshape(B, 2 * Nb, nz1)                # psi^T a C on the order of F1
            W = np.swapaxes(sy.V, 1, 2) @ Tv                           # on the mode amplitudes (B, 2 Nb, nz + 1)
            K = np.zeros((B, nh, nh), complex)
            for l in np.nonzero(np.abs(HB).max(1) > 0)[0]:               # functions that vanish on this slab: zero columns
                yd, yu = big._hom(sy, *big.amps_grid(sy, (-k0 * HB[l])[None, None, :] * R))
                g = (W[:, :Nb] * yd).sum(1) + (W[:, Nb:] * yu).sum(1)                                   # (B, nz + 1)
                K[:, :, l] = -2 * k0 * b.zint(HB[None, :, :] * g[:, None, :])
            out[key] = K
        out['G0d'] = G0d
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
