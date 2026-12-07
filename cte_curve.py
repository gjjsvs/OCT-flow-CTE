"""Correlation transfer at finite lag: the whole curve G(Z_g, tau), without chains and without a closure on the moments
(CPU; Claude, 7 Dec 2026). Models doc section 12b, seventh step.

A scatterer moving with v(z) along x turns the field correlation of a path into exp(i Omega tau), Omega the Doppler
frequency of the path. In the transport equation at the Laplace variable p and the transverse wavenumber k (cte_beam.py)
this is one more term of the streaming operator,
    (mu d/dz + c + i k sin(theta) cos(phi') - i tau R) F = mu_s Int p F' + Q,   R = -K0 v'(z) mu sin(theta) cos(phi' + phi_k),
because the phase exp(i K0 tau v(z) s_x) carried along a flight changes only through v'(z) (a uniform velocity drops out
with light in and out along z). With G the solution operator at tau = 0 and A = G R:
    F(tau) = (1 - i tau A)^-1 F0 = Sum_n (i tau)^n A^n F0,
whose terms are the moments of the Doppler frequency (detected part of A^n F0 = G0 <Omega^n> / n!, BeamCTE.moments).
The series itself is useless at large decorrelation (cancellation); the linear system is solved in the Krylov space of A
and F0 instead (Arnoldi, minimal residual), one space for all lags, with the residual as the convergence measure. Each
Krylov vector costs one transport solve with the eigenmodes of the medium, as each moment did.

The direction of the flow relative to k (angle phi_k) no longer enters as a polynomial: the mean over the direction of k
is a quadrature over phi_k. G is even in phi_k, and phi_k -> pi - phi_k reverses the sign of Omega (tau -> -tau), so the
mean over the full turn is the mean over a quarter turn (midpoints) of [G(tau) + G(-tau)] / 2: the terms odd in tau,
which do not vanish at a single direction when k > 0, drop out.

The single scattering of the beam (light in and out along z) has no Doppler frequency and is added as it is.

Checks: test_cte_curve.py (moments to order 4 against BeamCTE.moments; the Krylov solution against the series at small
lags; residuals; the quadrature over phi_k)."""
import math
import numpy as np
from cte_slab import K0


class CurveCTE:
    def __init__(self, beam):
        """beam: a BeamCTE (matched or static backdrop)."""
        self.bc = beam

    def cmul(self, F, C):
        """BeamCTE.cmul with the few non-zero diagonals of the couplings only (the dense product costs O(M^2))."""
        N0 = self.bc.b.N; B = F.shape[0]; nz1 = F.shape[-1]; no, ni = C.shape; Fr = F.reshape(B, 2, ni, N0, nz1)
        out = np.zeros((B, 2, no, N0, nz1), complex)
        for dg in range(-(no - 1), ni):
            v = np.diagonal(C, dg)
            if not v.any(): continue
            a0 = max(0, -dg); b0 = max(0, dg); n = len(v)
            out[:, :, a0:a0 + n] += v[None, None, :, None, None] * Fr[:, :, b0:b0 + n]
        return out

    def apply(self, sE, sO, Fe, Fo, s4, cs, need_odd=True):
        """A (Fe, Fo) = G R (Fe, Fo) for flow at the angle with cos, sin = cs from k (as BeamCTE._hier without the factor
        n). Returns the even field, its amplitudes at D, and the odd field (None where it vanishes)."""
        bm = self.bc; bigE = bm.sec['e'][0]; bigO = bm.sec['o'][0]; cphi, sphi = cs
        ref = Fe if Fe is not None else Fo; B = ref.shape[0]; nz1 = ref.shape[-1]
        qe = qo = None
        if Fe is not None and cphi != 0.0: qe = cphi * self.cmul(Fe, bm.Cc)
        if Fo is not None and sphi != 0.0: qe = sphi * self.cmul(Fo, bm.Ssc) + (0 if qe is None else qe)
        if need_odd:
            if Fo is not None and cphi != 0.0: qo = cphi * self.cmul(Fo, bm.Cs)
            if Fe is not None and sphi != 0.0: qo = sphi * self.cmul(Fe, bm.Sce) + (0 if qo is None else qo)
        We = yD = Wo = None
        if qe is not None: We, yD = bigE.solve_grid(sE, (qe * s4).reshape(B, 2 * bigE.N, nz1))
        if qo is not None: Wo, _ = bigO.solve_grid(sO, (qo * s4).reshape(B, 2 * bigO.N, nz1))
        return We, yD, Wo

    def start(self, p, kq, modes=None):
        """Zeroth-order field of the beam and its detected parts (exit along z): with and without the beam's own single
        scattering."""
        bm = self.bc; b = bm.b; p = np.atleast_1d(np.asarray(p, complex)); c = b.mus + p; B = len(p)
        bigE, msE = bm.sec['e']
        sE, sO = modes if modes is not None else (bm.modes(p, kq, 'e'), bm.modes(p, kq, 'o'))
        qb = np.zeros((B, 2 * bigE.N, 1), complex); qb[:, bm.ix(0, len(msE)), 0] = b.mus * b.beam()
        F0, y0 = bigE.solve_exp(sE, qb, c[:, None])
        return sE, sO, c, F0, y0

    def curve(self, p, kq, vp, taus, nalpha=3, nmax=24, tol=1e-6, k0=K0, pdf=None, modes=None, alphas=None, raw=False):
        """G(tau) for exit along z at the Laplace variables p (B,) and the wavenumber kq, shear rate vp at the nodes of
        the grid, lags taus (s): mean over the direction of k (nalpha midpoints on a quarter turn, or the angles
        `alphas` in rad, then per angle). Returns a dict: G (B, ntau) (or (B, nalpha, ntau) with alphas), G0 (B,) the
        value at tau = 0, res (B, ntau) the largest relative residual over the angles, nvec the Krylov dimensions.
        The Krylov space grows until the residual at every lag is below tol or nmax vectors are reached."""
        bm = self.bc; b = bm.b; mu1 = np.array([1.0]); taus = np.asarray(taus, float); nt0 = len(taus)
        if kq != 0.0: taus = np.r_[taus, -taus]                    # both signs: the even part in tau is the mean over the full turn
        nt = len(taus)
        sE, sO, c, F0, y0 = self.start(p, kq, modes); B = F0.shape[0]; N0 = b.N; nz1 = F0.shape[-1]
        gb = bm._detect(sE, F0, y0, c, mu1, pdf, beam=True)[1][:, 0]; g0 = bm._detect(sE, F0, y0, c, mu1, pdf)[1][:, 0]
        s4 = (-k0 * np.asarray(vp, float)[None, :] * b.a[:, None]).reshape(2, 1, N0, nz1)[None]
        per = alphas is not None
        al = np.asarray(alphas, float) if per else (np.arange(nalpha) + 0.5) * (0.5 * math.pi / nalpha)
        if kq == 0.0 and not per: al = al[:1]                      # no direction at k = 0
        Gt = np.zeros((B, len(al), nt), complex); res = np.zeros((B, len(al), nt)); nv = []; m2 = np.zeros((B, len(al)), complex)
        beta = np.sqrt((abs(F0) ** 2).sum((1, 2)))
        for ia, alpha in enumerate(al):
            cs = (math.cos(alpha), math.sin(alpha)); cs = tuple(0.0 if abs(x) < 1e-14 else x for x in cs)
            Q = [(F0 / beta[:, None, None], None)]; Qc = [(Q[0][0].conj(), None)]; d = [g0 / beta]; H = np.zeros((B, nmax + 1, nmax), complex)
            for j in range(nmax):
                We, yD, Wo = self.apply(sE, sO, Q[j][0], Q[j][1], s4, cs)
                dW = bm._detect(sE, We, yD, c, mu1, pdf)[1][:, 0] if We is not None else np.zeros(B, complex)
                for _ in range(2):                                 # Gram-Schmidt, twice
                    for i in range(j + 1):
                        h = np.zeros(B, complex)
                        if We is not None and Q[i][0] is not None: h += np.einsum('bij,bij->b', Qc[i][0], We)
                        if Wo is not None and Q[i][1] is not None: h += np.einsum('bij,bij->b', Qc[i][1], Wo)
                        if We is not None and Q[i][0] is not None: We = We - h[:, None, None] * Q[i][0]
                        if Wo is not None and Q[i][1] is not None: Wo = Wo - h[:, None, None] * Q[i][1]
                        dW = dW - h * d[i]; H[:, i, j] += h
                hn = np.sqrt((0 if We is None else (abs(We) ** 2).sum((1, 2))) + (0 if Wo is None else (abs(Wo) ** 2).sum((1, 2))))
                H[:, j + 1, j] = hn; n = j + 1
                Q.append((None if We is None else We / hn[:, None, None], None if Wo is None else Wo / hn[:, None, None])); d.append(dW / hn)
                Qc.append(tuple(None if x is None else x.conj() for x in Q[-1]))
                if not ((n >= 4 and n % 2 == 0) or n == nmax): continue     # the small solves every second vector
                # minimal residual for every lag: min | beta e1 - (I - i tau H) y |
                Ib = np.eye(n + 1, n)[None, None]; Mx = Ib - 1j * taus[None, :, None, None] * H[:, None, :n + 1, :n]
                rhs = np.zeros((B, nt, n + 1), complex); rhs[:, :, 0] = beta[:, None]
                Qm, Rm = np.linalg.qr(Mx); y = np.linalg.solve(Rm, (Qm.conj().transpose(0, 1, 3, 2) @ rhs[..., None]))[..., 0]
                r = np.linalg.norm(rhs - (Mx @ y[..., None])[..., 0], axis=-1) / beta[:, None]
                if r.max() < tol or n == nmax: break
            Gt[:, ia] = gb[:, None] - g0[:, None] + np.einsum('btj,jb->bt', y, np.array(d[:n])); res[:, ia] = r; nv.append(n)
            w2 = np.einsum('bij,bj->bi', H[:, :3, :2], H[:, :2, 0])           # A^2 F0 = beta Sum_i w2_i q_i: the second moment, exactly
            m2[:, ia] = beta * sum(d[i] * w2[:, i] for i in range(3))
        if nt > nt0: Gt = 0.5 * (Gt[:, :, :nt0] + Gt[:, :, nt0:]); res = np.maximum(res[:, :, :nt0], res[:, :, nt0:])
        out = {'G0': gb, 'nvec': np.array(nv), 'M2': 2 * m2.mean(1)}          # M2 = G0 <Omega^2>, mean over the direction of k
        if per or raw: out['G'] = Gt; out['res'] = res
        else: out['G'] = Gt.mean(1); out['res'] = res.max(1)
        return out

    def series(self, p, kq, vp, order, alpha, k0=K0, pdf=None, modes=None):
        """Detected parts m_n of A^n F0, n = 0..order, at one angle (G(tau) = beam + Sum (i tau)^n m_n); m_0 without the
        beam's single scattering. For the checks."""
        bm = self.bc; b = bm.b; mu1 = np.array([1.0])
        sE, sO, c, F0, y0 = self.start(p, kq, modes); N0 = b.N; nz1 = F0.shape[-1]
        s4 = (-k0 * np.asarray(vp, float)[None, :] * b.a[:, None]).reshape(2, 1, N0, nz1)[None]
        cs = tuple(0.0 if abs(x) < 1e-14 else x for x in (math.cos(alpha), math.sin(alpha)))
        m = [bm._detect(sE, F0, y0, c, mu1, pdf)[1][:, 0]]; Fe, Fo = F0, None
        for n in range(1, order + 1):
            Fe, yD, Fo = self.apply(sE, sO, Fe, Fo, s4, cs)
            m.append(bm._detect(sE, Fe, yD, c, mu1, pdf)[1][:, 0] if Fe is not None else np.zeros(len(m[0]), complex))
        return np.array(m)
