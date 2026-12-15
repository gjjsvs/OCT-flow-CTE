"""Correlation transfer at finite lag with the beam tilted against the normal of the channel: whole curves G(Z_g, tau),
complex, for flow with a component along the beam (CPU; Claude, 15 Dec 2026). Separate from the perpendicular
configuration (cte_curve.py, which this module does not change); theta = 0 reproduces it (test_cte_tilt.py).

Geometry. Slab frame as cte_slab.py / cte_beam.py: medium 0 <= z <= D, flow v(z) along x, v(0) = 0. The beam enters at
z = 0 along s0 = (sin(theta) cos(psi), sin(theta) sin(psi), cos(theta)), theta the angle with the normal INSIDE the
medium (after refraction), psi the azimuth of the tilt from the flow (0: tilted along the flow), and the light is
detected in the direction -s0. The transport equation itself is that of the perpendicular case; only the source, the
detection and the lateral weight change.

Gauge. cte_curve.py carries the phase exp(i K0 tau s.v(z)) with the light, so that a flight in the direction s gains
phase at the rate R = -K0 v'(z) s_z s_x. Here the phase is counted from the beam's: I = exp(i K0 tau (s - s0).v) phi,
    (mu d/dz + c + i k sin(theta') cos(phi') - i tau R~) F = mu_s Int p F' + Q,   R~ = -K0 v'(z) mu (s_x - s0_x).
The unscattered beam then has no phase (the source does not depend on the lag, and one Krylov space serves all lags),
the collided light is counted by its deviation from the beam, and the exit leg along -s0 from the last collision at
the depth z carries exp(-2 i K0 tau s0_x v(z)): the Doppler shift of the round trip. That factor is applied per lag to
the emission of each Krylov vector into -s0 (stored as a function of z), exactly.

Source. First collisions of the beam: mu_s P(s, s0) exp(-k_b z), k_b = (c + i k sin(theta) cos(phi_b)) / cos(theta),
phi_b the azimuth of the tilt from k; in the azimuthal orders (fields are 2 pi times the radiance, as in cte_slab.py)
    q_m^cos = (2 - delta_m0) K_m(mu, mu0) cos(m phi_b),  q_m^sin = 2 K_m(mu, mu0) sin(m phi_b),
K_m = Sum_l g_l Y_l^m(mu) Y_l^m(mu0). Detection: emission of the field into -s0 (all orders; for light travelling down
the exact phase function, as SlabCTE.rows_dir, with its azimuthal moments), times exp(-k_u z), k_u = (c - i k
sin(theta) cos(phi_b)) / cos(theta), and the phase of the exit leg. Single scattering of the beam: mu_s P(180 deg)
Int exp(-2 c z / cos(theta)) exp(-2 i K0 tau s0_x v(z)) dz. No factor 1 / cos(theta) on source or detection (as
SlabCTE.detect_dir, 'per unit direction cosine'): constant factors that cancel in g.

Direction of k. Reciprocity (the reversed path has the same Doppler frequency and the opposite lateral displacement)
and the reflection in the plane of flow and tilt (psi = 0) give G(alpha) = G(-alpha) = G(pi - alpha), alpha the angle
of the flow from k: a quarter turn suffices (checked in test_cte_tilt.py). G(-tau) = conj G(tau) holds only for the
function of the path length, so both signs of the lag are solved: the even part and the odd part / i are Laplace
transforms of real functions and are inverted separately (run_cte_tilt.py).

Lateral weight: exp(-rho_perp^2 / w^2), rho_perp the distance between the entry and exit rays; on the surface
rho_perp^2 = rho_x^2 cos^2(theta) + rho_y^2 (psi = 0), i.e. per direction of k a Gaussian of the radius
w_alpha = w sqrt(cos^2(alpha) / cos^2(theta) + sin^2(alpha)) with the weight w^2 / w_alpha^2 (run_cte_tilt.py).

Matched backdrop only (gates above the far wall)."""
import math
import numpy as np
from cte_slab import K0, ylm, phase_mu
from cte_curve import CurveCTE


class TiltCTE:
    def __init__(self, beam, theta_deg, psi=0.0):
        """beam: a BeamCTE on a slab with the matched backdrop; theta_deg: tilt of the beam from the normal, in the
        medium (degrees); psi: azimuth of the tilt from the flow direction (rad)."""
        assert beam.b.bottom == 'matched'
        self.bc = beam; self.cv = CurveCTE(beam); self.th = math.radians(theta_deg); self.psi = psi
        self.mu0 = math.cos(self.th); self.s0 = math.sin(self.th); self._rows = {}

    def km(self, m, x):
        """K_m(mu_i, x) = Sum_l g_l Y_l^m(mu_i) Y_l^m(x) at the 2N ordinates."""
        b = self.bc.b
        if m > b.L: return np.zeros(2 * b.N)
        return (ylm(m, b.L, b.mu) * b.gl[m:]) @ ylm(m, b.L, np.array([x]))[0]

    def source(self, phib):
        """First-collision source of the beam in the even and odd sectors (without exp(-k_b z))."""
        bm = self.bc; b = bm.b; msE = bm.sec['e'][1]; msO = bm.sec['o'][1]; nE, nO = len(msE), len(msO)
        qE = np.zeros(2 * nE * b.N); qO = np.zeros(2 * nO * b.N)
        for a, m in enumerate(msE): qE[bm.ix(a, nE)] = b.mus * (1.0 if m == 0 else 2.0) * self.km(m, self.mu0) * math.cos(m * phib)
        for a, m in enumerate(msO): qO[bm.ix(a, nO)] = b.mus * 2.0 * self.km(m, self.mu0) * math.sin(m * phib)
        return qE, qO

    def rows(self, pdf=None, nphi=512):
        """Rows (M + 1, 2N) of the emission into -s0 from the azimuthal orders: K_m(mu', -mu0) w'; with pdf, for light
        travelling downwards, the azimuthal moments of the exact phase function (see SlabCTE.rows_dir)."""
        key = id(pdf)
        if key not in self._rows:
            bm = self.bc; b = bm.b; N = b.N
            R = np.stack([self.km(m, -self.mu0) * b.wt for m in range(bm.M + 1)])
            if pdf is not None:
                ph = math.pi * (np.arange(nphi) + 0.5) / nphi
                ct = -self.mu0 * b.mup[:, None] + self.s0 * np.sqrt(1 - b.mup ** 2)[:, None] * np.cos(ph)[None, :]
                P = phase_mu(pdf, ct) / (1 - b.fdm)                                  # (N, nphi)
                for m in range(bm.M + 1): R[m, :N] = (P * np.cos(m * ph)[None, :]).mean(1) * b.wp
            self._rows[key] = R
        return self._rows[key]

    def dvec(self, phio, R):
        """Covectors of the emission into the direction with the azimuth phio (even and odd sector)."""
        bm = self.bc; b = bm.b; msE = bm.sec['e'][1]; msO = bm.sec['o'][1]; nE, nO = len(msE), len(msO)
        dE = np.zeros(2 * nE * b.N); dO = np.zeros(2 * nO * b.N)
        for a, m in enumerate(msE): dE[bm.ix(a, nE)] = b.mus * R[m] * math.cos(m * phio)
        for a, m in enumerate(msO): dO[bm.ix(a, nO)] = b.mus * R[m] * math.sin(m * phio)
        return dE, dO

    def apply(self, sE, sO, Fe, Fo, s4, t4, cs):
        """A (Fe, Fo) = G R~ (Fe, Fo) for flow at the angle with cos, sin = cs from k."""
        bm = self.bc; cv = self.cv; bigE = bm.sec['e'][0]; bigO = bm.sec['o'][0]; cphi, sphi = cs
        B = Fe.shape[0]; nz1 = Fe.shape[-1]; N0 = bm.b.N
        qe = Fe.reshape(B, 2, -1, N0, nz1) * t4; qo = Fo.reshape(B, 2, -1, N0, nz1) * t4
        if cphi != 0.0: qe = qe + cphi * cv.cmul(Fe, bm.Cc) * s4; qo = qo + cphi * cv.cmul(Fo, bm.Cs) * s4
        if sphi != 0.0: qe = qe + sphi * cv.cmul(Fo, bm.Ssc) * s4; qo = qo + sphi * cv.cmul(Fe, bm.Sce) * s4
        We = bigE.solve_grid(sE, qe.reshape(B, 2 * bigE.N, nz1))[0] if qe.any() else np.zeros_like(Fe)
        Wo = bigO.solve_grid(sO, qo.reshape(B, 2 * bigO.N, nz1))[0] if qo.any() else np.zeros_like(Fo)
        return We, Wo

    def curve(self, p, kq, vp, v, taus, nalpha=2, nmax=36, tol=1e-5, k0=K0, pdf=None, modes=None, alphas=None):
        """G(tau) for the tilted beam at the Laplace variables p (B,) and the wavenumber kq; vp, v: shear rate (1/s) and
        velocity (um/s) at the nodes of the grid (v = 0 at z = 0); lags taus (s, positive). Directions of k: nalpha
        midpoints on a quarter turn of the angle alpha between flow and k, or the angles `alphas`. Returns a dict:
        G (B, nalpha, 2 ntau): the lags +taus, then -taus; G0 (B, nalpha) the value at tau = 0; res (B, nalpha) the
        largest relative residual of the Krylov solution over the lags; nvec the Krylov dimensions."""
        bm = self.bc; b = bm.b; taus = np.asarray(taus, float); t2 = np.r_[0.0, taus, -taus]; nt = len(t2)
        p = np.atleast_1d(np.asarray(p, complex)); c = b.mus + p; B = len(p); N0 = b.N; nz1 = len(b.z)
        bigE, msE = bm.sec['e']; bigO, msO = bm.sec['o']
        sE, sO = modes if modes is not None else (bm.modes(p, kq, 'e'), bm.modes(p, kq, 'o'))
        vp = np.asarray(vp, float); v = np.asarray(v, float); s0x = self.s0 * math.cos(self.psi)
        s4 = (-k0 * vp[None, :] * b.a[:, None]).reshape(2, 1, N0, nz1)[None]
        t4 = (k0 * s0x * vp[None, :] * b.mu[:, None]).reshape(2, 1, N0, nz1)[None]
        Eph = np.exp(-2j * k0 * s0x * t2[:, None] * v[None, :])                      # exit leg: (nt, nz + 1)
        R = self.rows(pdf)
        pback = float(phase_mu(pdf, np.array([-1.0]))[0]) / (1 - b.fdm) if pdf is not None else float((ylm(0, b.L, np.array([-1.0]))[0] * b.gl) @ b.Y1)
        al = np.asarray(alphas, float) if alphas is not None else (np.arange(nalpha) + 0.5) * (0.5 * math.pi / nalpha)
        if kq == 0.0 and alphas is None: al = al[:1]
        Gt = np.zeros((B, len(al), nt), complex); res = np.zeros((B, len(al))); nv = []
        zl = b.z[None, :-1]
        for ia, alpha in enumerate(al):
            cs = tuple(0.0 if abs(x) < 1e-14 else x for x in (math.cos(alpha), math.sin(alpha)))
            phib = alpha + self.psi; lat = 1j * kq * self.s0 * math.cos(phib)
            kb = (c + lat) / self.mu0; ku = (c - lat) / self.mu0
            qE, qO = self.source(phib)
            F0e = bigE.solve_exp(sE, np.broadcast_to(qE[None, :, None], (B, len(qE), 1)).astype(complex), kb[:, None])[0]
            F0o = bigO.solve_exp(sO, np.broadcast_to(qO[None, :, None], (B, len(qO), 1)).astype(complex), kb[:, None])[0] if np.abs(qO).max() > 0 else np.zeros((B, len(qO), nz1), complex)
            dE, dO = self.dvec(phib + math.pi, R)
            W = b._cellw(ku[:, None], b.Cu)[:, 0] * np.exp(-ku[:, None] * zl)[..., None]            # (B, nz, 4)
            Wb = b._cellw((kb + ku)[:, None], b.Cu)[:, 0] * np.exp(-(kb + ku)[:, None] * zl)[..., None]
            ss = b.mus * pback * np.einsum('bnj,tnj->bt', Wb, Eph[:, b.sidx])                      # single scattering (B, nt)
            emis = lambda Fe, Fo: np.einsum('j,bjz->bz', dE, Fe) + np.einsum('j,bjz->bz', dO, Fo)
            det = lambda e: np.einsum('bnj,btnj->bt', W, (e[:, None, :] * Eph[None])[:, :, b.sidx])
            beta = np.sqrt((abs(F0e) ** 2).sum((1, 2)) + (abs(F0o) ** 2).sum((1, 2)))
            Q = [(F0e / beta[:, None, None], F0o / beta[:, None, None])]; Qc = [tuple(x.conj() for x in Q[0])]
            E = [emis(*Q[0])]; H = np.zeros((B, nmax + 1, nmax), complex)
            for j in range(nmax):
                We, Wo = self.apply(sE, sO, Q[j][0], Q[j][1], s4, t4, cs); eW = emis(We, Wo)
                for _ in range(2):                                       # Gram-Schmidt, twice
                    for i in range(j + 1):
                        h = np.einsum('bij,bij->b', Qc[i][0], We) + np.einsum('bij,bij->b', Qc[i][1], Wo)
                        We = We - h[:, None, None] * Q[i][0]; Wo = Wo - h[:, None, None] * Q[i][1]
                        eW = eW - h[:, None] * E[i]; H[:, i, j] += h
                hn = np.sqrt((abs(We) ** 2).sum((1, 2)) + (abs(Wo) ** 2).sum((1, 2)))
                H[:, j + 1, j] = hn; n = j + 1; hs = np.where(hn > 0, hn, 1.0)
                Q.append((We / hs[:, None, None], Wo / hs[:, None, None])); Qc.append(tuple(x.conj() for x in Q[-1])); E.append(eW / hs[:, None])
                if not ((n >= 4 and n % 2 == 0) or n == nmax): continue
                Ib = np.eye(n + 1, n)[None, None]; Mx = Ib - 1j * t2[None, :, None, None] * H[:, None, :n + 1, :n]
                rhs = np.zeros((B, nt, n + 1), complex); rhs[:, :, 0] = beta[:, None]
                Qm, Rm = np.linalg.qr(Mx); y = np.linalg.solve(Rm, (Qm.conj().transpose(0, 1, 3, 2) @ rhs[..., None]))[..., 0]
                r = np.linalg.norm(rhs - (Mx @ y[..., None])[..., 0], axis=-1) / beta[:, None]
                if r.max() < tol or n == nmax: break
            Dj = np.stack([det(E[i]) for i in range(n)], 2)                                   # (B, nt, n)
            Gt[:, ia] = ss + (y * Dj).sum(2); res[:, ia] = r.max(1); nv.append(n)
        return {'G': Gt[:, :, 1:], 'G0': Gt[:, :, 0], 'res': res, 'nvec': np.array(nv), 'alphas': al}
