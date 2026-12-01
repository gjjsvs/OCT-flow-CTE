"""Model D: path-length-resolved correlation diffusion for the gated OCT signal at deep gates (Claude, 1 Dec 2026).

Deterministic (no Monte Carlo): meant for gates whose paths are diffuse (path length s = 2 Z_g of order 10 l* or more),
alone or as the remainder of a hybrid with model C. Same geometry as the gated MC: flowing channel 0 <= z <= dch with
v(z) along x (transverse to the beam), index-matched top, below the channel either nothing ('matched': photons lost)
or the same medium at rest ('static', semi-infinite). No absorption (as the MC).

Decorrelation. The Doppler phase of a path at lag tau is phi = K0 tau Sum_events (s_out - s_in)_x v(z_event) (as model
C's P_n). Summed by parts along the path, with the in and out directions along z, phi = -K0 tau Int s_x s_z v'(z) ds:
only the shear v'(z) = dv/dz enters, a uniform velocity gives no phase (beam transit at the ends is neglected, about
1 % at the deep gates). For a diffuse direction process the rank-2 moment s_x s_z has variance 1/15 and correlation
exp(-|s - s'| / l2) along the path, l2 = 1 / (mu_s (1 - g2)), g2 = <P2(cos theta)> of the phase function. For a
Gaussian phase and v' slowly varying over l2, <exp(i phi)> = exp(-Int mu_dec(z(s), tau) ds) with
    mu_dec(z, tau) = K0^2 tau^2 l2 v'(z)^2 / 15            (per um of path)
(the diffusing-wave result for shear flow, Wu et al., JOSA B 7, 15 (1990), doi:10.1364/JOSAB.7.000015, written with
the local shear rate and the actual phase function). It enters the diffusion equation as a depth-dependent absorption.

Transport. Diffusion in path length s: d phi / ds = D phi_zz + D lap_perp phi - mu_dec phi, D = 1 / (3 mu_s'),
mu_s' = mu_s (1 - g), extrapolated boundaries (index-matched: z_b = 2 D) at the top and, for 'matched', at the bottom
of the channel. Transverse diffusion is free, so for source and detector on the beam axis it contributes
1 / (4 pi D sigma), sigma = diffusive path length. The beam enters straight down and the photon is first scattered
(reduced, similarity) at depth z' with density mu_s' exp(-mu_s' z'), after path z'; by reciprocity the detection
weight of a last scattering at depth z'' is the same, with path z''. So
    R(s, tau) = Int Int q(z') q(z'') G_tau(z'' <- z'; sigma) / (4 pi D sigma) dz' dz'',  sigma = s - z' - z'' >= sigma_min,
q(z) = mu_s' exp(-mu_s' z) in the medium. G_tau is the 1D Green's function (finite differences in z, exact in s from
the eigenvectors of the symmetric tridiagonal operator); the double integral over the path offsets is a convolution
in s, done by FFT. The transverse factor is clamped at sigma_min (= l* by default): shorter diffuse parts are not
diffusion and matter only at shallow gates. G(Z_g, tau) = R(2 Z_g, tau); the coherence gate (4 um) is narrower than
the 10 um grid. Absolute scale: arbitrary (compare shapes, or g = G / G(0)).
Usage: from model_d import CorrDiff; M = CorrDiff(35.0, pdf, vfun, bottom='matched'); G = M.G(Zg, taus)
"""
import math
import numpy as np
from scipy.linalg import eigh_tridiagonal
from phasefn import _TH, _moments
from model_b import K0


class CorrDiff:
    def __init__(self, mus_mm, pdf, vfun, dch=2000.0, bottom='matched', zbot=10000.0, dz=10.0, sigma_min=None,
                 smax=12100.0):
        assert bottom in ('matched', 'static')
        g, g2 = _moments(_TH, pdf)
        self.g, self.g2 = g, g2
        self.mus = mus_mm * 1e-3; self.musp = self.mus * (1 - g)           # per um
        self.D = 1.0 / (3 * self.musp); self.l2 = 1.0 / (self.mus * (1 - g2)); self.lstar = 1.0 / self.musp
        self.dz, self.dch, self.bottom = dz, dch, bottom
        nb = int(round(2 * self.D / dz)); self.zb = nb * dz                 # extrapolation length on the grid
        nend = int(round((dch + self.zb) / dz)) if bottom == 'matched' else int(round(zbot / dz))
        self.i = np.arange(-nb + 1, nend)                                   # interior nodes; Dirichlet at both ends
        self.z = self.i * dz
        self.med = (self.z >= 0) & ((self.z <= dch) if bottom == 'matched' else True)
        self.q = np.where(self.med, self.musp * np.exp(-self.musp * np.clip(self.z, 0, None)), 0.0)
        self.vfun = vfun
        self.set_profile(vfun)
        self.sigma_min = self.lstar if sigma_min is None else sigma_min
        self.Ns = int(round(smax / dz)) + 1
        self.s = np.arange(self.Ns) * dz
        jm = np.nonzero(self.med)[0]
        self.jm = jm; self.nh = int(self.i[jm].max()) + 1                     # source / detection nodes, z = n dz
        self.L = 1 << int(math.ceil(math.log2(2 * self.nh + self.Ns)))

    def set_profile(self, vfun):
        """Shear rate v'(z) on the nodes (central difference, 0 outside the channel)."""
        h = 0.5; z = self.z
        vp = (np.asarray(vfun(z + h), float) - np.asarray(vfun(z - h), float)) / (2 * h)
        self.vp = np.where((z > 0) & (z < self.dch), vp, 0.0)

    def mudec(self, tau):
        return K0 ** 2 * tau ** 2 * self.l2 * self.vp ** 2 / 15.0

    def R(self, taus, mode_block=256, point=True):
        """R(s, tau) on the s grid (self.s): (ntau, Ns), arbitrary common scale. point=False: detection over the whole
        surface (no transverse factor), for comparison with broad-detection Monte Carlo checks."""
        taus = np.asarray(taus, float); dz = self.dz; N = len(self.z)
        out = np.zeros((len(taus), self.Ns))
        n_s = np.arange(self.L) * dz
        trans = (1.0 / (4 * math.pi * self.D * np.maximum(n_s, self.sigma_min)) if point
                 else np.ones(self.L))                                          # transverse factor, clamped
        trans[self.Ns:] = 0.0                       # sigma <= s_max: no wrap-around in the circular convolution
        nh = self.nh; jm = self.jm; tidx = self.i[jm]                           # z_j = tidx dz >= 0
        for it, t in enumerate(taus):
            d = -2 * self.D / dz ** 2 - self.mudec(t)
            e = np.full(N - 1, self.D / dz ** 2)
            lam, V = eigh_tridiagonal(d, e)
            acc = np.zeros(self.L // 2 + 1, complex)
            for m0 in range(0, N, mode_block):
                ms = slice(m0, min(m0 + mode_block, N))
                h = np.zeros((ms.stop - ms.start, self.L))
                h[:, tidx] = (self.q[jm][:, None] * V[jm, ms]).T
                Hf = np.fft.rfft(h, axis=1)
                E = np.exp(lam[ms, None] * n_s[None, :]) * trans[None, :]
                Ef = np.fft.rfft(E, axis=1)
                acc += (Hf * Hf * Ef).sum(axis=0)
            r = np.fft.irfft(acc, n=self.L)[:self.Ns]
            out[it] = r * dz                        # dz^2 from the two offset integrals, 1/dz from the discrete delta
        return out

    def G(self, Zg, taus):
        """G(Z_g, tau) = R(2 Z_g, tau): (nZ, ntau)."""
        Rr = self.R(taus)
        return np.stack([np.interp(2 * np.asarray(Zg, float), self.s, Rr[it]) for it in range(len(taus))], axis=1)
