"""Phase-space (Wigner) Monte Carlo for the OCT field correlation of a moving backscattering plane behind
moving scattering layers, independent in/out paths, monostatic Gaussian beam.

Signal correlation for a delta-correlated backscattering plane at Z_j moving with v_j (Tycho et al. 2002
for tau = 0; extended to tau > 0 via the Wigner representation):

    G_j(tau) = Int d^2x  A_in(x; tau) A_det(x; tau),
    A(x; tau) = < sum over photons reaching x of  exp(-i tau psi) >,
    psi       = K_x(Z_j) v_j - sum_l dK_x,l v_l  =  K_x,0 v_j + sum_l dK_x,l (v_j - v_l)

with K the transverse wavevector, dK the momentum transfer of each scattering event and v_l the velocity
of the layer where it happened. In and det are independent photon populations (both the same Gaussian
mode, launched from its Wigner function, so the product is unbiased).

Stage A (this version, kinematics='parax', phase='gauss'): exactly the split-step / EHF physics -
paraxial rays, scattering only at the screen planes z_l = (l+1/2) dz, Poisson(mus dz) events per screen,
Gaussian kick per transverse axis with variance 2/rho0^2. Must reproduce ehf_core.EHF (geom '2d' or '3d')
within Monte Carlo noise.
"""
import math
import numpy as np
from typing import Any

LAM0, NIDX = 1.31, 1.326


def sinh_edges(a, dt, xmax):
    n = int(math.ceil(math.asinh(xmax / a) / dt))
    t = (np.arange(-n, n + 1)) * dt
    return a * np.sinh(t)


class MC:
    def __init__(self, mus, g, dz, nz, vz, w0=30.0, zf=1000.0, dim=2, xp=np,
                 bin_a=10.0, bin_dt=0.1, xmax=6000.0):
        self.xp = xp
        self.k = 2 * math.pi * NIDX / LAM0
        self.rho0 = 2 / (self.k * math.sqrt(2 * (1 - g)))
        self.sk = math.sqrt(2) / self.rho0                     # kick std per axis (1/um)
        self.mus, self.g, self.dz, self.nz = mus * 1e-3, g, dz, nz
        self.vz = np.asarray(vz, float)
        self.w0, self.zf, self.dim = w0, zf, dim
        self.edges = sinh_edges(bin_a, bin_dt, xmax)
        self.nb1 = len(self.edges) - 1
        self.width = np.diff(self.edges)
        self.E = xp.asarray(self.edges)
        self.nb = self.nb1 ** (dim - 1)
        if dim == 3:
            self.area = (self.width[:, None] * self.width[None, :]).ravel()
        else:
            self.area = self.width.copy()
        self.Zb = (np.arange(nz) + 1) * dz

    def _launch(self, rs, B):
        """Gaussian beam with waist w0 at z = zf: Wigner function sampled at the waist, rays traced back to z = 0.
        Field exp(-r^2/w0^2): per axis x ~ N(0, w0/2), K ~ N(0, 1/w0)."""
        xp, nd = self.xp, self.dim - 1
        X = rs.standard_normal((nd, B)) * (self.w0 / 2)
        K = rs.standard_normal((nd, B)) * (1 / self.w0)
        X = X - K / self.k * self.zf
        return X, K

    def _bin(self, X):
        xp = self.xp
        ib = [xp.searchsorted(self.E, X[d]) - 1 for d in range(X.shape[0])]
        ok = ib[0] >= 0
        for d in range(X.shape[0]):
            ok &= (ib[d] >= 0) & (ib[d] < self.nb1)
        idx = ib[0] if X.shape[0] == 1 else ib[0] * self.nb1 + ib[1]
        return xp.where(ok, idx, 0), ok

    def run(self, planes, taus, nphot, batch, seed=1, verbose=True) -> dict[str, Any]:
        """Returns dict with G (nplanes, ntau) complex, P0, lost fraction. planes: indices j."""
        xp = self.xp
        planes = list(planes); jmax = max(planes); pos = {j: i for i, j in enumerate(planes)}
        T = len(taus); TA = xp.asarray(np.asarray(taus, float))
        H = xp.zeros((2, len(planes), T * self.nb), dtype=xp.complex128)
        lost = np.zeros(len(planes)); done = 0
        md = self.mus * self.dz; dz = self.dz; k = self.k
        rs = [xp.random.RandomState(seed * 1000 + 17), xp.random.RandomState(seed * 1000 + 91)]
        offs = xp.arange(T)[None, :] * self.nb
        while done < nphot:
            B = min(batch, nphot - done)
            for p in (0, 1):
                r = rs[p]
                X, K = self._launch(r, B)
                S = xp.zeros(B)
                for l in range(jmax + 1):
                    X += K / k * (dz / 2)
                    if md > 0:
                        n = r.poisson(md, B)
                        hit = n > 0
                        if bool(hit.any()):
                            dK = r.standard_normal(K.shape) * (self.sk * xp.sqrt(n.astype(xp.float64)))
                            K += dK
                            S += dK[0] * self.vz[l]
                    X += K / k * (dz / 2)
                    if l in pos:
                        i = pos[l]
                        psi = K[0] * self.vz[l] - S                          # (B,)
                        idx, ok = self._bin(X)
                        ph = -psi[:, None] * TA[None, :]                     # (B,T)
                        w = ok[:, None].astype(xp.float64)
                        flat = (idx[:, None] + offs).ravel()
                        re = xp.bincount(flat, weights=(xp.cos(ph) * w).ravel(), minlength=T * self.nb)
                        im = xp.bincount(flat, weights=(xp.sin(ph) * w).ravel(), minlength=T * self.nb)
                        H[p, i] += re + 1j * im
                        if p == 0:
                            lost[i] += float(B - int(ok.sum()))
            done += B
            if verbose:
                print(f'  {done}/{nphot} photons', flush=True)
        A = H.reshape(2, len(planes), T, self.nb) / nphot
        area = xp.asarray(self.area)
        G = (A[0] * A[1] / area[None, None, :]).sum(axis=-1)                 # (nplanes, T)
        G = G.get() if hasattr(G, 'get') else G
        return dict(G=np.asarray(G), P0=np.real(np.asarray(G)[:, 0]), lost=lost / nphot,
                    planes=np.asarray(planes), Z=self.Zb[planes], taus=np.asarray(taus))
