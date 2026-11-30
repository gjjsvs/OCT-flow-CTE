"""Model A: paraxial EHF with path delay (coherence-gate correction) (Claude, 26 Nov 2026).

Small-angle transport with the excess optical path sigma = (1/2) Int theta_s(z)^2 dz of each leg as an extra variable
(candidate A, HANDOVER.md). The light gated at Z_g turned around at z_m = Z_g - sigma/2, sigma = sigma_in + sigma_out:

    G(Z_g, tau) = Int dz_m  D(z_m, Z_g - z_m; tau),     D(z_m, u) = 2 C(z_m, sigma = 2u)  (x the coherence window),

where C(z_m, sigma) is the EHF backscatter contribution of plane z_m split by total delay (Int C dsigma = EHF curve).
Without delay D = C delta(u) and G = C(Z_g): the plain EHF.

Per leg the EHF is an integral over the start separation xi; layer l gives the kick phase k rho_l . dtheta_l with
rho_l = xi (1 - z_l/Z) + offset_l (ehf_fast.EHFfast.curve). theta_s(z) = Sum_{l: z_l < z} dtheta_l (the beam's own
convergence angle is left out: a focused beam is equal-path to its focus, so its geometric theta_0^2/2 is not a delay).
Shifting the kick arguments above z by delta gives the generating function; per xi (weights W(xi) as in the EHF):

  <theta_s(z)^2>_W = -(1/k^2) [tr H(z) + |G1(z)|^2],  G1 = mu_s dz Sum_{l<z} grad b(rho_l),  H = mu_s dz Sum_{l<z} Hess b
  Var sigma (Gaussian part of the kick statistics): (1/4) Sum_{n,n'} dl_n dl_n' Sum_ij [2 K_ij(min)^2 + 4 mu_i(n) mu_j(n') K_ij(min)]
  with K_ij = -H_ij/k^2 (angle covariance), mu_i = -(i/k) G1_i (weighted mean angle), dl_n = flight length after kick n.

Two delay models:
  'cum'   : per xi a Gaussian in sigma with these mean and variance (any b, here the real-b Gaussian mixture or 'quad').
  'exact' : quadratic structure function only (b = 1 - rho^2/rho0^2, Fermi-Eyges): Gaussian kicks, exact generating
            function E[exp(i Phi - p sigma)] by a backward Riccati recursion per transverse component, then a Fourier
            inversion in sigma. Checks 'cum' with kind 'quad'.
Kernels: 'real' (Gaussian mixture of the phase-function b, as ehf_fast), 'gauss' (b = exp(-rho^2/rho0^2)), 'quad'.
"""
import math
import numpy as np
from ehf_fast import EHFfast, sgrid

GATE_SD = 4.038217006395259 / (2 * math.sqrt(2 * math.log(2)))     # coherence window, depth sd (um) of |gamma_c|^2


class EHFdelay(EHFfast):
    def __init__(self, mus, g, dz, nz, kernel=None, kind='real', **kw):
        super().__init__(mus, g, dz, nz, kernel=kernel if kind == 'real' else None, **kw)
        assert kind in ('real', 'gauss', 'quad')
        self.kind = kind
        if kind == 'quad':
            self.bw = self.rho0

    # ---------------------------------------------------------------- b and its derivatives, one layer
    def _bderiv(self, rx, ry):
        """rx (nx,), ry (ny,) -> b, bx, by, bxx, bxy, byy as (nx, ny) arrays."""
        if self.kind == 'quad':
            r0 = self.rho0 ** 2
            b = 1 - (rx[:, None] ** 2 + ry[None, :] ** 2) / r0
            bx = np.broadcast_to(-2 * rx[:, None] / r0, b.shape); by = np.broadcast_to(-2 * ry[None, :] / r0, b.shape)
            c = np.full(b.shape, -2 / r0)
            return b, bx, by, c, np.zeros(b.shape), c
        s2 = (self.s ** 2)[:, None]; a = self.a[:, None]
        gx = np.exp(-rx[None, :] ** 2 / s2); gy = np.exp(-ry[None, :] ** 2 / s2)        # (M, n)
        gx1 = -2 * rx[None, :] / s2 * gx; gy1 = -2 * ry[None, :] / s2 * gy
        gx2 = (4 * rx[None, :] ** 2 / s2 ** 2 - 2 / s2) * gx; gy2 = (4 * ry[None, :] ** 2 / s2 ** 2 - 2 / s2) * gy
        ax, ax1, ax2 = a * gx, a * gx1, a * gx2
        return ax.T @ gy, ax1.T @ gy, ax.T @ gy1, ax2.T @ gy, ax1.T @ gy1, ax.T @ gy2

    def _grid(self, j, vplane, tau, sep=(0.0, 0.0)):
        """xi grids and beam envelopes; sep = static extra separation (dx, dy) at the backscattering plane (the
        backscatter-lobe nodes of ehf_backscatter); sep = 0 is the plain model."""
        k, gam = self.k, self.gam
        Z = self.Zb[j]
        s = self.kap + k / Z
        sig = 1 / math.sqrt((gam ** 2 + s ** 2) / (4 * gam))
        tw = self.bw * min(1.0, math.sqrt(3 / max(self.mus * Z, 1e-12)))
        fine = min(sig, tw) / self.nfine
        dx, dy = sep
        xd = -vplane * tau + dx; u = k * xd / Z
        off = abs(s * u / (gam ** 2 + s ** 2) - xd)
        uy = k * dy / Z
        offy = abs(s * uy / (gam ** 2 + s ** 2) - dy)
        if off > self.nsig * sig or offy > self.nsig * sig:
            return None
        xx, wx = sgrid(xd, fine, off + self.nsig * sig)
        yy, wy = sgrid(dy, fine, offy + self.nsig * sig)
        envx = -gam * xx ** 2 / 4 - (s * xx - u) ** 2 / (4 * gam)
        envy = -gam * yy ** 2 / 4 - (s * yy - uy) ** 2 / (4 * gam)
        return Z, xd, xx, wx, yy, wy, envx, envy, dy

    # ---------------------------------------------------------------- 'cum': weights and delay cumulants per xi
    def moments(self, j, v, vplane, tau, sep=(0.0, 0.0)):
        """Per grid point xi: weight w (sum = EHF curve value), total mean delay m and variance var (um, um^2)."""
        gr = self._grid(j, vplane, tau, sep)
        if gr is None:
            return None
        Z, xd, xx, wx, yy, wy, envx, envy, dy = gr
        k = self.k; L = j + 1; md = self.mus * self.dz
        zl = self.zc[:L]; vl = np.asarray(v[:L], float)
        dl = np.full(L, self.dz); dl[-1] = Z - zl[-1]                     # flight after kick n (last: to the plane)
        R = np.cumsum(dl[::-1])[::-1]                                     # Sum_{n' >= n} dl
        w1 = dl * (2 * R - dl)
        shp = (len(xx), len(yy))
        E = np.zeros(shp); G1x = np.zeros(shp); G1y = np.zeros(shp)
        Hxx = np.zeros(shp); Hxy = np.zeros(shp); Hyy = np.zeros(shp)
        Qx = np.zeros(shp); Qy = np.zeros(shp)
        S1 = np.zeros(shp); T1 = np.zeros(shp); T2 = np.zeros(shp)
        for n in range(L):
            rx = xx * (1 - zl[n] / Z) + (xd * zl[n] / Z + vl[n] * tau)
            ry = yy * (1 - zl[n] / Z) + dy * zl[n] / Z
            b, bx, by, bxx, bxy, byy = self._bderiv(rx, ry)
            E += 1 - b
            G1x += md * bx; G1y += md * by
            Hxx += md * bxx; Hxy += md * bxy; Hyy += md * byy
            d = dl[n]
            S1 += d * (Hxx + Hyy + G1x ** 2 + G1y ** 2)                   # Sum dl (tr H + |G1|^2)
            T1 += w1[n] * (Hxx ** 2 + 2 * Hxy ** 2 + Hyy ** 2)
            KGx = Hxx * G1x + Hxy * G1y; KGy = Hxy * G1x + Hyy * G1y       # H G1
            T2 += d * d * (G1x * KGx + G1y * KGy) + 2 * d * (Qx * G1x + Qy * G1y)
            Qx += d * KGx; Qy += d * KGy
        m1 = -S1 / (2 * k ** 2)
        v1 = (2 * T1 + 4 * T2) / (4 * k ** 4)
        W = np.exp(envx[:, None] + envy[None, :] - md * E)
        pref = (k / (2 * math.pi * Z)) ** 2
        w = W * W[::-1, ::-1] * (wx[:, None] * wy[None, :]) * pref
        return w, m1 + m1[::-1, ::-1], v1 + v1[::-1, ::-1]

    def delay_density(self, j, v, vplane, taus, u, nodes=None):
        """D(z_j, u; tau) on the u grid (um, u = sigma/2), coherence window included. Returns (len(taus), len(u)),
        plus diagnostics: EHF value, weighted mean and sd of u, fraction of weight with negative variance.
        nodes: optional backscatter-lobe quadrature [(weight, dx, dy), ...] (ehf_backscatter.panel_nodes); D is then
        Sum_nodes weight D(separation x_d + (dx, dy)), the lobe applied per path inside the delay model (slow)."""
        out = np.zeros((len(taus), len(u))); diag = np.full((len(taus), 4), np.nan)
        nodes = nodes or [(1.0, 0.0, 0.0)]
        for it, tau in enumerate(taus):
            parts = []
            for wt, dx, dy in nodes:
                r = self.moments(j, v, vplane, tau, (dx, dy))
                if r is not None:
                    parts.append((r[0].ravel() * wt, r[1].ravel(), r[2].ravel()))
            if not parts:
                continue
            w, m, var = (np.concatenate([p[i] for p in parts]) for i in range(3))
            W = w.sum()
            if not W > 0:
                continue
            neg = float(w[var < 0].sum() / W)
            sd = np.sqrt(np.clip(var, 0, None) / 4 + GATE_SD ** 2)
            mu = m / 2
            out[it] = deposit(u, mu, sd, w)
            mm = float((w * mu).sum() / W)
            diag[it] = W, mm, math.sqrt(max(float((w * (mu ** 2 + np.clip(var, 0, None) / 4)).sum() / W) - mm ** 2, 0)), neg
        return out, diag

    # ---------------------------------------------------------------- 'exact' (quadratic structure function)
    def _riccati(self, f, p, dl):
        """Per transverse component: E[exp(i Sum_l f_l dtheta_l - (p/2) Sum_n dl_n theta_n^2)] for Gaussian kicks of
        variance s2 per layer, theta_0 = 0. f (L, n), p (np,) -> (np, n). Backward recursion from the plane."""
        s2 = 2 * self.mus * self.dz / (self.k ** 2 * self.rho0 ** 2)
        L = f.shape[0]
        A = np.zeros((len(p), 1), complex); B = np.zeros((len(p), f.shape[1]), complex); C = np.zeros_like(B)
        for n in range(L - 1, -1, -1):
            A = A - p[:, None] * dl[n] / 2                                # flight after kick n
            al = 1 / (2 * s2) - A
            Bf = B + 1j * f[n][None, :]
            C = C + Bf ** 2 / (4 * al) - 0.5 * np.log(2 * al * s2)
            B = B + A * Bf / al
            A = A + A ** 2 / al
        return np.exp(C)                                                  # theta = 0 before the first kick

    def spectrum_exact(self, j, v, vplane, tau, omega):
        """Chat(omega) = Int exp(-i omega sigma) C(sigma) dsigma for kind 'quad' (exact)."""
        assert self.kind == 'quad'
        gr = self._grid(j, vplane, tau)
        if gr is None:
            return np.zeros(len(omega), complex)
        Z, xd, xx, wx, yy, wy, envx, envy, _ = gr
        k = self.k; L = j + 1
        zl = self.zc[:L][:, None]; vl = np.asarray(v[:L], float)[:, None]
        dl = np.full(L, self.dz); dl[-1] = Z - self.zc[L - 1]
        fx = k * (xx[None, :] * (1 - zl / Z) + (xd * zl / Z + vl * tau))
        fy = k * (yy[None, :] * (1 - zl / Z))
        p = 1j * np.asarray(omega, float)
        ux = self._riccati(fx, p, dl); uy = self._riccati(fy, p, dl)
        hx = np.exp(envx)[None, :] * ux; hy = np.exp(envy)[None, :] * uy          # one leg incl. beam envelope
        Sx = wx[None, :] * hx * hx[:, ::-1]
        Sy = wy[None, :] * hy * hy[:, ::-1]
        pref = (k / (2 * math.pi * Z)) ** 2
        return Sx.sum(axis=1) * Sy.sum(axis=1) * pref

    def delay_density_exact(self, j, v, vplane, taus, u, dsig=1.0, nsig_pow=13):
        """As delay_density for kind 'quad', by FFT of the exact spectrum (sigma grid 0 .. 2^nsig_pow dsig)."""
        N = 2 ** nsig_pow
        om = 2 * np.pi * np.fft.fftfreq(N, d=dsig)
        keep = np.abs(om) * 2 * GATE_SD < 9.0                            # gate (path sd 2 GATE_SD) kills the rest
        out = np.zeros((len(taus), len(u)))
        sig = np.arange(N) * dsig
        for it, tau in enumerate(taus):
            Ch = np.zeros(N, complex)
            Ch[keep] = self.spectrum_exact(j, v, vplane, tau, om[keep])
            Ch *= np.exp(-0.5 * (om * 2 * GATE_SD) ** 2)
            Cs = np.real(np.fft.ifft(Ch)) / dsig                          # C(sigma) per um of sigma
            sw = np.where(sig < N * dsig / 2, sig, sig - N * dsig)      # wrap negative sigma (gate tail)
            o = np.argsort(sw)
            out[it] = 2 * np.interp(2 * u, sw[o], Cs[o], left=0.0, right=0.0)
        return out


def deposit(u, mu, sd, w, fac=1.15):
    """Sum_i w_i N(u; mu_i, sd_i^2) on the uniform grid u: sd in log bins (ratio fac, split linearly), means deposited
    linearly on the grid, one FFT convolution per sd bin. Weight with mu outside the grid is dropped."""
    du = u[1] - u[0]; n = len(u)
    s0 = float(sd.min()); nb = int(math.ceil(math.log(max(sd.max() / s0, 1.0000001)) / math.log(fac))) + 1
    t = np.log(sd / s0) / math.log(fac); b0 = np.clip(np.floor(t).astype(int), 0, nb - 1); fb = np.clip(t - b0, 0, 1)
    iu = (mu - u[0]) / du; ok = (iu >= 0) & (iu <= n - 1.000001)
    i0 = np.floor(iu[ok]).astype(int); fu = iu[ok] - i0
    nfft = 1 << int(math.ceil(math.log2(2 * n)))
    f = np.fft.rfftfreq(nfft, d=du) * 2 * math.pi
    out = np.zeros(n)
    for bb, wb in ((b0, 1 - fb), (np.minimum(b0 + 1, nb - 1), fb)):
        ww = (w * wb)[ok]; bk = bb[ok]
        for kb in np.unique(bk):
            s = bk == kb
            h = np.bincount(i0[s], ww[s] * (1 - fu[s]), minlength=n + 1)[:n + 1]
            h[1:] += np.bincount(i0[s], ww[s] * fu[s], minlength=n)[:n]
            h = h[:n] / du
            sdb = s0 * fac ** kb
            out += np.fft.irfft(np.fft.rfft(h, nfft) * np.exp(-0.5 * (f * sdb) ** 2), nfft)[:n]
    return out


def gate_profile(Zp, D, u, Zg, zcut=None):
    """G(Z_g) = Int dz_m D(z_m, Z_g - z_m): planes Zp (ascending), D (nplane, ..., len(u)) -> (len(Zg), ...).
    Linear interpolation in z_m at fixed u on a 0.5 um z_m grid; below the first plane D of the first plane.
    zcut: no turnaround deeper than zcut (medium bottom, for gates below the medium); None: as before (z_m up to
    Z_g + 6 GATE_SD, deeper than the last plane taken from the last plane)."""
    du = u[1] - u[0]
    zm = np.arange(0.25, max(Zg) + 0.5, 0.5)
    out = np.zeros((len(Zg),) + D.shape[1:-1])
    Dflat = D.reshape(len(Zp), -1, len(u))
    for ig, zg in enumerate(Zg):
        z = zm[zm < zg + 6 * GATE_SD]
        if zcut is not None:
            z = z[z <= zcut]
        uu = zg - z
        iu = (uu - u[0]) / du
        ok = (iu >= 0) & (iu <= len(u) - 1.000001)
        z, iu = z[ok], iu[ok]
        i0 = np.floor(iu).astype(int); fu = iu - i0
        jz = np.interp(z, Zp, np.arange(len(Zp)))
        j0 = np.clip(np.floor(jz).astype(int), 0, len(Zp) - 2); fz = np.clip(jz - j0, 0, 1)
        val = ((1 - fz) * (1 - fu))[None, :] * Dflat[j0, :, i0].T + ((1 - fz) * fu)[None, :] * Dflat[j0, :, i0 + 1].T \
            + (fz * (1 - fu))[None, :] * Dflat[j0 + 1, :, i0].T + (fz * fu)[None, :] * Dflat[j0 + 1, :, i0 + 1].T
        out[ig] = (val.sum(axis=1) * 0.5).reshape(D.shape[1:-1])
    return out
