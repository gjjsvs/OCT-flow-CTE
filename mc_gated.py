"""Coherence-gated OCT Monte Carlo (stage D): volume backscattering, path-length gate, heterodyne single-mode detection.

Replaces the prescribed backscattering plane of mc_transport.py by the real OCT situation:
  - every scattering event uses the full phase function (backward hemisphere included); there is no special
    backscatterer and no plane;
  - depth is assigned by the coherence gate on the optical path length: gate depth Z_g = L_opt / (2 n);
  - detection is heterodyne with the same Gaussian mode as the source (w0 at depth zf, reciprocity);
  - the output is the gated field autocorrelation, ladder level (cross terms between paths averaged out):

        G(Z, tau) = sum_paths |a|^2 |gamma_c(L - 2 n Z)|^2 exp(+i Omega tau),
        Omega     = sum_events k (s_out - s_in)_x v(z_e)        (total Doppler shift of the path, rad/s)

    G(Z, 0) is the mean OCT power <|i|^2> at gate depth Z. The sign convention exp(+i Omega tau) matches
    mc_transport.py (there G = A_in A_det with exp(-i tau psi) per leg, psi_in + psi_det = -Omega).

Estimator: forward walk from the source mode with exact kinematics and analog sampling (weight 1, no absorption),
plus next-event estimation (NEE) into the detection mode at every vertex e:

        c_e = I_det(r_e) * p(s_in . s*) * exp(-mus * l*) * (lambda/n)^2

  s*      exit direction, drawn from the detection mode's angular distribution at r_e (Gaussian-beam Wigner
          function, conditional on position): it enters Omega through the last momentum transfer, so it must be
          sampled, not fixed to -z (otherwise half of the single-scattering transit decay is lost);
  l*      straight distance from r_e to the surface along s*;
  I_det   areal density of the mode at depth z_e (normalised to unit power, free space);
  p       phase function per steradian (normalised over 4 pi);
  (lambda/n)^2  etendue of a single mode: makes c_e a heterodyne efficiency (dimensionless).
Each detected path has exactly one last vertex, so every path is counted once. Photons that physically leave
through the surface are NOT scored (that would double count). The walk continues after each NEE.

Gate: Z_g = (L + l*)/2 (geometric; n cancels). Gaussian source spectrum, FWHM dlam around lam0, gives
|gamma_c|^2 as a Gaussian in depth with FWHM (2 ln2/pi) lam0^2/dlam / n / sqrt(2) (4.0 um for 100 nm at 1310 nm
in n = 1.326). Contributions are tallied on a fine Z_g grid and convolved with this window afterwards (exact).

Bottom of the channel (z > Dch): 'matched'  index-matched, non-scattering: photons are lost;
                                  'static'   same scattering medium, no motion (v = 0);
                                  'static' with mus_bottom: same phase function and refractive index, scattering
                                  coefficient mus_bottom (two-layer free-path sampling; junction density mus(z_j);
                                  junction (track) estimator only; added 3 Dec 2026, asked by Gijs).
Flow profile in the channel: profile 'poly' (1 - u^2)(1 - skew u), u = 2z/Dch - 1, or the out-of-family test profiles of
kernel_closure.xprofile ('skewexp', 'blunt3'), all scaled to maximum vmax.
Paths are stopped when their geometric length exceeds 2 (Zmax + 6 sigma_gate): they can no longer reach any gate.
Tilted beam (tilt, degrees, inside the medium; 15 Dec 2026, asked by Gijs; track estimator only): the mode's axis is
(sin tilt, 0, cos tilt), tilted along the flow, entering at the origin; the medium, the flow and the junction slabs keep
the frame of the channel. The path length is counted from the plane through the origin perpendicular to the axis (the
top is index-matched), so that Z_g is the distance along the beam and the gate is a disc perpendicular to it; the
lateral bins are centred on the axis at every depth (x - z tan(tilt)). tilt = 0 leaves the code path unchanged.

Diagnostic tallies (weighted by the NEE contribution, per coarse Z_g bin of 20 um):
  zmax  deepest vertex of the path            -> depth-misassignment kernel P(z_max | Z_g)
  n30, n60, n90  number of events (including the last one) scattering by more than 30, 60, 90 degrees
  order          mean number of scattering events
Statistical errors: contributions are split into ngroups independent groups (batches round-robin).
"""
import math
import numpy as np
from typing import Any, Callable, ClassVar
from mc_core import LAM0, NIDX
from mc_transport import _scatter_add
from phasefn import _TH, _trapz


def pdf_table(pf, k):
    """Phase function per steradian on the fine theta grid _TH, normalised to 1 over 4 pi."""
    th = _TH
    if hasattr(pf, 'pdf'):
        p = pf.pdf(th)
    elif hasattr(pf, 'theta'):
        p = np.interp(th, pf.theta, pf.p)
    elif hasattr(pf, 'rho0'):                                  # Gauss-Born
        q = 2 * k * np.sin(th / 2); p = np.exp(-(q * pf.rho0) ** 2 / 4)
    else:
        raise ValueError('phase function without pdf')
    p = p / (2 * math.pi * _trapz(p * np.sin(th), th))
    return th, p


class MCG:
    _walks_track: ClassVar[Callable[..., Any]]      # defined below the class, bound as MCG._walks_track

    def __init__(self, mus, Zp, pf, Dch=2000.0, vmax=5e3, w0=30.0, zf=1000.0, bottom='matched', dlam=0.100,
                 lam0=LAM0, nidx=NIDX, xp=np, hfine=0.5, coarse=20.0, ngroups=8, wide=(30.0, 60.0, 90.0), nwmax=24,
                 skew=0.0, profile='poly', mus_bottom=None, tilt=0.0):
        assert bottom in ('matched', 'static')
        assert profile in ('poly', 'skewexp', 'blunt3')
        assert profile == 'poly' or skew == 0.0
        assert mus_bottom is None or bottom == 'static'
        self.xp = xp
        self.tilt = math.radians(tilt); self.tt = math.tan(self.tilt)
        self.skew = skew                                   # profile (1 - u^2)(1 - skew u), max vmax (invert_global.vprof)
        self.profile = profile
        uu = np.linspace(-1, 1, 200001)
        self._vnorm = 1.0 if skew == 0.0 else float(((1 - uu * uu) * (1 - skew * uu)).max())
        if profile != 'poly':                              # as kernel_closure.xprofile: maximum on 20001 points over [0, Dch]
            self._vnorm = float(self._xraw(np.linspace(0.0, Dch, 20001), Dch, np).max())
        self.k = 2 * math.pi * nidx / lam0
        self.mus = mus * 1e-3
        self.mus2 = self.mus if mus_bottom is None else mus_bottom * 1e-3   # below Dch (static bottom only)
        self.Zp = np.asarray(Zp, float)
        self.Dch, self.vmax, self.w0, self.zf, self.bottom = Dch, vmax, w0, zf, bottom
        self.pf = pf
        th, p = pdf_table(pf, self.k)
        self._ptab = (xp.asarray(np.cos(th)[::-1].copy()), xp.asarray(p[::-1].copy()))   # increasing cos
        self.etendue = (lam0 / nidx) ** 2
        fw_amp = 2 * math.log(2) / math.pi * lam0 ** 2 / dlam / nidx          # FWHM of |gamma_c| in depth
        self.fwhm_gate = fw_amp / math.sqrt(2)                                 # FWHM of |gamma_c|^2 in depth
        self.sig_gate = self.fwhm_gate / (2 * math.sqrt(2 * math.log(2)))
        self.ztop = float(self.Zp.max() + 6 * self.sig_gate)
        self.Lmax = 2 * self.ztop
        self.h = hfine
        self.nf = int(math.ceil(self.ztop / hfine)) + 1
        self.coarse = coarse
        self.nc = int(math.ceil(self.ztop / coarse)) + 1
        self.nzm = int(math.ceil(0.5 * self.Lmax / coarse)) + 1               # zmax bins
        self.ngroups = ngroups
        self.cw = [math.cos(math.radians(a)) for a in wide]
        self.wide = wide; self.nwmax = nwmax
        self.sth = 1.0 / (self.k * w0)                                         # angular std per axis of the mode

    # ------------------------------------------------------------------ medium and mode
    def _xraw(self, z, D, xp):
        x = z / D
        if self.profile == 'skewexp':
            return (1 - x) * (1 - xp.exp(-x / 0.1))
        return 1 - xp.abs(2 * x - 1) ** 3                  # blunt3

    def v(self, z):
        xp = self.xp
        u = 2 * z / self.Dch - 1
        if self.profile != 'poly':
            return xp.where((z > 0) & (z < self.Dch), (self.vmax / self._vnorm) * self._xraw(z, self.Dch, xp), 0.0)
        if self.skew == 0.0:
            return xp.where((z > 0) & (z < self.Dch), self.vmax * (1 - u * u), 0.0)
        return xp.where((z > 0) & (z < self.Dch), (self.vmax / self._vnorm) * (1 - u * u) * (1 - self.skew * u), 0.0)

    def _mus_at(self, z):
        """Scattering coefficient at depth z (1/um); the scalar self.mus for a homogeneous medium (bit-identical)."""
        if self.mus2 == self.mus:
            return self.mus
        return self.xp.where(z < self.Dch, self.mus, self.mus2)

    def _flight(self, rs, z0, sz):
        """Free path from depth z0 along a direction with z component sz. Homogeneous: -log(1 - xi) / mus (the previous
        code, same random numbers). Two layers (mus above Dch, mus2 below): optical depth tau = -log(1 - xi); the
        straight flight crosses the plane z = Dch at most once, so ell = tau / m1 if that stays in the start layer,
        otherwise d_I + (tau - m1 d_I) / m2 with d_I the distance to the plane (m1, m2: start and other layer)."""
        xp = self.xp
        tau = -xp.log(1 - rs.random_sample(len(z0)))
        if self.mus2 == self.mus:
            return tau / self.mus
        up = z0 < self.Dch
        m1 = xp.where(up, self.mus, self.mus2); m2 = xp.where(up, self.mus2, self.mus)
        toward = xp.where(up, sz > 0, sz < 0)
        dI = xp.where(toward, (self.Dch - z0) / xp.where(toward, sz, 1.0), xp.inf)
        ell = tau / m1
        return xp.where(toward & (ell > dI), dI + (tau - m1 * xp.where(toward, dI, 0.0)) / m2, ell)

    def p_of(self, ct):
        c, p = self._ptab
        return self.xp.interp(ct, c, p)

    def _launch(self, rs, B):
        """Gaussian beam, waist w0 at z = zf: Wigner function sampled at the waist, rays traced back to z = 0."""
        xp, k = self.xp, self.k
        X = rs.standard_normal((2, B)) * (self.w0 / 2)
        st = rs.standard_normal((2, B)) * self.sth
        sz = xp.sqrt(1 - (st ** 2).sum(axis=0))
        s = xp.concatenate([st, sz[None]], axis=0)
        r = xp.concatenate([X - st * (self.zf / sz), xp.zeros((1, B))], axis=0)
        return r, s

    def _launch_tilt(self, rs, B):
        """_launch for the tilted beam: rays of the mode on the plane through the origin perpendicular to the axis,
        rotated about y (axis -> (sin tilt, 0, cos tilt)) and traced to the surface z = 0. Returns r, s and the signed
        path length from that plane to the surface."""
        xp = self.xp; c, sn = math.cos(self.tilt), math.sin(self.tilt)
        r, s = self._launch(rs, B)
        rot = lambda q: xp.stack([q[0] * c + q[2] * sn, q[1], -q[0] * sn + q[2] * c])
        r = rot(r); s = rot(s)
        t = -r[2] / s[2]
        r = r + s * t; r[2] = 0.0
        return r, s, t

    def _mode_at(self, rs, R):
        """Detection mode at points R (3, N): areal density I (1/um^2) and a downward mode direction t drawn from
        the conditional angular distribution (paraxial Gaussian-beam Wigner function, per transverse axis)."""
        xp = self.xp
        d = R[2] - self.zf
        s2 = self.sth ** 2
        V = self.w0 ** 2 / 4 + s2 * d * d                                    # variance of position at depth z
        I = xp.exp(-(R[0] ** 2 + R[1] ** 2) / (2 * V)) / (2 * math.pi * V)
        m = (s2 * d / V)[None] * R[:2]
        sd = xp.sqrt(s2 * (self.w0 ** 2 / 4) / V)
        tt = m + sd[None] * rs.standard_normal(R[:2].shape)
        tz = xp.sqrt(xp.clip(1 - (tt ** 2).sum(axis=0), 1e-12, None))
        return I, xp.concatenate([tt, tz[None]], axis=0)

    def _rotate(self, rs, s):
        xp = self.xp
        B = s.shape[1]
        ct = self.pf.sample_ct(rs, B, xp); st = xp.sqrt(xp.clip(1 - ct * ct, 0, None))
        ph = 2 * math.pi * rs.random_sample(B)
        a = xp.where(xp.abs(s[0]) < 0.9, 1.0, 0.0)
        ax = xp.stack([a, 1 - a, xp.zeros_like(a)])
        e1 = xp.cross(s.T, ax.T).T
        e1 /= xp.sqrt((e1 ** 2).sum(axis=0))
        e2 = xp.cross(s.T, e1.T).T
        sn = ct * s + st * (xp.cos(ph) * e1 + xp.sin(ph) * e2)
        return sn / xp.sqrt((sn ** 2).sum(axis=0)), ct

    # ------------------------------------------------------------------ run
    def run_nee(self, taus, nphot, batch, seed=1, verbose=True):
        assert self.mus2 == self.mus, 'NEE: homogeneous medium only'
        xp, k = self.xp, self.k
        T = len(taus); TA = xp.asarray(np.asarray(taus, float))
        NG, nf, nc, nzm, nw = self.ngroups, self.nf, self.nc, self.nzm, self.nwmax + 1
        Hre = xp.zeros(NG * nf * T); Him = xp.zeros(NG * nf * T)
        W0c = xp.zeros(nc); Word = xp.zeros(nc); Wz2 = xp.zeros(nc)
        Hzm = xp.zeros(nc * nzm)
        Hw = xp.zeros((len(self.cw), nc * nw))
        stats = dict(events=0.0, top=0.0, bottom=0.0, side=0.0, maxlen=0.0)
        rs = xp.random.RandomState(seed * 7919 + 11)
        tidx = xp.arange(T)
        done = 0; ib = 0
        while done < nphot:
            B = min(batch, nphot - done); grp = ib % NG
            R, s = self._launch(rs, B)
            L = xp.zeros(B); Om = xp.zeros(B); zmax = xp.zeros(B); nev = xp.zeros(B)
            NW = xp.zeros((len(self.cw), B))
            while R.shape[1] > 0:
                n = R.shape[1]
                ell = -xp.log(1 - rs.random_sample(n)) / self.mus
                R = R + s * ell; L = L + ell
                top = R[2] < 0
                bot = (R[2] > self.Dch) if self.bottom == 'matched' else xp.zeros(n, bool)
                far = L > self.Lmax
                rperp = xp.sqrt(R[0] ** 2 + R[1] ** 2)
                side = (rperp - 150.0) > (self.Lmax - L)          # cannot come back to the mode within the budget
                alive = ~(top | bot | far | side)
                stats['top'] += float(top.sum()); stats['bottom'] += float((bot & ~top).sum())
                stats['maxlen'] += float((far & ~top & ~bot).sum()); stats['side'] += float((side & ~top & ~bot & ~far).sum())
                if not bool(alive.all()):
                    R, s, L, Om, zmax, nev, NW = R[:, alive], s[:, alive], L[alive], Om[alive], zmax[alive], nev[alive], NW[:, alive]
                n = R.shape[1]
                if n == 0:
                    break
                stats['events'] += n
                zmax = xp.maximum(zmax, R[2]); nev = nev + 1
                vz = self.v(R[2])
                # ---- next-event estimation into the detection mode
                I, t = self._mode_at(rs, R)
                ss = -t                                             # exit direction (upward)
                ct = (s * ss).sum(axis=0)
                lst = R[2] / t[2]
                Zg = 0.5 * (L + lst)
                c = I * self.p_of(ct) * xp.exp(-self.mus * lst) * self.etendue
                ok = (Zg < self.ztop) & (c > 0)
                if bool(ok.any()):
                    ci = c[ok]; Zgi = Zg[ok]
                    Omi = Om[ok] + k * (ss[0, ok] - s[0, ok]) * vz[ok]
                    jf = xp.clip(xp.floor(Zgi / self.h).astype(xp.int64), 0, nf - 1)
                    ph = Omi[:, None] * TA[None, :]
                    flat = ((grp * nf + jf)[:, None] * T + tidx[None, :]).ravel()
                    _scatter_add(xp, Hre, flat, (ci[:, None] * xp.cos(ph)).ravel())
                    _scatter_add(xp, Him, flat, (ci[:, None] * xp.sin(ph)).ravel())
                    jc = xp.clip(xp.floor(Zgi / self.coarse).astype(xp.int64), 0, nc - 1)
                    _scatter_add(xp, W0c, jc, ci)
                    _scatter_add(xp, Word, jc, ci * nev[ok])
                    jz = xp.clip(xp.floor(zmax[ok] / self.coarse).astype(xp.int64), 0, nzm - 1)
                    _scatter_add(xp, Hzm, jc * nzm + jz, ci)
                    _scatter_add(xp, Wz2, jc, ci * zmax[ok])
                    for iw, cw in enumerate(self.cw):
                        nw_i = xp.clip(NW[iw, ok] + (ct[ok] < cw), 0, self.nwmax).astype(xp.int64)
                        _scatter_add(xp, Hw[iw], jc * nw + nw_i, ci)
                # ---- real scattering event
                sn, cts = self._rotate(rs, s)
                Om = Om + k * (sn[0] - s[0]) * vz
                for iw, cw in enumerate(self.cw):
                    NW[iw] = NW[iw] + (cts < cw)
                s = sn
            done += B; ib += 1
            if verbose:
                print(f'  {done}/{nphot} photons', flush=True)
        get = (lambda u: u.get()) if hasattr(Hre, 'get') else (lambda u: u)
        H = (get(Hre) + 1j * get(Him)).reshape(NG, nf, T)
        nper = np.array([sum(min(batch, nphot - i * batch) for i in range(g, (nphot + batch - 1) // batch, NG))
                         for g in range(NG)], float)
        zf_ = (np.arange(nf) + 0.5) * self.h
        K = np.exp(-(self.Zp[:, None] - zf_[None, :]) ** 2 / (2 * self.sig_gate ** 2))   # |gamma_c|^2, peak 1
        Gg = np.einsum('pf,gft->gpt', K, H) / np.maximum(nper, 1)[:, None, None]
        G = np.einsum('pf,ft->pt', K, H.sum(axis=0)) / nphot
        okg = nper > 0
        sigG = Gg[okg].std(axis=0) / math.sqrt(max(okg.sum() - 1, 1))
        W0c, Word, Wz2, Hzm, Hw = (get(u) for u in (W0c, Word, Wz2, Hzm, Hw))
        st = {kk: vv / nphot for kk, vv in stats.items()}
        return dict(G=G, Ggroups=Gg, sigG=sigG, P0=np.real(G[:, 0]), Z=self.Zp, taus=np.asarray(taus),
                    zfine=zf_, H0fine=np.real(H.sum(axis=0)[:, 0]) / nphot,
                    coarse=self.coarse, W0c=W0c / nphot, order=Word / np.maximum(W0c, 1e-300),
                    zmax_mean=Wz2 / np.maximum(W0c, 1e-300), Hzmax=Hzm.reshape(nc, nzm) / nphot,
                    Hwide=Hw.reshape(len(self.cw), nc, nw) / nphot, wide=np.array(self.wide),
                    fwhm_gate=self.fwhm_gate, bottom=self.bottom, events_per_photon=st['events'],
                    frac_top=st['top'], frac_bottom=st['bottom'], frac_side=st['side'], frac_maxlen=st['maxlen'])

    # ================================================================== junction estimator (default)
    def _walks(self, rs, B, NJ, dzj, u0, kill_lat=150.0):
        """B analog walks from the Gaussian mode. Records the FIRST crossing of every junction plane
        z_j = (j + u0) dzj (j < NJ; u0 random per batch): lateral bin, direction, path length so far, Doppler sum of the events so far,
        number of events and wide-angle counts so far. First crossings are the only ones at which the walk has never
        been deeper, which is the condition for the junction to be the deepest vertex of the joined path."""
        xp, k = self.xp, self.k
        R, s = self._launch(rs, B)
        L = xp.zeros(B); Om = xp.zeros(B); nev = xp.zeros(B); jr = xp.zeros(B, dtype=xp.int64)
        NW = xp.zeros((len(self.cw), B))
        out = dict(key=[], d=[], L=[], Om=[], nev=[], NW=[])
        nb1 = self.nb1
        while R.shape[1] > 0:
            n = R.shape[1]
            ell = self._flight(rs, R[2], s[2])
            z0 = R[2]; z1 = z0 + s[2] * ell
            j1 = xp.floor(xp.minimum(z1, self.zjmax) / dzj - u0).astype(xp.int64)
            j1 = xp.minimum(j1, NJ - 1)
            nc = xp.maximum(j1 - jr + 1, 0)
            tot = int(nc.sum())
            if tot > 0:
                cs = xp.cumsum(nc)
                ci = xp.arange(tot)
                pi = xp.searchsorted(cs, ci, side='right')
                jj = jr[pi] + (ci - (cs[pi] - nc[pi]))
                zj = (jj + u0) * dzj
                t_ = (zj - z0[pi]) / s[2, pi]
                xc = R[0, pi] + s[0, pi] * t_; yc = R[1, pi] + s[1, pi] * t_
                Lc = L[pi] + t_
                ok = Lc <= (self.Lmax - zj)                     # the other leg needs at least z_j
                ix = xp.searchsorted(self.E, xc) - 1; iy = xp.searchsorted(self.E, yc) - 1
                ok &= (ix >= 0) & (ix < nb1) & (iy >= 0) & (iy < nb1)
                if bool(ok.any()):
                    out['key'].append(((jj * nb1 + ix) * nb1 + iy)[ok])
                    out['d'].append(s[:, pi][:, ok]); out['L'].append(Lc[ok]); out['Om'].append(Om[pi][ok])
                    out['nev'].append(nev[pi][ok]); out['NW'].append(NW[:, pi][:, ok])
                jr = xp.maximum(jr, j1 + 1)
            R = R + s * ell; L = L + ell
            top = R[2] < 0
            bot = (R[2] > self.Dch) if self.bottom == 'matched' else xp.zeros(n, bool)
            zrec = jr * dzj                                       # deepest recorded plane (upper bound)
            far = (L > (self.Lmax - zrec)) | (jr >= NJ)
            rperp = xp.sqrt(R[0] ** 2 + R[1] ** 2)
            side = (rperp - kill_lat) > (self.Lmax - L)
            alive = ~(top | bot | far | side)
            if not bool(alive.all()):
                R, s, L, Om, nev, jr, NW = R[:, alive], s[:, alive], L[alive], Om[alive], nev[alive], jr[alive], NW[:, alive]
            if R.shape[1] == 0:
                break
            vz = self.v(R[2])
            sn, cts = self._rotate(rs, s)
            Om = Om + k * (sn[0] - s[0]) * vz
            nev = nev + 1
            for iw, cw in enumerate(self.cw):
                NW[iw] = NW[iw] + (cts < cw)
            s = sn
        if not out['key']:
            return None
        return dict(key=xp.concatenate(out['key']), d=xp.concatenate(out['d'], axis=1), L=xp.concatenate(out['L']),
                    Om=xp.concatenate(out['Om']), nev=xp.concatenate(out['nev']), NW=xp.concatenate(out['NW'], axis=1))

    def run(self, taus, nphot, batch, seed=1, dzj=5.0, mpair=4, chunk=1 << 21, bin_a=10.0, bin_dt=0.05, xmax=6000.0, szmin=0.02, diag=0, cap_deg=0.0, estimator='track', hp=2.5,
            verbose=True):
        """Junction estimator. Every detected path has a unique deepest vertex v_m. Split there:
             source walk  : launch -> first crossing of the plane through v_m (never deeper before),
             detector walk: launch from the (identical) detection mode -> first crossing of the same plane,
             junction     : a scattering event at the crossing, density mus dzj / |s_z| per walk crossing, turning
                            the source direction d_a into -d_b with the full phase function p(-d_a . d_b).
           G(Z, tau) = (lambda/n)^2 sum_j sum_bins (1/A_bin) < sum_a sum_b  w_a w_b mus dzj p(-d_a.d_b)
                         |gamma_c(L_a + L_b - 2Z)|^2 exp(i tau [Om_a + Om_b + k(-d_b,x - d_a,x) v(z_j)]) >,
             w = 1/max(|s_z|, szmin). Source and detector crossings are paired within the same plane and lateral bin
           (sinh-spaced bins as in mc_transport), mpair random detector partners per source crossing, weight
           count/mpair. Each path is counted once (unique deepest vertex). Biases: lateral binning (as in the plane
           model) and the junction-plane spacing dzj (quadrature in depth)."""
        xp, k = self.xp, self.k
        assert self.tilt == 0.0 or estimator == 'track', 'tilted beam: track estimator only'
        self.E = xp.asarray(np.concatenate([[-np.inf], np.array([])]))   # placeholder, replaced below
        from mc_core import sinh_edges
        edges = sinh_edges(bin_a, bin_dt, xmax)
        self.E = xp.asarray(edges); self.nb1 = len(edges) - 1
        w = np.diff(edges); area = xp.asarray((w[:, None] * w[None, :]).ravel())
        self.zjmax = min(self.ztop, self.Dch) if self.bottom == 'matched' else self.ztop
        NJ = int(math.floor(self.zjmax / dzj)) - 1
        self.estimator = estimator
        nbin = self.nb1 * self.nb1
        T = len(taus); TA = xp.asarray(np.asarray(taus, float))
        NG, nf, nc, nzm, nw = self.ngroups, self.nf, self.nc, self.nzm, self.nwmax + 1
        Hre = xp.zeros(NG * nf * T); Him = xp.zeros(NG * nf * T)
        W0c = xp.zeros(nc); Word = xp.zeros(nc); Wz2 = xp.zeros(nc)
        Hzm = xp.zeros(nc * nzm); Hw = xp.zeros((len(self.cw), nc * nw)); Wcap = xp.zeros(nc)
        rs = xp.random.RandomState(seed * 7919 + 11)
        tidx = xp.arange(T)
        ncross = [0, 0]; npairs = 0
        self.diag_rows = []
        self.ct_edges = [0.0, 0.5, 0.866, 0.966, 0.996]          # turn angle > 90, 60-90, 30-60, 15-30, 5-15, < 5 deg
        self.Wct = xp.zeros(self.nc * (len(self.ct_edges) + 1))
        done = 0; ib = 0; nper = np.zeros(NG)
        while done < nphot:
            B = min(batch, nphot - done); grp = ib % NG
            u0 = float(rs.random_sample())
            if estimator == 'track':
                A = self._walks_track(rs, B, NJ, dzj, u0, hp=hp); D = self._walks_track(rs, B, NJ, dzj, u0, hp=hp)
            else:
                A = self._walks(rs, B, NJ, dzj, u0); D = self._walks(rs, B, NJ, dzj, u0)
            if A is not None and D is not None:
                ncross[0] += len(A['L']); ncross[1] += len(D['L'])
                o = xp.argsort(D['key']); Dk = D['key'][o]
                lo = xp.searchsorted(Dk, A['key'], side='left'); hi = xp.searchsorted(Dk, A['key'], side='right')
                cnt = hi - lo
                has = cnt > 0
                iall = xp.nonzero(has)[0]
                CH = max(1, chunk // mpair)
                for c0 in range(0, len(iall), CH):
                    ia = xp.repeat(iall[c0:c0 + CH], mpair)
                    ib_ = o[lo[ia] + xp.floor(rs.random_sample(len(ia)) * cnt[ia]).astype(xp.int64)]
                    npairs += len(ia)
                    da = A['d'][:, ia].astype(xp.float64); db = D['d'][:, ib_].astype(xp.float64)
                    jpl = A['key'][ia] // nbin; bins = A['key'][ia] % nbin
                    zj = (jpl + u0) * dzj
                    ct = -(da * db).sum(axis=0)
                    pj = self.p_of(ct)
                    if cap_deg > 0:
                        pcap = float(self.p_of(xp.asarray([math.cos(math.radians(cap_deg))]))[0])
                        pjc = xp.minimum(pj, pcap)
                    else:
                        pjc = pj
                    if estimator == 'track':
                        zj = A['z'][ia].astype(xp.float64)    # junction depth: the source piece (cell of size dzj)
                    musj = self._mus_at(zj)                   # scattering density at the junction (scalar if homogeneous)
                    if estimator == 'track':                  # lengths of the two track pieces in the cell / cell volume
                        w0_ = A['ell'][ia].astype(xp.float64) * D['ell'][ib_] / dzj * musj * cnt[ia] / mpair / area[bins] * self.etendue / B / B
                    else:                                     # first plane crossings: lengths dzj/|s_z|
                        w0_ = (1 / xp.maximum(xp.abs(da[2]), szmin)) * (1 / xp.maximum(xp.abs(db[2]), szmin)) \
                            * musj * dzj * cnt[ia] / mpair / area[bins] * self.etendue / B / B
                    wgt = w0_ * pjc
                    if cap_deg > 0:
                        jcl = xp.clip(xp.floor(0.5 * (A['L'][ia] + D['L'][ib_]) / self.coarse).astype(xp.int64), 0, nc - 1)
                        _scatter_add(xp, Wcap, jcl, w0_ * (pj - pjc))
                    Zg = 0.5 * (A['L'][ia].astype(xp.float64) + D['L'][ib_])
                    Om = A['Om'][ia].astype(xp.float64) + D['Om'][ib_] + k * (-db[0] - da[0]) * self.v(zj)
                    ok = Zg < self.ztop
                    wgt, Zg, Om, zj = wgt[ok], Zg[ok], Om[ok], zj[ok]
                    ia, ib_, ct = ia[ok], ib_[ok], ct[ok]
                    if diag:
                        cls = xp.searchsorted(xp.asarray(self.ct_edges), ct)
                        jc_ = xp.clip(xp.floor(Zg / self.coarse).astype(xp.int64), 0, nc - 1)
                        _scatter_add(xp, self.Wct, jc_ * (len(self.ct_edges) + 1) + cls, wgt)
                    if diag and len(wgt) > 0:
                        top = xp.argsort(wgt)[-diag:]
                        g_ = (lambda u: u.get()) if hasattr(wgt, 'get') else (lambda u: u)
                        self.diag_rows.append(np.stack([g_(x[top]) for x in (wgt, Zg, zj, ct, xp.abs(A['d'][2, ia]), xp.abs(D['d'][2, ib_]), cnt[ia].astype(float))], axis=1))
                    jf = xp.clip(xp.floor(Zg / self.h).astype(xp.int64), 0, nf - 1)
                    step = max(1, (1 << 22) // T)
                    for s0 in range(0, len(wgt), step):
                        sl = slice(s0, s0 + step)
                        ph = Om[sl, None] * TA[None, :]
                        flat = ((grp * nf + jf[sl])[:, None] * T + tidx[None, :]).ravel()
                        _scatter_add(xp, Hre, flat, (wgt[sl, None] * xp.cos(ph)).ravel())
                        _scatter_add(xp, Him, flat, (wgt[sl, None] * xp.sin(ph)).ravel())
                    jc = xp.clip(xp.floor(Zg / self.coarse).astype(xp.int64), 0, nc - 1)
                    order = A['nev'][ia].astype(xp.float64) + D['nev'][ib_] + 1
                    _scatter_add(xp, W0c, jc, wgt); _scatter_add(xp, Word, jc, wgt * order)
                    _scatter_add(xp, Wz2, jc, wgt * zj)
                    jz = xp.clip(xp.floor(zj / self.coarse).astype(xp.int64), 0, nzm - 1)
                    _scatter_add(xp, Hzm, jc * nzm + jz, wgt)
                    for iw, cw in enumerate(self.cw):
                        nwi = xp.clip(A['NW'][iw, ia].astype(xp.int64) + D['NW'][iw, ib_] + (ct < cw), 0, self.nwmax).astype(xp.int64)
                        _scatter_add(xp, Hw[iw], jc * nw + nwi, wgt)
            nper[grp] += 1
            done += B; ib += 1
            if verbose and (ib % max(1, -(-nphot // batch) // 10) == 0 or done >= nphot):
                print(f'  {done}/{nphot} walk pairs', flush=True)
        get = (lambda u: u.get()) if hasattr(Hre, 'get') else (lambda u: u)
        H = (get(Hre) + 1j * get(Him)).reshape(NG, nf, T)
        nbat = ib
        zf_ = (np.arange(nf) + 0.5) * self.h
        K = np.exp(-(self.Zp[:, None] - zf_[None, :]) ** 2 / (2 * self.sig_gate ** 2))
        Gg = np.einsum('pf,gft->gpt', K, H) / np.maximum(nper, 1)[:, None, None]     # per-batch mean, per group
        G = np.einsum('pf,ft->pt', K, H.sum(axis=0)) / nbat
        okg = nper > 0
        sigG = Gg[okg].std(axis=0) / math.sqrt(max(okg.sum() - 1, 1))
        W0c, Word, Wz2, Hzm, Hw, Wcap = (get(u) for u in (W0c, Word, Wz2, Hzm, Hw, Wcap))
        return dict(G=G, Ggroups=Gg, sigG=sigG, P0=np.real(G[:, 0]), Z=self.Zp, taus=np.asarray(taus),
                    zfine=zf_, H0fine=np.real(H.sum(axis=0)[:, 0]) / nbat, cap_deg=cap_deg,
                    cap_lost=Wcap / np.maximum(W0c + Wcap, 1e-300),
                    coarse=self.coarse, W0c=W0c / nbat, order=Word / np.maximum(W0c, 1e-300),
                    zmax_mean=Wz2 / np.maximum(W0c, 1e-300), Hzmax=Hzm.reshape(nc, nzm) / nbat,
                    Hwide=Hw.reshape(len(self.cw), nc, nw) / nbat, wide=np.array(self.wide),
                    fwhm_gate=self.fwhm_gate, bottom=self.bottom, dzj=dzj, mpair=mpair,
                    crossings_per_walk=np.array(ncross) / max(nphot, 1), pairs_per_walk=npairs / max(nphot, 1))


def _walks_track(self, rs, B, NJ, dzj, u0, hp=2.5, kill_lat=150.0):
    """Track-length version of _walks (default since 26 Nov 2026). Instead of the first crossing of each junction plane,
    the NEW-DEPTH part of every flight (deeper than anything the walk reached before) is cut into pieces of length
    <= hp; each piece is deposited in the cell (depth slab j, lateral bin) of its midpoint, with its length as weight.
    A steep track crossing a slab gives total length dzj/|s_z| per slab, as before; a grazing track spreads its length
    over many lateral bins instead of concentrating 1/|s_z| (unbounded) in one, which removes the spikes."""
    xp, k = self.xp, self.k
    if self.tilt:
        R, s, L = self._launch_tilt(rs, B)
    else:
        R, s = self._launch(rs, B); L = xp.zeros(B)
    Om = xp.zeros(B); nev = xp.zeros(B); zr = xp.zeros(B)
    NW = xp.zeros((len(self.cw), B))
    out = dict(key=[], d=[], L=[], Om=[], nev=[], NW=[], ell=[], z=[])
    nb1 = self.nb1
    zlim = (NJ + u0) * dzj
    while R.shape[1] > 0:
        n = R.shape[1]
        ell = self._flight(rs, R[2], s[2])
        z0 = R[2]; z1 = z0 + s[2] * ell
        a = xp.maximum(z0, zr); b = xp.minimum(z1, zlim)
        szp = xp.maximum(s[2], 1e-12)
        ta = xp.where(s[2] > 0, (a - z0) / szp, 0.0); tb = xp.where(s[2] > 0, (b - z0) / szp, 0.0)
        new = (s[2] > 0) & (b > a)
        npc = xp.where(new, xp.ceil((tb - ta) / hp), 0).astype(xp.int64)
        tot = int(npc.sum())
        if tot > 0:
            cs = xp.cumsum(npc); ci = xp.arange(tot)
            pi = xp.searchsorted(cs, ci, side='right')
            ii = ci - (cs[pi] - npc[pi])
            dl = (tb[pi] - ta[pi]) / npc[pi]
            tm = ta[pi] + (ii + 0.5) * dl
            zm = z0[pi] + s[2, pi] * tm
            xm = R[0, pi] + s[0, pi] * tm; ym = R[1, pi] + s[1, pi] * tm
            if self.tilt: xm = xm - zm * self.tt          # lateral bins centred on the tilted axis
            Lm = L[pi] + tm
            jj = xp.floor(zm / dzj - u0).astype(xp.int64)
            ok = (Lm <= (self.Lmax - zm)) & (jj >= 0) & (jj < NJ)
            ix = xp.searchsorted(self.E, xm) - 1; iy = xp.searchsorted(self.E, ym) - 1
            ok &= (ix >= 0) & (ix < nb1) & (iy >= 0) & (iy < nb1)
            if bool(ok.any()):                        # lean dtypes: ~40 bytes per piece
                f4 = xp.float32
                out['key'].append(((jj * nb1 + ix) * nb1 + iy)[ok])
                out['d'].append(s[:, pi][:, ok].astype(f4)); out['L'].append(Lm[ok].astype(f4))
                out['Om'].append(Om[pi][ok].astype(f4)); out['nev'].append(nev[pi][ok].astype(xp.int16))
                out['NW'].append(NW[:, pi][:, ok].astype(xp.uint8)); out['ell'].append(dl[ok].astype(f4))
                out['z'].append(zm[ok].astype(f4))
        zr = xp.maximum(zr, xp.minimum(z1, zlim))
        R = R + s * ell; L = L + ell
        top = R[2] < 0
        bot = (R[2] > self.Dch) if self.bottom == 'matched' else xp.zeros(n, bool)
        far = (L > (self.Lmax - zr)) | (zr >= zlim - 1e-9)
        rperp = xp.sqrt((R[0] - R[2] * self.tt) ** 2 + R[1] ** 2) if self.tilt else xp.sqrt(R[0] ** 2 + R[1] ** 2)
        side = (rperp - kill_lat) > (self.Lmax - L)
        alive = ~(top | bot | far | side)
        if not bool(alive.all()):
            R, s, L, Om, nev, zr, NW = R[:, alive], s[:, alive], L[alive], Om[alive], nev[alive], zr[alive], NW[:, alive]
        if R.shape[1] == 0:
            break
        vz = self.v(R[2])
        sn, cts = self._rotate(rs, s)
        Om = Om + k * (sn[0] - s[0]) * vz
        nev = nev + 1
        for iw, cw in enumerate(self.cw):
            NW[iw] = NW[iw] + (cts < cw)
        s = sn
    if not out['key']:
        return None
    return {kk: (xp.concatenate(v, axis=1) if kk in ('d', 'NW') else xp.concatenate(v)) for kk, v in out.items()}


MCG._walks_track = _walks_track
