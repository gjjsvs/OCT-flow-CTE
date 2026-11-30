"""Global flow-profile inversion from whole |g(tau)| curves with the 3D paraxial EHF (Claude, 24 Nov 2026).

All depth planes are fitted at once. v(z) is a clamped cubic B-spline with v = 0 at the wall(s); Levenberg-Marquardt
on the residuals (g_model - g_data) / sigma for every plane and lag, with a weak second-difference penalty on the
spline coefficients. Forward model: ehf_fast.EHFfast, with the medium's real phase function (kernel 'real') or the
Gaussian-Born screens (kernel 'gauss').

Data: stage C Monte Carlo files (results_mcC*/mcC_<model>_<medium>.npz, |G| normalised per plane). The MC noise per
plane is estimated from Im G / G(0), which is zero in expectation for transverse flow.

Usage: python invert_global.py [--base .] [--cases ps5:XM:real ...] [--selftest] [--out results_invglobal]
"""
import os, math, time, argparse
import numpy as np
from typing import Any
import multiprocessing as mp
from ehf_fast import EHFfast, K0
from ehf_core import NIDX, LAM0, rate
from phasefn import GK, _TH, mie_table
from ehf_phasefn import phat_table

DCH, VMAX = 2000.0, 5000.0


def vtrue(z):
    u = 2 * np.asarray(z, float) / DCH - 1
    return np.where((z > 0) & (z < DCH), VMAX * (1 - u * u), 0.0)


def vprof(z, dch=DCH, vmax=VMAX, skew=0.0):
    """Channel profile on 0 < z < dch, maximum vmax: (1 - u^2)(1 - skew u), u = 2z/dch - 1 (skew = 0: Poiseuille,
    = vtrue for the defaults; skew > 0 moves the maximum towards the probe, as in a curved tube with the outer wall
    on the probe side; skew = 0.8: maximum at z = 0.352 dch; |df/du| at the walls 3.6 (z = 0) and 0.4 (z = dch)
    before normalisation, against 2 and 2 for the parabola)."""
    z = np.asarray(z, float)
    u = 2 * z / dch - 1
    f = (1 - u * u) * (1 - skew * u)
    if skew != 0.0:
        uu = np.linspace(-1, 1, 200001); f = f / float(((1 - uu * uu) * (1 - skew * uu)).max())
    return np.where((z > 0) & (z < dch), vmax * f, 0.0)


def bspline_basis(x, knots_inner, lo, hi):
    """Clamped cubic B-spline basis on [lo, hi] evaluated at x (Cox-de Boor). Returns (len(x), nbasis)."""
    t = np.concatenate([[lo] * 4, knots_inner, [hi] * 4]); n = len(t) - 4
    x = np.clip(np.asarray(x, float), lo, hi - 1e-9)
    B = np.zeros((len(x), len(t) - 1))
    for i in range(len(t) - 1):
        B[:, i] = (t[i] <= x) & (x < t[i + 1])
    for d in range(1, 4):
        Bn = np.zeros((len(x), len(t) - 1 - d))
        for i in range(len(t) - 1 - d):
            a = (x - t[i]) / (t[i + d] - t[i]) if t[i + d] > t[i] else 0
            b = (t[i + d + 1] - x) / (t[i + d + 1] - t[i + 1]) if t[i + d + 1] > t[i + 1] else 0
            Bn[:, i] = a * B[:, i] + b * B[:, i + 1]
        B = Bn
    return B[:, :n]


class Medium:
    def __init__(self, name, gk_alpha=1.0, zdata=None):
        self.name = name
        if name.startswith('ps'):
            self.mus = float(name[2:]); self.dz, self.nz, self.zmax = 10.0, 200, DCH
            n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
            pf = mie_table(4.0, n_ps, NIDX, LAM0, cv=0.02); self.g = float(pf.g); pdf = pf.p
            self.walls = (True, True)
        else:
            self.mus = 35.0; self.dz, self.nz, self.zmax = 5.0, 120, 600.0
            pf = GK.matched(gk_alpha, 0.96); self.g = float(pf.g); pdf = pf.pdf(_TH)
            self.walls = (True, False)
            if zdata is not None and zdata > 600.0 + 1e-6:          # deeper blood run (mc_stageC --zmax)
                self.nz = int(math.ceil(zdata / self.dz - 1e-9))
                full = zdata >= 0.9 * DCH
                self.zmax = DCH if full else zdata
                self.walls = (True, full)
        self.pfname = getattr(pf, 'name', '')
        self.table = phat_table(pdf)
        self.zc = (np.arange(self.nz) + 0.5) * self.dz

    def model(self, kernel):
        return EHFfast(self.mus, self.g, self.dz, self.nz, kernel=self.table if kernel == 'real' else None)


class Fit:
    def __init__(self, med, M, Zp, taus, gdata, sig, nknots=10, lam=1.0):
        self.med, self.M, self.Zp, self.taus = med, M, Zp, taus
        self.js = np.round(Zp / med.dz).astype(int) - 1
        self.gd, self.sig = gdata, sig
        lo, hi = 0.0, med.zmax
        kin = np.linspace(lo, hi, nknots + 2)[1:-1]
        Bl = bspline_basis(med.zc, kin, lo, hi); Bp = bspline_basis(Zp, kin, lo, hi)
        keep = np.ones(Bl.shape[1], bool)
        if med.walls[0]: keep[0] = False
        if med.walls[1]: keep[-1] = False
        self.Bl, self.Bp = Bl[:, keep], Bp[:, keep]
        nb = self.Bl.shape[1]
        D2 = np.diff(np.eye(nb), 2, axis=0)
        self.R = math.sqrt(lam) * D2 / 1000.0          # penalty in units of (mm/s) per knot^2
        self.nev = 0

    def vel(self, c):
        return self.Bl @ c, self.Bp @ c

    def gmodel(self, c):
        vl, vp = self.vel(c); self.nev += 1
        g, _ = self.M.g1(self.js, vl, vp, self.taus)
        return g

    def resid(self, c):
        r = ((self.gmodel(c)[:, 1:] - self.gd[:, 1:]) / self.sig[:, None]).ravel()
        return np.concatenate([r, self.R @ c])

    def lm(self, c0, maxit=None, verbose=False):
        maxit = maxit or MAXIT
        c = np.array(c0, float); r = self.resid(c); f = r @ r; mu = 1e-2; h = 20.0
        for it in range(maxit):
            pts = []
            for i in range(len(c)):
                cp = c.copy(); cp[i] += h; pts.append(cp)
            J = (np.array(POOL_MAP(self.resid, pts)).T - r[:, None]) / h
            A = J.T @ J; gvec = J.T @ r
            improved = False
            for _ in range(8):
                step = -np.linalg.solve(A + mu * np.diag(np.diag(A) + 1e-12), gvec)
                cn = c + step; rn = self.resid(cn); fn = rn @ rn
                if fn < f:
                    c, r, rel = cn, rn, (f - fn) / f; f = fn; mu = max(mu / 3, 1e-6); improved = True; break
                mu *= 4
            if verbose:
                print(f'    it {it}: chi2 {f:.1f}, mu {mu:.1e}', flush=True)
            if not improved or rel < 1e-5:
                break
        self.J = J
        return c, f


NPROC = 1
MAXIT = 25
ZFIT = 0.0


def POOL_MAP(f, xs):
    global _F
    _F = f
    if NPROC <= 1:
        return [f(x) for x in xs]
    with mp.get_context('fork').Pool(NPROC) as P:
        return P.map(_call, xs)


def _call(x):
    return _F(x)


def load(base, sub, mode, mname, stride):
    z = np.load(os.path.join(base, sub, f'mcC_{mode}_{mname}.npz'), allow_pickle=True)
    G, Z, taus = z['G'], z['Z'], z['taus']
    sel = np.arange(stride - 1, len(Z), stride)
    G, Z = G[sel], Z[sel]
    gd = np.abs(G) / np.abs(G[:, :1])
    im = np.imag(G / G[:, :1])[:, 1:]
    sig_mc = np.sqrt(np.mean(im ** 2, axis=1))
    return Z, taus, gd, sig_mc


def errstats(med, Zp, vest):
    vt = vtrue(med.zc); e = 100 * (vest - vt) / VMAX
    mz = med.mus * 1e-3 * med.zc
    bands = [(0, 0.3), (0.3, 2.5), (2.5, 10), (10, 1e9)]
    out = []
    for lo, hi in bands:
        s = (mz >= lo) & (mz < hi) & (med.zc <= Zp.max())
        out.append((np.median(e[s]), np.sqrt(np.mean(e[s] ** 2))) if s.any() else None)
    return e, out


def run_case(base, case, out, sigfloor, nknots, lam, stride, verbose):
    mname, mode, kernel = case.split(':')[:3]
    sub = case.split(':')[3] if len(case.split(':')) > 3 else 'results_mcC'
    alpha = 0.49 if 'gk049' in sub else 1.0
    if len(case.split(':')) > 4:
        alpha = float(case.split(':')[4])          # model alpha override (phase-function mismatch test)
    zdata = None
    if mode != 'SELF':
        Zp, taus, gd, sig_mc = load(base, sub, mode, mname, stride)
        if ZFIT > 0:
            keep = Zp <= ZFIT; Zp, gd, sig_mc = Zp[keep], gd[keep], sig_mc[keep]
        zdata = float(Zp.max())
    med = Medium(mname.split('_')[0], gk_alpha=alpha, zdata=zdata)     # 'ps5_pconst' etc.: medium ps5
    if mode == 'SELF':
        M = med.model(kernel); Zp = (np.arange(stride - 1, med.nz, stride) + 1) * med.dz
        if med.name == 'blood':
            Zp = Zp[Zp <= 600]
        taus = np.concatenate([[0], np.logspace(np.log10(2e-6), np.log10(2e-2), 26)])
        js = np.round(Zp / med.dz).astype(int) - 1
        gd, _ = M.g1(js, vtrue(med.zc), vtrue(Zp), taus)
        rs = np.random.default_rng(3); sig_mc = np.full(len(Zp), 0.01)
        gd = gd + rs.normal(0, 0.01, gd.shape) * (np.arange(gd.shape[1]) > 0)
    else:
        M = med.model(kernel)
    sig = np.sqrt(sig_mc ** 2 + sigfloor ** 2)
    F = Fit(med, M, Zp, taus, gd, sig, nknots=nknots, lam=lam)
    t0 = time.time()
    # initial profile: one-parameter generic shape that respects the wall conditions, amplitude by grid search
    zc = med.zc
    shape = np.sin(np.pi * zc / DCH) if med.walls[1] else (2 * zc / med.zmax - (zc / med.zmax) ** 2)
    cs = np.linalg.lstsq(F.Bl, shape, rcond=None)[0]
    amps = np.geomspace(300, 12000, 13)
    fa = [float(F.resid(A * cs) @ F.resid(A * cs)) for A in amps]
    c = amps[int(np.argmin(fa))] * cs
    if verbose:
        print(f'  init amplitude {amps[int(np.argmin(fa))]:.0f} um/s', flush=True)
    # depth continuation: fit the shallow third first, then two thirds, then all planes
    allZ, allg, alls = F.Zp, F.gd, F.sig
    for frac in (1 / 3, 2 / 3, 1.0):
        m = allZ <= frac * allZ.max() + 1e-9
        F.Zp, F.gd, F.sig = allZ[m], allg[m], alls[m]; F.js = np.round(F.Zp / med.dz).astype(int) - 1
        c, f = F.lm(c, verbose=verbose)
        if verbose:
            print(f'  continuation {frac:.2f}: {m.sum()} planes, chi2 {f:.1f}', flush=True)
    best = (c, f)
    c, f = best
    vl, vp = F.vel(c)
    gfit = F.gmodel(c)
    e, bands = errstats(med, Zp, vl)
    # misfit of the true profile and of true - 1 mm/s (degeneracy check), same data
    ct = np.linalg.lstsq(F.Bl, vtrue(med.zc), rcond=None)[0]
    rt = F.resid(ct); r1 = F.resid(ct - 1000.0 * np.linalg.lstsq(F.Bl, (vtrue(med.zc) > 0).astype(float), rcond=None)[0])
    n = gd[:, 1:].size
    res: dict[str, Any] = dict(case=case, medium=mname, mode=mode, kernel=kernel, sub=sub, Z=Zp, zc=med.zc, v_est=vl, v_true=vtrue(med.zc),
               g_data=gd, g_fit=gfit, taus=taus, chi2=f, chi2_true=rt @ rt, chi2_shift=r1 @ r1, n=n, err=e, bands=bands,
               sig_mc=float(np.median(sig_mc)), sec=time.time() - t0, rate_data=rate(gd, taus), rate_fit=rate(gfit, taus),
               pf=med.pfname, alpha=alpha)
    os.makedirs(out, exist_ok=True)
    np.savez(os.path.join(out, f"invg_{case.replace(':', '_')}{'_z%g' % ZFIT if ZFIT > 0 else ''}.npz"), **{k: v for k, v in res.items() if k != 'bands'})
    return res


def fmt_band(b):
    return '-' if b is None else f'{b[0]:+.1f} ({b[1]:.1f})'


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--base', default='.')
    p.add_argument('--out', default='results_invglobal')
    p.add_argument('--cases', nargs='+', default=[
        'ps5:SELF:real', 'ps1:XM:real', 'ps5:XM:real', 'ps10:XM:real', 'blood:XM:real',
        'blood:XM:real:results_mcC_gk049', 'blood:XM:real:results_mcC_zstop',
        'blood:XM:real:results_mcC_gk049:1.0',
        'ps5:XM:gauss', 'ps10:XM:gauss', 'blood:XM:gauss', 'ps5:P:gauss', 'ps10:P:gauss', 'blood:P:gauss'])
    p.add_argument('--sigfloor', type=float, default=0.005)
    p.add_argument('--nknots', type=int, default=10)
    p.add_argument('--lam', type=float, default=1.0)
    p.add_argument('--stride', type=int, default=2, help='use every n-th MC plane')
    p.add_argument('--verbose', action='store_true')
    p.add_argument('--procs', type=int, default=os.cpu_count() or 1)
    p.add_argument('--maxit', type=int, default=25)
    p.add_argument('--zfit', type=float, default=0.0, help='fit only planes with Z <= zfit (um); 0 = all')
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    NPROC = a.procs if 'fork' in mp.get_all_start_methods() else 1   # Windows: no fork, run serially
    MAXIT = a.maxit
    ZFIT = a.zfit
    for case in a.cases:
        r = run_case(a.base, case, a.out, a.sigfloor, a.nknots, a.lam, a.stride, a.verbose)
        print(f"{case}: chi2/n = {r['chi2'] / r['n']:.2f} (true profile {r['chi2_true'] / r['n']:.2f}, true - 1 mm/s "
              f"{r['chi2_shift'] / r['n']:.2f}); err % vmax median (rms) by mus z band [<0.3, 0.3-2.5, 2.5-10, >10]: "
              + ', '.join(fmt_band(b) for b in r['bands']) + f"; MC noise {r['sig_mc']:.4f}; {r['sec']:.0f} s", flush=True)
