"""Fast model of the whole curve g(Z_g, tau) for fits, and fits of the flow profile from whole curves at chosen lags
(CPU, seconds per fit; Claude, 7 Dec 2026). Models doc section 12b, seventh step.

Model: g(Z, tau; v) = Phi_Z(y), y = <Omega^2>(Z; v) tau^2 / 2.
  <Omega^2> = s^T K(Z) s / G0 is the correlation transfer's kernel (cte_kernel.py): exact and quadratic in the shear rate.
  Phi_Z is the shape of the curve as a function of y, tabulated from the whole curve at a reference profile (class Shape):
  the exact curve of the correlation transfer at finite lag (run_cte_curve.py, source 'cte:<profile>'), the gated MC's
  curve ('mc:<profile>'), or exp(-y) ('gauss'). G depends on v and tau through v tau only, so the model is exact for the
  reference profile times any factor; for another shape of profile its error is the dependence of Phi_Z on that shape,
  which is removed by recomputing Phi at the estimate (an outer iteration with run_cte_curve.py).

Fits (gated MC as data): lags of the MC (--dtau 0) or the lags n dtau, n = 1..nlag, of a swept source with A-line period
dtau at the MC's v_max = 5 mm/s (the MC curve interpolated in ln(-ln g) against ln tau). A flow F times faster measured
with A-line rate f_A has the same curves at dtau = F / f_A: 0.5 m/s at 1.5 MHz is dtau = 67 us (v_max / f_A = 0.33 um).
Weights: MC noise (eight groups) and a relative model error eps of y, sigma^2 = sigma_MC^2 + (eps g |ln g|)^2 + floor^2;
points with g_data in [gmin, gmax] and not below the last g of the gate's shape table (--beyond: those too).

    python curve_model.py --profiles pois skewexp --shape mc:own --dtau 0 5e-5 1e-4 2e-4 [--basis spline] [--tag ..]
    python curve_model.py --check          (Jacobian against finite differences; the model at the reference = the reference)
-> results_cte/curve/fits_<tag>.md, fits/fit_<tag>_*.npz"""
import os, sys, glob, math, argparse, time
sys.path.insert(0, os.getcwd())
import numpy as np
from scipy.interpolate import PchipInterpolator
from cte_kernel import shear_coef, quad, DCH
from invert_cte import vtrue, Basis, lm, resid, bands, fmtb, MCF, VMAX
from curve_shape_mc import curves


class Shape:
    """Phi_Z(y) per gate from reference curves: rows (taus_i, g_i, q_i) with q_i = <Omega^2> of the reference in the same
    kernel as the model. Interpolation of ln(-ln g) against ln y (monotone cubic); below the table Phi = exp(-a y) with the
    table's first point, above it the last slope (flagged)."""
    def __init__(self, rows, gmin=0.02, dmin=0.01):
        self.tab = []
        for taus, g, q in rows:
            ok = (taus > 0) & np.isfinite(g) & (g < 1 - dmin) & (g > gmin); assert ok.any(), 'reference curve without usable lags'
            i0 = int(np.argmax(ok)); i1 = i0
            while i1 + 1 < len(taus) and ok[i1 + 1] and g[i1 + 1] < g[i1]: i1 += 1
            assert i1 - i0 >= 2, 'reference curve: fewer than three usable lags'
            u = np.log(q * taus[i0:i1 + 1] ** 2 / 2); f = np.log(-np.log(g[i0:i1 + 1])); P = PchipInterpolator(u, f)
            self.tab.append((u, f, P, P.derivative()))
        self.glow = np.array([math.exp(-math.exp(t[1][-1])) for t in self.tab])        # g at the end of each table

    def __call__(self, y):
        """g, dg / dy and the flag 'outside the table on the high side' at y (ngate, nt)."""
        y = np.maximum(np.asarray(y, float), 1e-300); g = np.empty_like(y); dg = np.empty_like(y); ex = np.zeros(y.shape, bool)
        for i, (u, f, P, dP) in enumerate(self.tab):
            x = np.log(y[i]); xc = np.clip(x, u[0], u[-1]); lo = x < u[0]; hi = x > u[-1]; sl = (f[-1] - f[-2]) / (u[-1] - u[-2])
            ff = np.where(lo, f[0] + (x - u[0]), np.where(hi, f[-1] + sl * (x - u[-1]), P(xc))); fp = np.where(lo, 1.0, np.where(hi, sl, dP(xc)))
            e = np.exp(np.minimum(ff, 50.0)); g[i] = np.exp(-e); dg[i] = -e * g[i] * fp / y[i]; ex[i] = hi
        return g, dg, ex


class CurveBlock:
    """Whole curves at the gates Z: data g (ng, nt) at the lags taus, sigma, mask of the points used; kernel K, G0; Shape."""
    def __init__(self, Z, taus, g, sig, mask, K, G0, shape):
        self.Z, self.taus, self.g, self.sig, self.mask, self.K, self.G0, self.shape = Z, taus, g, sig, mask, K, G0, shape
        self.n = 0 if mask is None else int(mask.sum()); self.t2 = 0.5 * taus[None, :] ** 2

    def q(self, s): return np.maximum(quad(self.K, s) / self.G0, 1e-30)

    def model(self, s): return self.shape(self.q(s)[:, None] * self.t2)

    def resid_s(self, s, vfun=None): return ((self.model(s)[0] - self.g) / self.sig)[self.mask]

    def jac(self, B, c):
        s = B.P @ c; dg = self.model(s)[1]; dq = 2 * ((self.K @ s) @ B.P) / self.G0[:, None]              # (ng, npar)
        return ((dg * self.t2 / self.sig)[:, :, None] * dq[:, None, :])[self.mask]


def resample(taus, C, tnew):
    """Rows of C (g at the lags taus) at the lags tnew: linear in ln(-ln g) against ln tau over the lags with 0 < g < 1,
    nan outside them."""
    out = np.full(C.shape[:-1] + (len(tnew),), np.nan); Cf = C.reshape(-1, C.shape[-1]); of = out.reshape(-1, len(tnew))
    for i, g in enumerate(Cf):
        ok = (taus > 0) & (g > 0) & (g < 1)
        if ok.sum() < 2: continue
        x = np.log(taus[ok]); f = np.log(-np.log(g[ok])); xn = np.log(tnew); m = (xn >= x[0]) & (xn <= x[-1])
        of[i, m] = np.exp(-np.exp(np.interp(xn[m], x, f)))
    return out


def load_gates(out, NS, ND, w, bd, zmax):
    """Gates, kernels and G0 of the thin slab (100-750 um) and of the 2 mm slab (0.9 mm on), and per set (file, slice)."""
    gs = np.load(f'{out}/kernel/gates_shallow_N{NS}_w{w:g}.npz'); gd = np.load(f'{out}/kernel/gates_deep_N{ND}_w{w:g}.npz')
    parts = [(gs, 'matched900'), (gd, f'{bd}2000')]
    Z = np.concatenate([g['Z'] for g, _ in parts]); K = np.concatenate([g[f'{n}/K'] for g, n in parts]); G0 = np.concatenate([g[f'{n}/G0'] for g, n in parts])
    return Z, K, G0, Z <= zmax + 1e-6, parts


def mc_curves(pr, bd, parts):
    d = np.load(MCF[(pr, bd)], allow_pickle=True); cc = [curves(d, g['Z'], float(g['half']), float(g['T']), float(g['S'])) for g, _ in parts]
    return d['taus'], np.concatenate([x[0] for x in cc]), np.concatenate([x[1] for x in cc])         # taus, (ng, nt), (ng, ngroups, nt)


def make_shape(specs, pr, bd, Z, K, G0, parts, out, NC=32, gmin_tab=0.02):
    """Per gate the first source of specs that has it: 'mc:<profile|own>', 'cte:<case|own>[:<tag>]' (the files
    curve_<set>_N<NC>.npz, or curve_<set>_N*_<tag>.npz, of run_cte_curve.py --stage report, sets shallow, slean, mid, deep in that order; the second moment of the same
    solve if the file has it, else the kernel's at that profile), 'gauss'. Returns the Shape and the source per gate."""
    from run_cte_beam import vprime
    rows = [None] * len(Z); src = [''] * len(Z)
    qker = lambda rp: quad(K, shear_coef(lambda z: vprime(z, rp))[0]) / G0
    for sp in specs:
        t = sp.split(':'); kind = t[0]; rp = pr if (len(t) > 1 and t[1] == 'own') else (t[1] if len(t) > 1 else '')
        if kind == 'gauss':
            yy = np.geomspace(1e-3, 12.0, 60)
            for i in range(len(Z)):
                if rows[i] is None: rows[i] = (np.sqrt(2 * yy), np.exp(-yy), 1.0); src[i] = sp
        elif kind == 'mc':
            taus, C, _ = mc_curves(rp, bd, parts); qr = qker(rp)
            for i in range(len(Z)):
                if rows[i] is None: rows[i] = (taus, C[i], qr[i]); src[i] = sp
        elif kind == 'cte':
            for st in ('shallow', 'slean', 'mid', 'deep'):
                fs = sorted(glob.glob(f'{out}/curve/curve_{st}_N*_{t[2]}.npz')) if len(t) > 2 else [f'{out}/curve/curve_{st}_N{NC}.npz']
                if not fs or not os.path.exists(fs[0]): continue
                f = fs[0]
                d = np.load(f); key = f'{rp}_{bd}'
                if key + '/g' not in d.files: continue
                qr = d[key + '/q'] if key + '/q' in d.files else None
                for j, z in enumerate(d['Z']):
                    i = int(np.argmin(abs(Z - z)))
                    if abs(Z[i] - z) < 1e-6 and rows[i] is None:
                        rows[i] = (d['taus'], d[key + '/g'][j], qr[j] if qr is not None else qker(rp)[i]); src[i] = sp + ('' if qr is not None else ' (q: kernel)')
        else: raise KeyError(sp)
    assert all(r is not None for r in rows), 'gates without a shape: ' + ' '.join(f'{z:.0f}' for z, r in zip(Z, rows) if r is None)
    return Shape(rows, gmin=gmin_tab), src


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--profiles', nargs='+', default=['pois']); ap.add_argument('--backdrop', default='matched')
    ap.add_argument('--shape', nargs='+', action='append', help='sources of Phi in order of preference; repeat the option for several variants')
    ap.add_argument('--dtau', type=float, nargs='+', default=[0.0], help='A-line period at v_max = 5 mm/s (s); 0: the lags of the MC')
    ap.add_argument('--nlag', type=int, default=16); ap.add_argument('--gmin', type=float, default=0.1); ap.add_argument('--gmax', type=float, default=0.995)
    ap.add_argument('--eps', type=float, default=0.02); ap.add_argument('--floor', type=float, default=0.0)
    ap.add_argument('--basis', nargs='+', default=['spline']); ap.add_argument('--K', type=int, default=4)
    ap.add_argument('--dknot', type=float, default=200.0); ap.add_argument('--lam', type=float, default=1.0)
    ap.add_argument('--zmin', type=float, default=100.0); ap.add_argument('--zmax', type=float, default=5500.0)
    ap.add_argument('--NS', type=int, default=48); ap.add_argument('--ND', type=int, default=32); ap.add_argument('--w', type=float, default=31.5)
    ap.add_argument('--NC', type=int, default=32, help='ordinates of the curve files (cte shapes)')
    ap.add_argument('--out', default='results_cte'); ap.add_argument('--tag', default='mc'); ap.add_argument('--check', action='store_true')
    ap.add_argument('--beyond', action='store_true', help='also use data below the last g of the shape table (extrapolated shape)')
    a = ap.parse_args(); od = f'{a.out}/curve'; os.makedirs(od + '/fits', exist_ok=True)
    from run_cte_beam import vprime
    shapes = a.shape or [['mc:own']]; zf = np.linspace(0.0, DCH, 401); bd = a.backdrop
    Z, K, G0, mz, parts = load_gates(a.out, a.NS, a.ND, a.w, bd, a.zmax); mz &= Z >= a.zmin - 1e-6

    if a.check:
        pr = a.profiles[0]; taus, C, Cg = mc_curves(pr, bd, parts); st = shear_coef(lambda z: vprime(z, pr))[0]
        sh, _ = make_shape(['mc:own'], pr, bd, Z, K, G0, parts, a.out, a.NC); t = taus[1:]; g = C[:, 1:]
        mask = np.isfinite(g) & (g > 0.02) & (g < 0.99); blk = CurveBlock(Z, t, g, np.full(g.shape, 0.01), mask, K, G0, sh)
        r = blk.resid_s(st) * 0.01; print(f'model at the reference - reference: largest {abs(r).max():.1e} over {blk.n} points (g in 0.02..0.99)')
        B = Basis('param', K=4); c = B.project(lambda z: vtrue(z, 'skew0.8'))[0]; J = blk.jac(B, c); Jn = np.empty_like(J)
        for i in range(len(c)):
            h = 1e-5 * abs(c).max(); cp = c.copy(); cp[i] += h; cm = c.copy(); cm[i] -= h
            Jn[:, i] = (blk.resid_s(B.P @ cp) - blk.resid_s(B.P @ cm)) / (2 * h)
        print(f'Jacobian against central differences: largest difference {abs(J - Jn).max() / abs(J).max():.1e} of the largest element')
        sys.exit()

    L = [f'# Fits of the flow profile from whole curves g(tau) of the gated MC with the model Phi_Z(<Omega^2> tau^2 / 2) (curve_model.py, tag {a.tag})', '',
         f'Gates {a.zmin:g}-{a.zmax:g} um, backdrop {bd}; points with g in [{a.gmin:g}, {a.gmax:g}], first {a.nlag} lags n dtau (dtau = 0: the MC lags); '
         f'weights: MC noise and a model error {a.eps:g} of y' + (f', floor {a.floor:g}' if a.floor else '') + '.',
         'Errors: median (rms) of v_est - v_true in % of v_max per depth band. chi2 / n of the fit and of the true profile (same model and weights).',
         'g at lag 1: median over the gates of the data at the first lag, 0.1-0.75 mm / 0.9-2 mm / below.', '',
         '| profile | shape | dtau (us) | basis | points | above the table | g at lag 1 | chi2 / n | of the true profile | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 | v_max est (um/s) |', '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    for pr in a.profiles:
        taus, C, Cg = mc_curves(pr, bd, parts); st = shear_coef(lambda z: vprime(z, pr))[0]; ng = Cg.shape[1]
        for specs in shapes:
            sh, src = make_shape(specs, pr, bd, Z, K, G0, parts, a.out, a.NC)
            for dt in a.dtau:
                if dt > 0: t = dt * np.arange(1, a.nlag + 1); g = resample(taus, C, t); gg = resample(taus, Cg, t)
                else: t = taus[1:]; g = C[:, 1:]; gg = Cg[:, :, 1:]
                with np.errstate(invalid='ignore', divide='ignore'):
                    mask = np.isfinite(g) & (g >= a.gmin) & (g <= a.gmax) & np.isfinite(gg).all(1) & mz[:, None]
                    if not a.beyond: mask &= g >= sh.glow[:, None]              # only the part of the curve that the shape's table covers
                    gs_ = np.where(mask, g, 0.5); sig = np.sqrt(np.where(mask, gg.std(1, ddof=1), 0.0) ** 2 / ng + (a.eps * gs_ * np.abs(np.log(gs_))) ** 2 + a.floor ** 2)
                blk = CurveBlock(Z, t, np.where(mask, g, 0.5), sig, mask, K, G0, sh); n = blk.n
                rt = blk.resid_s(st); chit = float(rt @ rt)
                g1 = [np.nanmedian(g[(Z >= lo) & (Z < hi) & mz, 0]) for lo, hi in ((0, 800), (800, 2000), (2000, 1e9))]
                for bk in a.basis:
                    B = Basis('param', K=a.K) if bk == 'param' else Basis('spline', dknot=a.dknot, lam=a.lam); t0 = time.time(); fits = []
                    for sk in (0.0, 0.5, -0.5, 0.9, -0.9):
                        c0, _ = B.project(lambda z, sk=sk: (1 - (2 * z / DCH - 1) ** 2) * (1 - sk * (2 * z / DCH - 1)))
                        amps = np.geomspace(300.0, 20000.0, 25); fa = [float((lambda r: r @ r)(resid([blk], B, x * c0))) for x in amps]
                        fits.append(lm([blk], B, amps[int(np.argmin(fa))] * c0))
                    c, f, J = fits[int(np.argmin([x[1] for x in fits]))]
                    if (B.phi(zf) @ c)[(zf > 0) & (zf <= 300.0)].mean() < 0: c = -c
                    ve = B.phi(zf) @ c; bb = bands(zf, 100 * (ve - vtrue(zf, pr)) / VMAX); nex = int((blk.model(B.P @ c)[2] & mask).sum())
                    L.append(f'| {pr} | {" ".join(specs)} | {1e6 * dt:g} | {B.name} | {n} | {nex} | ' + ' / '.join(f'{x:.2f}' for x in g1) + f' | {f / n:.2f} | {chit / n:.2f} | ' + fmtb(bb) + f' | {ve.max():.0f} |')
                    print(L[-1] + f'   {time.time() - t0:.0f} s', flush=True)
                    np.savez(f'{od}/fits/fit_{a.tag}_{pr}_{bd}_{"+".join(x.replace(":", "-") for x in specs)}_dt{1e6 * dt:g}_{B.name}.npz', z=zf, v_est=ve, v_true=vtrue(zf, pr), c=c, s=B.P @ c, chi2=f, chi2_true=chit, n=n,
                             bands=np.array(bb), Z=Z, taus=t, g=g, mask=mask, sig=sig, g_fit=blk.model(B.P @ c)[0], g_true=blk.model(st)[0], src=np.array(src))
    open(f'{od}/fits_{a.tag}.md', 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
