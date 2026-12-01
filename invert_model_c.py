"""Global flow-profile inversion with model C (Claude, 30 Nov 2026).

Forward model, in EHF units, at gate depths Z_g on the 50 um grid of the chain histograms:

    G(Z_g, tau; v) = G1(Z_g, tau; v) + G_wide(Z_g, tau; v)

  G_wide  orders n >= 2 of wide events (> theta_c), from a frozen-path library (model_c_path.PathEval): the chain
          geometry and tau = 0 weights do not depend on v, so G_wide(v) is evaluated exactly for every trial profile
          (GPU, about a second per evaluation).
  G1      n = 1 (model A with the forward kernel b_<theta_c): G1_EHF(v) + Delta_k, with G1_EHF the EHF with kernel
          b_<theta_c at Z = Z_g (no delay, no lobe; ehf_fast, CPU) and Delta_k = G1_A(v_k) - G1_EHF(v_k) the path-delay
          correction (PS: and the backscatter lobe, run_model_c.lobe_factor) at the current estimate v_k. Delta_k is
          held fixed during an LM fit and recomputed for the next outer iteration (as iterate_model.py, but only for
          the n = 1 part).
  --model ehf: the plain EHF with the full kernel (= invert_global.py's forward model), for the baseline and the start.

Fit: |g| = |G| / |G(0)| per plane Z_g = 50, 100, ... <= zfit and all lags; residuals / sigma (MC noise from Im g, plus
a floor 0.005); v(z) a clamped cubic B-spline with nknots inner knots on [0, D], v = 0 at both walls and below the
channel (D read from the data file); second-difference penalty; Levenberg-Marquardt with finite-difference Jacobian
(columns whose spline support lies below a plane do not change that plane's n = 1 term and are reused).
Start: --start <invg npz> (v_est on zc), else the generic shape of invert_global.py with the amplitude by grid search.
The true profile (data file metadata Dch, vmax, skew) is used only for scoring and for the chi2 of the true profile.

Usage:
  python invert_model_c.py --data results_mcG12/mcC_GX_blood_zg6000_cap15.npz --medium blood --model ehf --zfit 2000
  python invert_model_c.py --data ... --medium blood --model C --thc 30 --lib results_modelC/paths/paths_blood_th30.npz
         --start <ehf fit npz> --outer 3 --wide-chains 33554432 [--ctrue results_modelC/modelC_blood_th30.npz]
Output: <out>/invc_<data tag>_<model>[_th<thc>]_z<zfit>[_<label>].npz and a line per outer iteration in the log.
--smooth-wide w1 [--smooth-from 1000]: G_wide (library + offset) smoothed over neighbouring gates by smooth_matrix /
smooth_wide, to cut the chain noise of the model (option 2, 1 Dec 2026; results_modelC/fits/SUMMARY_smooth.md).
--model-noise kappa (option 4, 1 Dec 2026): residuals weighted by sigma_tot^2 = sigma(Z)^2 + kappa var_cv(Z, tau), with
var_cv the chain-noise variance of the model's |g| at v_k, from the two halves of each control-variate run
(chain_noise_var); kappa = 1 counts the control-variate noise of the model level. chi2 is then reported with these
weights and, for comparison with the other fits, with the data noise only.
Gates below the medium (zfit > zmod, model C only; library made with run_model_c.py --zgate): no EHF plane, so the
n = 1 term there is model A at v_k alone (Delta_k), and G_wide carries the v-dependence; the control-variate run uses
the library's path-length cap.
"""
import os, sys, math, time, argparse
from types import SimpleNamespace
import numpy as np
from invert_global import bspline_basis, vprof, DCH, VMAX
from ehf_core import rate

SIGFLOOR = 0.005
POOL = None                     # ThreadPoolExecutor over planes (NumPy releases the GIL in the EHF integrals)


def load_data(fn, zfit, dzc):
    o = np.load(fn, allow_pickle=True)
    Z, taus, G = o['Z'], o['taus'], o['G']
    Zp = np.arange(dzc, zfit + 1e-6, dzc)
    ix = np.array([int(np.argmin(np.abs(Z - z))) for z in Zp])
    assert np.allclose(Z[ix], Zp, atol=1e-6), 'planes are not on the gate grid'
    G = G[ix]
    gd = np.abs(G) / np.abs(G[:, :1])
    im = np.imag(G / G[:, :1])[:, 1:]
    sig = np.sqrt(np.mean(im ** 2, axis=1) + SIGFLOOR ** 2)
    meta = dict(Dch=float(o['Dch']) if 'Dch' in o.files else DCH, vmax=float(o['vmax']) if 'vmax' in o.files else VMAX,
                skew=float(o['skew']) if 'skew' in o.files else 0.0,
                bottom=str(o['bottom']) if 'bottom' in o.files else 'matched')
    return Zp, taus, gd, sig, meta


def smooth_matrix(Z, z0, w1):
    """Smoothing of the wide part over neighbouring gates (option 2, 1 Dec 2026). Row i of S (gates Z_i >= z0) gives
    the value at Z_i of the least-squares straight line through the gates within |Z_j - Z_i| <= w(Z_i) / 2, with the
    full window width w(Z) = w1 Z / (1 mm); rows above z0 are the identity. A straight-line fit is a running mean in
    the interior and stays unbiased for a linear trend at the deepest gate, where the window is one-sided."""
    Z = np.asarray(Z, float); S = np.eye(len(Z))
    for i in range(len(Z)):
        if Z[i] < z0:
            continue
        j = np.nonzero(np.abs(Z - Z[i]) <= 0.5 * w1 * Z[i] / 1000.0 + 1e-6)[0]
        if len(j) < 3:
            continue
        X = np.stack([np.ones(len(j)), Z[j] - Z[i]], 1)
        S[i] = 0.0; S[i, j] = np.linalg.pinv(X)[0]
    return S


def chain_noise_var(G1, H1, H2, S=None, wz=2, wt=1):
    """Chain-noise variance of |g| = |G| / |G(0)| of the model G = G1 + H, H = (H1 + H2) / 2, from two independent
    halves H1, H2 of the wide part (nZ, ntau): E[(g1 - g2)^2] / 4 = var of the mean, averaged over +-wz gates and +-wt
    lags (windows truncated at the edges; lag 0 kept apart) because one pair is a single-degree-of-freedom estimate.
    With S, the wide part is smoothed over gates as in the fit's model."""
    if S is not None:
        H1, H2 = smooth_wide(H1, S), smooth_wide(H2, S)
    ga = np.abs(G1 + H1); ga = ga / ga[:, :1]
    gb = np.abs(G1 + H2); gb = gb / gb[:, :1]
    d2 = (ga - gb) ** 2 / 4.0
    nz, nt = d2.shape
    out = np.empty_like(d2)
    for i in range(nz):
        i0, i1 = max(0, i - wz), min(nz, i + wz + 1)
        for t in range(nt):
            t0, t1 = (max(1, t - wt), min(nt, t + wt + 1)) if t > 0 else (0, 1)
            out[i, t] = d2[i0:i1, t0:t1].mean()
    return out


def smooth_wide(W, S):
    """Apply S to the normalised wide part W(Z, tau) / W(Z, 0) and restore the amplitude W(Z, 0) gate by gate. The
    normalised correlation varies slowly with depth, W(Z, 0) falls about exponentially; the amplitude enters g only
    through the ratio to the n = 1 part, which is below 1 % of G(0) beyond 1 mm in blood."""
    rows = np.nonzero(np.any(S != np.eye(len(S)), axis=1))[0]
    if not len(rows):
        return W
    cols = np.nonzero(np.any(S[rows] != 0, axis=0))[0]
    out = W.copy()
    out[rows] = W[rows, :1] * (S[np.ix_(rows, cols)] @ (W[cols] / W[cols, :1]))
    return out


class ModelC:
    def __init__(self, medium, model, Zp, taus, D, zmod, thc=30.0, lib=None, gk_alpha=0.49, data_fn=None, gpu=True,
                 lib_chunk=None):
        from run_model_c import _medium
        from model_b import kernel_cut
        from ehf_fast import EHFfast
        self.medium, self.model, self.Zp, self.taus, self.D, self.thc = medium, model, Zp, taus, D, thc
        self.pdf, self.med = _medium(medium, gk_alpha, zmod)
        med = self.med
        self.js = np.round(Zp / med.dz).astype(int) - 1
        self.inmed = self.js < med.nz            # gates below the medium (zfit > zmod): no EHF plane, n = 1 from model A
        assert model == 'C' or self.inmed.all(), 'the plain EHF has no gates below the medium'
        self.zl = med.zc
        if model == 'ehf':
            self.E1 = EHFfast(med.mus, med.g, med.dz, med.nz, kernel=med.table)
        else:
            self.rho, self.bf = kernel_cut(self.pdf, thc)
            self.E1 = EHFfast(med.mus, med.g, med.dz, med.nz, kernel=(self.rho, self.bf))
            from model_c_path import WidePaths
            P = dict(np.load(lib))
            assert abs(float(P['thc']) - thc) < 1e-9
            assert 'zmed' not in P or abs(float(P['zmed']) - zmod) < 1e-6, 'library medium depth differs from zmod'
            self.lib_Lmax = float(P['Lmax']) if 'Lmax' in P else 2 * zmod + 100.0   # older libraries: zgate = zmod
            self.W = WidePaths(med.mus, self.pdf, lambda z: np.zeros_like(np.asarray(z, float)), thc_deg=thc, zmed=zmod,
                               gpu=gpu)
            self.PE = self.W.evaluator(P, taus, float(P['edges0']), float(P['dZ']), int(P['nb']), chunk=lib_chunk)
            Zc = float(P['edges0']) + float(P['dZ']) * (np.arange(int(P['nb'])) + 0.5)
            self.bins = np.array([int(np.argmin(np.abs(Zc - z))) for z in Zp])
            assert np.allclose(Zc[self.bins], Zp)
            self.lib_nchain = int(P['nchain']); self.lib_nvert = len(P['z'])
            self.lib_seed = int(P['seed']); self.lib_dZ = float(P['dZ'])
        self.Woff = np.zeros((len(Zp), len(taus)))
        self.Delta = np.zeros((len(Zp), len(taus)))
        self.S = None                            # smoothing of the wide part over gates (smooth_matrix), off by default
        self.data_fn = data_fn
        self.nev = 0

    # -------------------------------------------------------------- pieces
    def vfun_of(self, vl):
        zl = self.zl; D = self.D

        def f(z):
            z = np.asarray(z, float)
            return np.where((z > 0) & (z < D), np.interp(z, zl, vl, left=0.0, right=0.0), 0.0)
        return f

    def g1_ehf(self, vl, vp, rows=None):
        rows = [i for i in (range(len(self.Zp)) if rows is None else rows) if self.inmed[i]]
        out = np.zeros((len(self.Zp), len(self.taus)))
        rows.sort(key=lambda i: -self.js[i])                  # deep (slow) planes first
        res = POOL.map(lambda i: self.E1.curve(self.js[i], vl, vp[i], self.taus), rows) if POOL else             [self.E1.curve(self.js[i], vl, vp[i], self.taus) for i in rows]
        for i, g in zip(rows, res):
            out[i] = g
        return out

    def g_wide(self, vfun):
        H = self.PE(vfun).sum(axis=0)                      # (ntau, nb)
        return H[:, self.bins].T

    def G(self, vl, vp, parts=None):
        self.nev += 1
        g1 = self.g1_ehf(vl, vp) if parts is None or 'g1' not in parts else parts['g1']
        self.last_g1 = g1
        if self.model == 'ehf':
            return g1
        gw = self.g_wide(self.vfun_of(vl)) if parts is None or 'gw' not in parts else parts['gw']
        if self.S is not None:
            return g1 + self.Delta + smooth_wide(gw + self.Woff, self.S)
        return g1 + self.Delta + gw + self.Woff

    def wide_offset(self, vl, nchain, zmod, log=print, halves=False):
        """Control variate for the library noise: a fresh chain run of nchain chains at the current estimate gives
        G_big(v_k); the offset G_big(v_k) - G_lib(v_k) is held fixed, so that G_wide(v) = G_big(v_k) + [G_lib(v) -
        G_lib(v_k)]: the level comes from the big run, the variation with v from the frozen library."""
        vfun = self.vfun_of(vl); W = self.W
        W.vfun = vfun; W.v_tab = W.xp.asarray(vfun(W.zv))
        t0 = time.time()
        r = W.run(self.taus, nchain=nchain, batch=2 ** 16, Lmax=self.lib_Lmax, dZ=self.lib_dZ, seed=self.lib_seed,
                  checkpoints=(nchain // 2, nchain) if halves else ())
        Hb = r['H'].sum(axis=0)[:, self.bins].T
        if halves:                               # first and second half of the chains (option 4: chain-noise weights)
            H1 = r['H_cp'][0].sum(axis=0)[:, self.bins].T
            self.Hhalves = (H1, 2 * Hb - H1)
        se = np.sqrt(((r['Hb'].std(axis=0) / np.sqrt(r['Hb'].shape[0])) ** 2).sum(axis=0))[self.bins]
        self.Woff = Hb - self.g_wide(vfun)
        log(f'  wide offset from {nchain} chains in {time.time() - t0:.0f} s; offset / G_big(0) at 0.5/1/1.5 mm: '
            + ' '.join(f'{np.interp(z, self.Zp, self.Woff[:, 0] / np.abs(Hb[:, 0])):+.3f}' for z in (500, 1000, 1500))
            + '; se / G_big(0): ' + ' '.join(f'{np.interp(z, self.Zp, se / np.abs(Hb[:, 0])):.3f}' for z in (500, 1000, 1500)))
        return Hb, se

    # -------------------------------------------------------------- n = 1 correction at an estimate
    def n1_model_a(self, vl, data_ref, data_suffix, zmod, lobe):
        """G1 of model A (b_<theta_c, path delay; PS: with the lobe factor) at gate depths Zp for layer velocities vl."""
        from run_model_c import _n1_density, lobe_factor
        from ehf_delay import gate_profile
        vfun = self.vfun_of(vl)
        a = SimpleNamespace(gk_alpha=0.49, zmax=zmod, zgate=max(zmod, float(self.Zp.max())), ref=data_ref,
                            suffix=data_suffix, dzp=20.0)
        pm = POOL.map if POOL else None
        r = _n1_density(a, self.medium, self.thc, log=' (correction)', vfun=vfun)   # serial: threads do not help here
        Dd = r['D']
        if lobe:
            Zl = np.arange(50.0, zmod + 0.1, 50.0)
            C, _ = lobe_factor(r['pdf'], r['med'], (r['rho'], r['bf']), r['v'], vfun, self.taus, Zl, pmap=pm)
            Zn = np.concatenate([[0.0], Zl]); Cn = np.concatenate([np.ones((1, len(self.taus))), C])
            Cp = np.array([[np.interp(z, Zn, Cn[:, t]) for t in range(len(self.taus))] for z in r['Zp']])
            Dd = Dd * Cp[:, :, None]
        return gate_profile(r['Zp'], Dd, r['u'], self.Zp, zcut=zmod if self.Zp.max() > zmod + 1e-6 else None)


class Fit:
    def __init__(self, M, gd, sig, nknots=10, lam=1.0, h=20.0):
        self.M, self.gd, self.sig, self.h = M, gd, sig, h
        D = M.D
        kin = np.linspace(0.0, D, nknots + 2)[1:-1]
        zl = np.minimum(M.zl, D)
        B = bspline_basis(zl, kin, 0.0, D)[:, 1:-1]                       # v = 0 at both walls
        B[M.zl >= D] = 0.0
        Bp = bspline_basis(np.minimum(M.Zp, D), kin, 0.0, D)[:, 1:-1]
        Bp[M.Zp >= D] = 0.0
        self.Bl, self.Bp = B, Bp
        nb = B.shape[1]
        self.R = math.sqrt(lam) * np.diff(np.eye(nb), 2, axis=0) / 1000.0
        # support of each coefficient (lowest depth it touches): planes shallower than that keep their n = 1 term
        t = np.concatenate([[0.0] * 4, kin, [D] * 4])
        self.lo = np.array([t[i + 1] for i in range(nb)])                  # basis i+1 of the full set, start of support
        self.sel = np.ones(len(M.Zp), bool)
        self.sw = None                           # (nZ, ntau) total noise sd per point (--model-noise); None: sig per gate

    def vel(self, c):
        return self.Bl @ c, self.Bp @ c

    def g(self, c, base=None, col=None):
        vl, vp = self.vel(c)
        M = self.M
        if base is not None:
            # Jacobian column: only planes at or below the start of the support change their n = 1 term
            rows = np.nonzero(M.Zp > self.lo[col])[0]
            g1 = base['g1'].copy()
            if len(rows):
                g1[rows] = M.g1_ehf(vl, vp, rows)[rows]
            parts = dict(g1=g1)
            G = M.G(vl, vp, parts)
        else:
            G = M.G(vl, vp)
        return np.abs(G) / np.maximum(np.abs(G[:, :1]), 1e-300), G

    def resid_from_g(self, gm, c):
        s = self.sel
        den = self.sw[s, 1:] if self.sw is not None else self.sig[s, None]
        r = ((gm[s, 1:] - self.gd[s, 1:]) / den).ravel()
        return np.concatenate([r, self.R @ c])

    def resid(self, c):
        gm, _ = self.g(c)
        return self.resid_from_g(gm, c)

    def lm(self, c0, maxit=15, log=print):
        c = np.array(c0, float)
        gm, _ = self.g(c); r = self.resid_from_g(gm, c); f = r @ r; mu = 1e-2; h = self.h
        base = dict(g1=self.M.last_g1.copy())
        J = None
        for it in range(maxit):
            t0 = time.time()
            cols = []
            for i in range(len(c)):
                cp = c.copy(); cp[i] += h
                gmi, _ = self.g(cp, base=base, col=i)
                cols.append(self.resid_from_g(gmi, cp))
            J = (np.array(cols).T - r[:, None]) / h
            A = J.T @ J; gv = J.T @ r
            improved = False; rel = 0.0
            for _ in range(8):
                step = -np.linalg.solve(A + mu * np.diag(np.diag(A) + 1e-12), gv)
                cn = c + step
                gmn, _ = self.g(cn); rn = self.resid_from_g(gmn, cn); fn = rn @ rn
                if fn < f:
                    rel = (f - fn) / f; c, r, f = cn, rn, fn; mu = max(mu / 3, 1e-6); improved = True
                    base = dict(g1=self.M.last_g1.copy()); break
                mu *= 4
            log(f'    LM it {it}: chi2 {f:.1f}, mu {mu:.1e}, {time.time() - t0:.0f} s')
            if not improved or rel < 1e-5:
                break
        self.J = J
        return c, f

    def sigma_v(self, c, chi2n=1.0):
        """Formal 1-sigma uncertainty of v at the layers from the last Jacobian (penalty rows included), scaled by
        sqrt(chi2/n) when chi2n is given (residuals larger than the assumed noise)."""
        if getattr(self, 'J', None) is None:
            return np.full(self.Bl.shape[0], np.nan)
        cov = np.linalg.inv(self.J.T @ self.J) * max(chi2n, 1.0)
        return np.sqrt(np.einsum('ij,jk,ik->i', self.Bl, cov, self.Bl))


def chi2_data(gm, gd, sig, F, c):
    """chi2 with the data noise only (all gates, lags >= 1) plus the penalty: the objective of the unweighted fits."""
    return float((((gm[:, 1:] - gd[:, 1:]) / sig[:, None]) ** 2).sum() + (F.R @ c) @ (F.R @ c))


def band_errors(zl, ve, vt, vmax, zfit, edges=(0, 500, 1000, 1500, 2000)):
    """Median and rms of v_est - v_true (% of vmax) per depth band, depths <= zfit only."""
    e = 100 * (ve - vt) / vmax
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (zl >= lo) & (zl < hi) & (zl <= zfit)
        out.append((float(np.median(e[s])), float(np.sqrt(np.mean(e[s] ** 2)))) if s.any() else (np.nan, np.nan))
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--data', required=True)
    p.add_argument('--medium', required=True, help='ps5, ps10 or blood')
    p.add_argument('--model', choices=['ehf', 'C'], default='C')
    p.add_argument('--thc', type=float, default=30.0)
    p.add_argument('--lib', default=None)
    p.add_argument('--zfit', type=float, default=2000.0)
    p.add_argument('--zmod', type=float, default=None, help='model depth (medium extent of the library); default zfit')
    p.add_argument('--dzc', type=float, default=50.0)
    p.add_argument('--start', default=None)
    p.add_argument('--outer', type=int, default=3)
    p.add_argument('--maxit', type=int, default=15)
    p.add_argument('--nknots', type=int, default=10)
    p.add_argument('--lam', type=float, default=1.0)
    p.add_argument('--lobe', action='store_true', help='PS: backscatter lobe in the n = 1 correction')
    p.add_argument('--ctrue', default=None, help='forward modelC file at the true profile, for the chi2 of the true profile')
    p.add_argument('--continuation', action='store_true', help='depth continuation (1/3, 2/3, 1) in the first fit')
    p.add_argument('--out', default='results_modelC/fits')
    p.add_argument('--label', default='')
    p.add_argument('--threads', type=int, default=8, help='threads over planes for the n = 1 EHF term')
    p.add_argument('--cpu', action='store_true', help='library evaluation on the CPU (tests only)')
    p.add_argument('--wide-chains', type=int, default=0, help='chains of the control-variate run per outer iteration '
                   '(0: library only)')
    p.add_argument('--smooth-wide', type=float, default=0.0, help='window width w1 (um at 1 mm depth, growing as Z) of '
                   'the smoothing of the wide part over gates (smooth_matrix); 0: off')
    p.add_argument('--smooth-from', type=float, default=1000.0, help='smoothing only at gates Z_g >= this depth (um)')
    p.add_argument('--lib-chunk', type=int, default=0, help='evaluate the library in blocks of this many vertices '
                   '(PathEval chunk; 0: at once). Needed for libraries much larger than 2^22 chains (GPU memory)')
    p.add_argument('--model-noise', type=float, default=0.0, help='weight residuals by sigma^2 + kappa var_cv (chain '
                   'noise of the model from the halves of the control-variate run, option 4); kappa, 0: off')
    a = p.parse_args()
    assert a.model_noise == 0 or (a.model == 'C' and a.wide_chains > 0), '--model-noise needs model C and --wide-chains'
    global POOL
    if a.threads > 1:
        from concurrent.futures import ThreadPoolExecutor
        POOL = ThreadPoolExecutor(a.threads)
    os.makedirs(a.out, exist_ok=True)
    tag = os.path.basename(a.data)[len('mcC_GX_'):-4]
    name = f'invc_{tag}_{a.model}' + (f'_th{a.thc:g}' if a.model == 'C' else '') + ('_lobe' if a.lobe else '') \
        + f'_z{a.zfit:g}{a.label}'
    logf = open(os.path.join(a.out, name + '.log'), 'w', encoding='utf-8')

    def log(s):
        print(s, flush=True); logf.write(s + '\n'); logf.flush()

    t00 = time.time()
    Zp, taus, gd, sig, meta = load_data(a.data, a.zfit, a.dzc)
    D = meta['Dch']; zmod = a.zmod or max(a.zfit, D)
    vt_fun = lambda z: vprof(z, D, meta['vmax'], meta['skew'])
    M = ModelC(a.medium, a.model, Zp, taus, D, zmod, thc=a.thc, lib=a.lib, data_fn=a.data, gpu=not a.cpu,
               lib_chunk=a.lib_chunk or None)
    F = Fit(M, gd, sig, nknots=a.nknots, lam=a.lam)
    vt = vt_fun(M.zl)
    log(f'{name}: {len(Zp)} planes to {a.zfit:g} um, channel D = {D:g} um, vmax {meta["vmax"]:g} um/s, skew {meta["skew"]:g}, '
        f'bottom {meta["bottom"]}; model {a.model}' + (f', theta_c {a.thc:g}, library {M.lib_nchain} chains, '
                                                      f'{M.lib_nvert} vertices' if a.model == 'C' else ''))
    if a.model == 'C' and a.smooth_wide > 0:
        M.S = smooth_matrix(Zp, a.smooth_from, a.smooth_wide)
        nw = M.S.astype(bool).sum(axis=1)
        log(f'wide part smoothed over gates from {a.smooth_from:g} um, window {a.smooth_wide:g} um x Z / 1 mm; gates per '
            'window at 1/2/3/6 mm: ' + ' '.join(str(int(nw[int(np.argmin(np.abs(Zp - z)))])) for z in (1000, 2000, 3000, 6000)
                                                if z <= Zp.max() + 1e-6))
    # start
    if a.start:
        S = np.load(a.start)
        c = np.linalg.lstsq(F.Bl, np.interp(M.zl, S['zc'], S['v_est']) * (M.zl < D), rcond=None)[0]
        log(f'start from {a.start}')
    else:
        shape = np.sin(np.pi * np.minimum(M.zl, D) / D) * (M.zl < D)
        cs = np.linalg.lstsq(F.Bl, shape, rcond=None)[0]
        amps = np.geomspace(300, 24000, 16)
        fa = [float(F.resid(A_ * cs) @ F.resid(A_ * cs)) for A_ in amps]
        c = amps[int(np.argmin(fa))] * cs
        log(f'start: generic shape, amplitude {amps[int(np.argmin(fa))]:.0f} um/s')
    ref_dir = os.path.dirname(a.data); suffix = tag[len(a.medium):]
    hist = []
    nout = a.outer if a.model == 'C' else 1
    for k in range(nout):
        t0 = time.time()
        if a.model == 'C':
            vl, vp = F.vel(c)
            fut = None
            if a.wide_chains > 0:                    # GPU chain run in a thread while model A runs on the CPU
                from concurrent.futures import ThreadPoolExecutor
                fut = ThreadPoolExecutor(1).submit(M.wide_offset, vl, a.wide_chains, zmod, log, a.model_noise > 0)
            G1A = M.n1_model_a(vl, ref_dir, suffix, zmod, a.lobe)
            M.Delta = G1A - M.g1_ehf(vl, vp)
            if fut is not None:
                fut.result()
            log(f'outer {k + 1}: n = 1 correction in {time.time() - t0:.0f} s; Delta/G(0) at tau = 0, 0.5/1/1.5 mm: '
                + ' '.join(f'{np.interp(z, Zp, M.Delta[:, 0] / np.abs(M.G(vl, vp)[:, 0])):+.3f}' for z in (500, 1000, 1500)))
            if a.model_noise > 0:
                var_cv = chain_noise_var(G1A, *M.Hhalves, S=M.S)
                F.sw = np.sqrt(sig[:, None] ** 2 + a.model_noise * var_cv)
                q = (a.model_noise * var_cv[:, 1:] / sig[:, None] ** 2).mean(axis=1)
                log(f'outer {k + 1}: model-noise weights, kappa {a.model_noise:g}: kappa var_cv / sigma^2 per 0.5 mm band '
                    + ' '.join(f'{q[(Zp > lo) & (Zp <= lo + 500)].mean():.2f}' for lo in np.arange(0, Zp.max(), 500)))
        if a.continuation and k == 0:
            for frac in (1 / 3, 2 / 3):
                F.sel = Zp <= frac * Zp.max() + 1e-9
                c, f = F.lm(c, a.maxit, log)
                log(f'  continuation {frac:.2f}: {F.sel.sum()} planes, chi2 {f:.1f}')
            F.sel = np.ones(len(Zp), bool)
        c, f = F.lm(c, a.maxit, log)
        vl, vp = F.vel(c)
        be = band_errors(M.zl, vl, vt, meta['vmax'], a.zfit)
        hist.append(dict(c=c.copy(), v=vl.copy(), chi2=f, Delta=M.Delta.copy(), Woff=M.Woff.copy()))
        if F.sw is not None:
            gmk, _ = F.g(c)
            log(f'outer {k + 1}: chi2/n with the data noise only {chi2_data(gmk, gd, sig, F, c) / gd[:, 1:].size:.2f}')
        log(f'outer {k + 1}: chi2/n {f / gd[:, 1:].size:.2f}; error % of vmax median (rms) 0-0.5/0.5-1/1-1.5/1.5-2 mm: '
            + ', '.join(f'{m_:+.1f} ({r_:.1f})' for m_, r_ in be) + f'; {time.time() - t0:.0f} s; {M.nev} evaluations')
    # final quantities
    vl, vp = F.vel(c)
    gfit, Gfit = F.g(c)
    # true profile: chi2 of the forward model-C run at the true profile (--ctrue, full statistics), else of the
    # fitted model (library + current corrections) evaluated at the true profile
    ct = np.linalg.lstsq(F.Bl, vt, rcond=None)[0]
    if a.model == 'C' and a.ctrue:
        T = np.load(a.ctrue)
        ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp])
        Gt = T['G'][ix]
        if M.S is not None:                     # same smoothing as the fit's model
            Gt = T['G1'][ix] + smooth_wide(Gt - T['G1'][ix], M.S)
        gt = np.abs(Gt) / np.abs(Gt[:, :1])
    else:
        gt, _ = F.g(ct)
    chi2_true = float(F.resid_from_g(gt, ct) @ F.resid_from_g(gt, ct))
    n = gd[:, 1:].size
    c2d, c2td = chi2_data(gfit, gd, sig, F, c), chi2_data(gt, gd, sig, F, ct)
    if F.sw is not None:
        log(f'{name}: with the data noise only (as the unweighted fits): chi2/n {c2d / n:.2f} (true profile {c2td / n:.2f})')
    be = band_errors(M.zl, vl, vt, meta['vmax'], a.zfit)
    log(f'{name}: chi2/n {f / n:.2f} (true profile {chi2_true / n:.2f}); error % of vmax median (rms) 0-0.5/0.5-1/1-1.5/1.5-2 mm: '
        + ', '.join(f'{m_:+.1f} ({r_:.1f})' for m_, r_ in be) + f'; total {time.time() - t00:.0f} s')
    sv = F.sigma_v(c, f / n)
    log(f'formal sigma_v (scaled by sqrt(chi2/n)), % of vmax, median per band: ' + ', '.join(
        f'{np.median(100 * sv[(M.zl >= lo) & (M.zl < lo + 500) & (M.zl <= a.zfit)] / meta["vmax"]):.1f}'
        for lo in (0, 500, 1000, 1500) if ((M.zl >= lo) & (M.zl <= a.zfit)).any()))
    np.savez(os.path.join(a.out, name + '.npz'), zc=M.zl, v_est=vl, v_true=vt, sigma_v=sv, coef=c, Z=Zp, taus=taus, g_data=gd, g_fit=gfit,
             G_fit=Gfit, sig=sig, chi2=f, chi2_true=chi2_true, n=n, bands=np.array(be), model=a.model, thc=a.thc,
             medium=a.medium, data=a.data, lib=str(a.lib), D=D, vmax=meta['vmax'], skew=meta['skew'], zfit=a.zfit,
             rate_data=rate(gd, taus), rate_fit=rate(gfit, taus), v_hist=np.array([h['v'] for h in hist]),
             chi2_hist=np.array([h['chi2'] for h in hist]), Delta=M.Delta, Woff=M.Woff, lobe=a.lobe, start=str(a.start),
             wide_chains=a.wide_chains, smooth_wide=a.smooth_wide, smooth_from=a.smooth_from,
             model_noise=a.model_noise, sig_w=F.sw if F.sw is not None else np.zeros(0), chi2_data=c2d, chi2_true_data=c2td)
    logf.close()


if __name__ == '__main__':
    main()
