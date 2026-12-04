"""Flow profile and scattering coefficients of flow and background with the kernel model (CPU; Claude, 3 Dec 2026).
Asked by Gijs: fit the velocity profile and mu_s in both the flow (z < D = 2 mm) and the background (z > D).

Parameters: the parametric profile of kernel_param.py (a_0 .. a_{N_a - 1}, walls at 0 and D) and mu_1, mu_2 (1/mm).
Model: kernel_analyse.KernelModel (Pade closure, smoothed over gates as the fits) with every mu-dependent part taken at
(mu_1, mu_2):
  wide part  K(Z_g), W0(Z_g), kappa: the static model-C library reweighted to (mu_1, mu_2) (kernel_mus.py), tabulated on
             a grid of (mu_1, mu_2) and interpolated (cubic per axis; a grid with one mu_1 fixes mu_1); W0 is the 2^26-
             chain run's value at mu_ref times the library's ratio Sum W(mu) / Sum W(mu_ref) per gate;
  n = 1      EHF with mu(z) per layer and the backscatter scaled by mu(Z) / mu_ref (kernel_mus.EHFlayer); the path-delay
             correction Delta of the static model-C fit scaled the same way;
  kappa      first pass: from the moments of the static model-C fit's estimate ('mcfit'), interpolated in mu; outer
             iterations: the library's scalar moments at the estimate (profile and mu), held fixed during each LM pass.
mu is fitted in units of 0.01/mm internally (finite-difference step 0.2/mm); mu_2 enters as |x| (0: matched bottom).
The first run (3 Dec) clamped mu_2 at 0 instead: both data sets went below 0 in the first pass and stayed there (flat chi2,
singular covariance). --scan-mu2 v1,v2,..: profile chi2 over mu_2 instead (profile refitted at each value, kappa at the
estimate, Fisher sigma of mu_2) -> fitpmu_scan_<data>_z<zfit>_K<K>[_<tag>].npz.
--data static   : MC data, static bottom (35/mm below the channel; results_mcG12_cases)
       matched  : MC data, matched bottom (non-scattering below: mu_2 = 0; results_mcG12)
       musb17.5 : MC data, static bottom with half mu_s (run_mc_xprof.bat)
--grid  mu1 values / mu2 values of the moment files (kernel_mus.py --moments, results_kernel/kc_n26_static_mu*)
--start mu_1,mu_2 of the first pass; --fix-mu1: mu_1 held at its start value
--pool   : the gate bins centred below 1.99 mm pooled with the five matched seed-2, 4-7 libraries (kernel and, in the
           outer iterations, kappa; per-chain normalised, kernel_param.pool_dicts). Valid with mu_1 fixed at mu_ref = 35/mm
           only: a path reaching below the channel has Z_g >= 2 mm, so at shallower gates the moments depend on neither mu_2 nor
           the backdrop (validate_kernel_mus.py (5): the static library alone is 31 % high in <Q> at 1.5-2 mm, one chain).
           The first-pass kappa stays the static library's ('mcfit' names another profile in the matched files).
--pool-static: the static library pooled at every gate bin with the five static libraries of seeds 8-12 (same backdrop;
           run_lib_static_seeds.bat; grid moments by kernel_mus.py --lib <library> --out results_kernel/mus/kc_n22s<s>_static
           --moments --mu <the grid>): kernel, W0 ratio and kappa (first pass from the pooled 'mcfit' moments, then at the
           estimate); with --pool, the bins shallower than 1.99 mm also pooled with the matched libraries (eleven in all).
--ld-hybrid: leg diffusion and end delay in the wide part (option A, chosen by Gijs on 4 Dec 2026; off by default;
           needs --pool-static). Leg-diffusion libraries can be reweighted exactly only to mu_2 = 0 and mu_ref
           (results_kernel/mus_ld/SUMMARY_mus_ld.md), so every per-chain moment array (S0, SM, SQ, SR) is taken as
               M(mu_2) = M_st(mu_2) + (1 - t) [M_ld(0) - M_st(0)] + t [M_ld(35) - M_st(35)],   t = mu_2 / 35,
           M_st the straight moments as pooled above, M_ld the six leg-diffusion libraries (seeds 2, 8-12,
           results_kernel/mus_ld/kc_n22s<s>lde_static_mu35_*) pooled at every gate: the straight mu_2 dependence plus the
           leg-diffusion difference interpolated linearly in mu_2. It is the leg-diffusion model at mu_2 = 0 and 35, and
           at gates shallower than 2 mm at every mu_2 (no path there reaches below the channel, so M_st does not depend on
           mu_2 and the matched libraries of --pool cancel). W0 = W0ref * W(mu_2) / W_st(35): the leg-diffusion power
           relative to the straight one, on the 2^26-chain run's scale. kappa at the estimate the same way (the straight
           libraries at mu_2, 0 and 35, the leg-diffusion libraries at 0 and 35). n = 1 and Delta as without the option.
-> results_kernel/param/fitpmu_<data>_z<zfit>_K<K>[_<tag>].npz and the log
Usage: python kernel_param_mu.py --data static --K 2 --start 35,26.25 [--fix-mu1] [--zfit 3000] [--outer 2] [--pool --tag pool6]
"""
import os, sys, math, time, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
from scipy.interpolate import CubicSpline
import invert_model_c as IMC
from invert_model_c import load_data, smooth_matrix, smooth_wide, Fit, band_errors
import kernel_analyse as KA
import kernel_closure as KC
import kernel_param as KP
import kernel_mus as KMU

DATA = {'static': 'results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz',
        'matched': 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz',
        'musb17.5': 'results_mcG12_cases/mcC_GX_blood_static_musb17.5_zg6000_cap15.npz'}
TRUE_MU = {'static': (35.0, 35.0), 'matched': (35.0, 0.0), 'musb17.5': (35.0, 17.5)}
MSCALE = 100.0                                    # internal units of mu: 0.01/mm
LIBD = 'results_modelC/libd_static/paths/paths_blood_th20_n26.npz'
POOL_SEEDS = ['', 's4', 's5', 's6', 's7']                         # matched libraries pooled with --pool
POOL_MOM = [f'results_kernel/kc_n26{s}_moments.npz' for s in POOL_SEEDS]
POOL_LIB = [f'results_modelC/deep_blood/paths/paths_blood_th20_n26{s}.npz' for s in POOL_SEEDS]
POOL_BELOW = 1990.0
SPOOL_SEEDS = ['8', '9', '10', '11', '12']                          # static libraries with d pooled with --pool-static
SPOOL_GRID = [f'results_kernel/mus/kc_n22s{s}_static' for s in SPOOL_SEEDS]
SPOOL_LIB = [f'results_modelC/libd_static/paths/paths_blood_th20_n22s{s}.npz' for s in SPOOL_SEEDS]
LD_SEEDS = ['2', '8', '9', '10', '11', '12']                        # leg-diffusion static libraries (--ld-hybrid)
LD_GRID = [f'results_kernel/mus_ld/kc_n22s{s}lde_static' for s in LD_SEEDS]
LD_LIB = [f'results_modelC/libld_static/paths/paths_blood_th20_n22s{s}lde.npz' for s in LD_SEEDS]
MREF = 35.0


def per_chain(M, keys):
    """Moment dict with the arrays `keys` divided by its nchain (a pool_dicts(per_chain=True) result has nchain 1)."""
    M = dict(M); n = int(M['nchain'])
    for k in keys:
        M[k] = np.asarray(M[k], float) / n
    M['nchain'] = 1
    return M


def ld_mix(St, L0, L35, m2, keys):
    """--ld-hybrid: straight moments at mu_2 plus the leg-diffusion difference, linear in mu_2 between 0 and MREF.
    St: {mu_2: per-chain straight dict} for 0, m2 and MREF; L0, L35: per-chain leg-diffusion dicts."""
    t = m2 / MREF; H = dict(St[m2])
    for k in keys:
        H[k] = St[m2][k] + (1 - t) * (L0[k] - St[0.0][k]) + t * (L35[k] - St[MREF][k])
    # A class the straight set has at the same weight at every mu_2 and the leg-diffusion set not at all (e.g. class 0
    # at 2.8 mm) cancels to rounding, st (1 - (1 - t) - t) ~ 1e-16 st, of either sign: such classes (below 1e-12 of
    # their bin's total) are set to 0 in every array, so kernel_arrays never divides two rounding residues.
    S0 = H['S0']; tiny = np.abs(S0) <= 1e-12 * np.abs(S0).sum(axis=0, keepdims=True)
    for k in keys:
        H[k] = np.where(tiny.reshape(tiny.shape + (1,) * (np.ndim(H[k]) - 2)), 0.0, H[k])
    return H


class MuGrid:
    """Interpolated wide-part ingredients over the (mu_1, mu_2) grid of moment files. ld: moment-file prefixes of the
    leg-diffusion libraries (--ld-hybrid), mu_1 = 35 only, grid with mu_2 = 0 and 35."""

    def __init__(self, m1s, m2s, bins, Zp, sm, prefix, pool=None, spool=(), ld=()):
        self.m1s, self.m2s = np.array(m1s, float), np.array(m2s, float)
        mk4 = ['S0', 'SM', 'SQ_mcfit', 'SR_mcfit']
        if ld:
            assert list(self.m1s) == [MREF] and 0.0 in self.m2s and MREF in self.m2s, '--ld-hybrid: mu_1 = 35, mu_2 grid with 0, 35'
            Lm = {m: per_chain(KP.pool_dicts([dict(np.load(f'{p}_{KMU.mu_tag(MREF, m)}_moments.npz', allow_pickle=True))
                                              for p in ld], mk4, np.inf), mk4) for m in (0.0, MREF)}
        Kt, W, kap = [], [], []
        for m1 in self.m1s:
            Kr, Wr, kr = [], [], []
            Ms, Mks = {}, {}
            for m2 in self.m2s:
                tag = KMU.mu_tag(m1, m2)
                M = dict(np.load(f'{prefix}_{tag}_moments.npz', allow_pickle=True))
                if spool:                    # further static libraries: same backdrop, so pooled at every gate
                    Ms_ = [M] + [dict(np.load(f'{p}_{tag}_moments.npz', allow_pickle=True)) for p in spool]
                    M = KP.pool_dicts(Ms_, mk4, np.inf)
                Mk = KP.pool_dicts([M] + pool, ['S0', 'SM'], POOL_BELOW, per_chain=True) if pool else M
                Ms[m2], Mks[m2] = M, Mk
            if ld:                           # straight per chain at mu_2, 0, 35, plus the interpolated difference
                Wst = sm @ per_chain(Mks[MREF], ['S0'])['S0'][:, bins].sum(axis=0)
                Mc = {m: per_chain(Ms[m], mk4) for m in self.m2s}; Mkc = {m: per_chain(Mks[m], ['S0', 'SM']) for m in self.m2s}
                for m2 in self.m2s:
                    Ms[m2] = ld_mix(Mc, Lm[0.0], Lm[MREF], m2, mk4)
                    Mks[m2] = ld_mix(Mkc, Lm[0.0], Lm[MREF], m2, ['S0', 'SM'])
                    S0c = Mks[m2]['S0'][:, bins]
                    assert (S0c >= 0).all() and (S0c.sum(axis=0) > 0).all(), \
                        f'--ld-hybrid: negative class weight at mu_2 = {m2} (min {S0c.min():.3g}); kernel_arrays drops such classes'
            for m2 in self.m2s:
                M, Mk = Ms[m2], Mks[m2]
                Kc, fc = KA.kernel_arrays(Mk, bins, Zp, sm)
                Kr.append(np.einsum('cz,czij->zij', fc, Kc))
                Wr.append(sm @ Mk['S0'][:, bins].sum(axis=0))
                _, mk, rk, _, _ = KA.class_moments(M, bins, 'mcfit', sm)
                kr.append(4 * (rk - mk ** 2 / 8) / mk ** 2)
            Kt.append(Kr); W.append(Wr); kap.append(kr)
        self.Kt, self.W, self.kap = np.array(Kt), np.array(W), np.array(kap)        # (n1, n2, ...)
        i1 = int(np.argmin(np.abs(self.m1s - 35.0))); i2 = int(np.argmin(np.abs(self.m2s - 35.0)))
        self.Wref = Wst if ld else self.W[i1, i2]   # --ld-hybrid: relative to the straight power at 35/mm

    def _interp(self, A, m1, m2):
        def along(x, xs, A_):
            if len(xs) == 1:
                return A_[0]
            if len(xs) < 4:
                return np.apply_along_axis(lambda y: np.interp(x, xs, y), 0, A_)
            return CubicSpline(xs, A_, axis=0)(x)
        return along(m2, self.m2s, along(m1, self.m1s, A))

    def at(self, m1, m2):
        return self._interp(self.Kt, m1, m2), self._interp(self.W, m1, m2) / self.Wref, self._interp(self.kap, m1, m2)


class MuModel(KA.KernelModel):
    """KernelModel with every mu-dependent part at (mu_1, mu_2)."""

    def setup_mu(self, grid, W0ref, Delta_ref, mref_mm):
        self.grid, self.W0ref, self.Delta_ref, self.mref = grid, W0ref, Delta_ref, mref_mm
        self.EL = KMU.EHFlayer(self.med.mus, self.med.g, self.med.dz, self.med.nz, kernel=self.E1_kernel)
        self.E1 = self.EL; self.fc = np.ones((1, len(self.Zp))); self.kappa_fixed = None

    def set_mu(self, m1, m2):
        m2 = max(m2, 0.0)
        self.mu = (m1, m2)
        Kt, wr, kap = self.grid.at(m1, m2)
        self.Kc = Kt[None]; self.W0 = self.W0ref * wr
        self.kappa = kap if self.kappa_fixed is None else self.kappa_fixed
        mul = np.where(self.med.zc < KMU.DCH, m1, m2); self.EL.set_mu(mul)
        self.Delta = self.Delta_ref * (np.where(self.Zp < KMU.DCH, m1, m2) / self.mref)[:, None]


class MuFit(KP.ParamFit):
    """ParamFit with mu_1, mu_2 (internal units 0.01/mm) after the profile parameters."""

    def __init__(self, M, gd, sig, K, fix_mu1=False):
        super().__init__(M, gd, sig, K); self.fix_mu1 = fix_mu1; self.m1_fixed = None

    def split(self, x):
        x = np.asarray(x, float); a = x[:self.K]
        m1 = self.m1_fixed if self.fix_mu1 else x[self.K] / MSCALE
        m2 = abs(x[-1]) / MSCALE        # reflection at 0 (the first version clamped at 0: flat below, the fit stuck there)
        return a, m1, m2

    def g(self, x, base=None, col=None):
        a, m1, m2 = self.split(x)
        self.M.set_mu(m1, m2)
        return KP.ParamFit.g(self, a)

    def resid_from_g(self, gm, x):
        s = self.sel
        return ((gm[s, 1:] - self.gd[s, 1:]) / self.sig[s, None]).ravel()

    def jac(self, x):
        gm, _ = self.g(x); r0 = self.resid_from_g(gm, x); cols = []
        for i in range(len(x)):
            xp = np.array(x, float); xp[i] += self.h
            cols.append((self.resid_from_g(self.g(xp)[0], xp) - r0) / self.h)
        self.g(x)
        return np.array(cols).T


def kappa_at(P, S, vfun, m1, m2, bins, sm, pool=None, ld=None):
    """kappa at the estimate: the static library reweighted to (m1, m2) (P: one library, or a list of static libraries,
    pooled at every gate); with pool = (matched setup, [libraries]) the bins below POOL_BELOW pooled with the matched
    libraries' scalar moments (m1 = mu_ref). ld: the leg-diffusion libraries (--ld-hybrid, kappa_ld)."""
    if ld is not None:
        return kappa_ld(P, S, vfun, m1, m2, bins, sm, pool, ld)
    Pl = P if isinstance(P, list) else [P]
    rs = [KMU.moments_mu(argparse.Namespace(lib=LIBD, out='', chunk=300000), S, [(m1, m2)], {'est': vfun},
                         matrix=False, save=False, P=Pi, quiet=True)[(m1, m2)] for Pi in Pl]
    res = KP.pool_dicts(rs, ['S0', 'SQ_est', 'SR_est'], np.inf) if len(rs) > 1 else rs[0]
    if pool:
        Sm, Ps = pool; Ms = [res]
        for Pm in Ps:
            S0, SQ, SR = KC.scalar_moments(Pm, Sm, {'est': vfun})
            Ms.append(dict(S0=S0, SQ_est=SQ['est'], SR_est=SR['est'], nb=Pm['nb'], edges0=Pm['edges0'], dZ=Pm['dZ'],
                           nchain=Pm['nchain']))
        res = KP.pool_dicts(Ms, ['S0', 'SQ_est', 'SR_est'], POOL_BELOW, per_chain=True)
    _, mk, rk, _, _ = KA.class_moments(res, bins, 'est', sm)
    return 4 * (rk - mk ** 2 / 8) / mk ** 2


def kappa_ld(P, S, vfun, m1, m2, bins, sm, pool, ld):
    """--ld-hybrid kappa at the estimate: scalar moments of the straight static libraries P at mu_2, 0 and 35 (one pass
    per library; bins below POOL_BELOW pooled with the matched libraries as in kappa_at) and of the leg-diffusion
    libraries ld at 0 and 35, combined by ld_mix. Library passes in threads (IMC.POOL)."""
    assert m1 == MREF, '--ld-hybrid: mu_1 = 35/mm'
    keys = ['S0', 'SQ_est', 'SR_est']; Pl = P if isinstance(P, list) else [P]
    tg = sorted({(MREF, float(m2)), (MREF, 0.0), (MREF, MREF)})
    ns = argparse.Namespace(lib=LIBD, out='', chunk=300000)
    mom = lambda Pi, t: KMU.moments_mu(ns, S, t, {'est': vfun}, matrix=False, save=False, P=Pi, quiet=True)
    rst = list(IMC.POOL.map(lambda Pi: mom(Pi, tg), Pl))
    rld = list(IMC.POOL.map(lambda Pi: mom(Pi, [(MREF, 0.0), (MREF, MREF)]), ld))
    if pool:
        Sm, Ps = pool
        def sc(Pm):
            S0, SQ, SR = KC.scalar_moments(Pm, Sm, {'est': vfun})
            return dict(S0=S0, SQ_est=SQ['est'], SR_est=SR['est'], nb=Pm['nb'], edges0=Pm['edges0'], dZ=Pm['dZ'],
                        nchain=Pm['nchain'])
        mp = list(IMC.POOL.map(sc, Ps))
    St = {}
    for t in tg:
        r = KP.pool_dicts([x[t] for x in rst], keys, np.inf)
        if pool:
            r = KP.pool_dicts([r] + mp, keys, POOL_BELOW, per_chain=True)
        St[t[1]] = per_chain(r, keys)
    L = {m: per_chain(KP.pool_dicts([x[(MREF, m)] for x in rld], keys, np.inf), keys) for m in (0.0, MREF)}
    res = ld_mix(St, L[0.0], L[MREF], float(m2), keys)
    _, mk, rk, _, _ = KA.class_moments(res, bins, 'est', sm)
    return 4 * (rk - mk ** 2 / 8) / mk ** 2


def static_libs(a):
    """The static library with d, plus the further static seeds with --pool-static (a list then)."""
    P = KC.load_lib(argparse.Namespace(lib=LIBD, half=-1))
    return [P] + [KC.load_lib(argparse.Namespace(lib=f, half=-1)) for f in SPOOL_LIB] if a.pool_static else P


def ld_libs(a):
    """The leg-diffusion libraries with --ld-hybrid, else None."""
    return [KC.load_lib(argparse.Namespace(lib=f, half=-1)) for f in LD_LIB] if a.ld_hybrid else None


def scan_mu2(a, KMd, gd, sig, sel, n, vt, bins, sm, Sm, log):
    """Profile chi2 over mu_2 (mu_1 = 35/mm): at each value the profile refitted with kappa at the estimate (two passes),
    and the Fisher sigma of mu_2 there (profile and mu_2 free, data noise; also scaled by chi2/n when above 1)."""
    S = KC.setup(); P = static_libs(a); PL = ld_libs(a)
    pool = (Sm, [KC.load_lib(argparse.Namespace(lib=f, half=-1)) for f in POOL_LIB]) if a.pool else None
    c = np.array([float(v) for v in a.scan_start.split(',')])[:a.K]
    Fp = KP.ParamFit(KMd, gd, sig, a.K); Fp.sel = sel
    R = {k: [] for k in ('m2', 'chi2', 'a', 'bands', 's_m2', 'kappa')}; t0 = time.time()
    log(f'    profile chi2 over mu_2 (mu_1 = 35/mm), start a = {" ".join(f"{v:.0f}" for v in c)}; kappa at the estimate, two passes')
    for m2 in [float(v) for v in a.scan_mu2.split(',')]:
        for it in range(2):
            vl, _ = Fp.vel(c)
            KMd.kappa_fixed = kappa_at(P, S, KC._layers(KMd.zl, vl), 35.0, m2, bins, sm, pool, PL)
            KMd.set_mu(35.0, m2); lines = []
            c, f = Fp.lm(c, maxit=40, log=lines.append)
        Fm = MuFit(KMd, gd, sig, a.K, True); Fm.m1_fixed = 35.0; Fm.sel = sel
        J = Fm.jac(np.concatenate([c, [m2 * MSCALE]]))
        s_m2 = math.sqrt(np.linalg.pinv(J.T @ J)[-1, -1]) / MSCALE
        vl, _ = Fp.vel(c); be = band_errors(KMd.zl, vl, vt, KP.VMAX, 3000.0)
        log(f'    mu_2 = {m2:5.2f}: chi2/n {f / n:.4f} (chi2 {f:.1f}), a = {" ".join(f"{v:.0f}" for v in c)}, error '
            + ' / '.join(f'{b[0]:+.1f}' for b in be) + f'; Fisher sigma(mu_2) {s_m2:.1f}/mm (x sqrt(chi2/n): '
            f'{s_m2 * math.sqrt(max(f / n, 1.0)):.1f}); {time.time() - t0:.0f} s')
        for k, v in zip(R, (m2, f, c.copy(), np.array(be), s_m2, KMd.kappa_fixed)):
            R[k].append(v)
    ch = np.array(R['chi2'])
    log('    Delta chi2 against the minimum over the scan: ' + ' '.join(f'{m:g}: {x:.1f}' for m, x in zip(R['m2'], ch - ch.min())))
    tag = f'fitpmu_scan_{a.data}_z{int(a.zfit)}_K{a.K}' + (f'_{a.tag}' if a.tag else '')
    np.savez(f'{KP.OUTD}/{tag}.npz', n=n, mu_true=np.array(TRUE_MU[a.data]), **{k: np.array(v) for k, v in R.items()})


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--data', required=True, choices=tuple(DATA))
    p.add_argument('--K', type=int, default=2)
    p.add_argument('--zfit', type=float, default=3000.0)
    p.add_argument('--start', default='35,26.25')
    p.add_argument('--fix-mu1', action='store_true')
    p.add_argument('--grid1', default='35'); p.add_argument('--grid2', default='0,8.75,17.5,26.25,35')
    p.add_argument('--outer', type=int, default=2)
    p.add_argument('--tag', default='')
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--pool', action='store_true', help='bins below 1.99 mm pooled with the matched seed libraries')
    p.add_argument('--pool-static', action='store_true', help='all bins pooled with the static seed 8-12 libraries')
    p.add_argument('--scan-mu2', default='', help='comma-separated mu_2 (1/mm): profile chi2 instead of the fit (mu_1 = 35)')
    p.add_argument('--scan-start', default='4956,-137', help='profile parameters to start the scan from')
    p.add_argument('--ld-hybrid', action='store_true', help='leg-diffusion difference interpolated in mu_2 (needs --pool-static)')
    a = p.parse_args()
    if a.ld_hybrid:
        assert a.pool_static, '--ld-hybrid: the straight set must be the six static libraries (--pool-static)'
    from concurrent.futures import ThreadPoolExecutor
    IMC.POOL = ThreadPoolExecutor(a.threads)
    if a.pool:
        assert [float(x) for x in a.grid1.split(',')] == [35.0], '--pool: mu_1 fixed at mu_ref = 35/mm (--grid1 35)'
        Sm = KC.setup()                                               # matched setup (medium to 2 mm), before the switch
        pool_mom = [dict(np.load(f, allow_pickle=True)) for f in POOL_MOM]
    KC.use_case('static'); KA.use_case('static')
    log = lambda s: print(s, flush=True)
    M, Zp, taus, _, _, bins = KA.load_all()                       # static moments: bins and the reference
    sm = smooth_matrix(Zp, 1000.0, 200.0)
    Zs, ts, gd, sig, meta = load_data(DATA[a.data], 3000, 50.0); assert np.allclose(Zs, Zp) and np.allclose(ts, taus)
    grid = MuGrid([float(x) for x in a.grid1.split(',')], [float(x) for x in a.grid2.split(',')], bins, Zp, sm,
                  'results_kernel/kc_n26_static', pool=pool_mom if a.pool else None,
                  spool=SPOOL_GRID if a.pool_static else (), ld=LD_GRID if a.ld_hybrid else ())
    Kc, fc = KA.kernel_arrays(M, bins, Zp, sm)
    Delta = np.load(KA.MCFIT, allow_pickle=True)['Delta']
    T = np.load(KA.CTRUE); ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp])
    W0ref = np.real(T['G'][ix, 0] - T['G1'][ix, 0])
    from model_b import kernel_cut
    KMd = MuModel(Zp, taus, Kc, fc, W0ref, Delta, 'pade', np.zeros(len(Zp)))
    KMd.E1_kernel = kernel_cut(KMd.pdf, 20.0)
    KMd.setup_mu(grid, W0ref, Delta, 35.0)
    m1s, m2s = (float(x) for x in a.start.split(','))
    if a.fix_mu1 or len(grid.m1s) == 1:
        a.fix_mu1 = True; m1s = grid.m1s[0] if len(grid.m1s) == 1 else m1s
    F = MuFit(KMd, gd, sig, a.K, a.fix_mu1); F.m1_fixed = m1s
    sel = Zp <= a.zfit + 1e-6; F.sel = sel; n = gd[sel, 1:].size
    E = np.load(KA.START, allow_pickle=True); mm = (E['zc'] > 0) & (E['zc'] <= 1000.0)
    a0 = np.zeros(a.K); a0[:1] = np.linalg.lstsq(KP.phi(E['zc'][mm], 1), E['v_est'][mm], rcond=None)[0]
    x = np.concatenate([a0, ([] if a.fix_mu1 else [m1s * MSCALE]), [m2s * MSCALE]])
    vt = KP.truth('true')[0](KMd.zl); mt = TRUE_MU[a.data]
    log(f'{a.data} data, gates to {a.zfit / 1000:g} mm, N_a = {a.K}, mu grid {list(grid.m1s)} x {list(grid.m2s)} /mm, start '
        f'mu = ({m1s:g}, {m2s:g}){" (mu_1 fixed)" if a.fix_mu1 else ""}, truth ({mt[0]:g}, {mt[1]:g}) /mm'
        + (f'; gate bins below {POOL_BELOW:g} um pooled with ' + ', '.join(POOL_LIB) if a.pool else '')
        + ('; all gate bins pooled with ' + ', '.join(SPOOL_LIB) if a.pool_static else '')
        + ('; --ld-hybrid: leg-diffusion difference from ' + ', '.join(LD_LIB) + ', linear in mu_2' if a.ld_hybrid else ''))
    # chi2 of the truth (profile and mu) with kappa of the reference profile at the true mu
    KMd.kappa_fixed = None
    xt = np.concatenate([np.array([KP.VMAX] + [0.0] * (a.K - 1)), ([] if a.fix_mu1 else [mt[0] * MSCALE]), [mt[1] * MSCALE]])
    if a.fix_mu1:
        F.m1_fixed = mt[0]
    c2t = float((F.resid_from_g(F.g(xt)[0], xt) ** 2).sum()); F.m1_fixed = m1s
    log(f'    true profile and true mu: chi2/n {c2t / n:.3f} (kappa from the model-C estimate, interpolated in mu)')
    if a.scan_mu2:
        assert a.fix_mu1 and float(F.m1_fixed) == 35.0, '--scan-mu2: mu_1 fixed at 35/mm'
        return scan_mu2(a, KMd, gd, sig, sel, n, vt, bins, sm, Sm if a.pool else None, log)
    P = S = PL = None; khist = []
    t0 = time.time()
    for it in range(a.outer + 1):
        lines = []
        x, f = F.lm(x, maxit=40, log=lines.append)
        aa, m1, m2 = F.split(x); vl, _ = F.vel(aa); be = band_errors(KMd.zl, vl, vt, KP.VMAX, 3000.0)
        log(f'    outer {it}: chi2/n {f / n:.3f}, mu = ({m1:.2f}, {m2:.2f}) /mm, error ' + ' / '.join(f'{b[0]:+.1f}' for b in be)
            + f', a = {" ".join(f"{v:.0f}" for v in aa)}, {len(lines)} LM iterations, {time.time() - t0:.0f} s')
        if it < a.outer:
            if P is None:
                S = KC.setup(); P = static_libs(a); PL = ld_libs(a)
                pool = (Sm,[KC.load_lib(argparse.Namespace(lib=f, half=-1)) for f in POOL_LIB]) if a.pool else None
            t1 = time.time(); kn = kappa_at(P, S, KC._layers(KMd.zl, vl), m1, max(m2, 0.0), bins, sm, pool, PL)
            log(f'      kappa at the estimate ({time.time() - t1:.0f} s; max change '
                f'{float(np.max(np.abs(kn - KMd.kappa)[sel])):.3f})')
            KMd.kappa_fixed = kn; khist.append(kn)
    J = F.jac(x); cov = np.linalg.pinv(J.T @ J) * max(f / n, 1.0); sd = np.sqrt(np.diag(cov))
    aa, m1, m2 = F.split(x); vl, _ = F.vel(aa); be = band_errors(KMd.zl, vl, vt, KP.VMAX, 3000.0)
    dv = KP.derived(aa, cov[:a.K, :a.K])
    smu = sd[a.K:] / MSCALE
    corr = cov / np.outer(sd, sd)
    log(f'N_a = {a.K}: chi2/n {f / n:.3f} (truth {c2t / n:.3f}); mu_1 = {m1:.2f}'
        + ('' if a.fix_mu1 else f' +- {smu[0]:.2f}') + f' (true {mt[0]:g}), mu_2 = {m2:.2f} +- {smu[-1]:.2f} (true {mt[1]:g}) /mm; '
        f'v_mean {dv["v_mean"][0]:.0f} +- {dv["v_mean"][1]:.0f} (true 3333), v_max {dv["v_max"][0]:.0f} +- {dv["v_max"][1]:.0f} (true 5000)')
    log('    error % of v_max median (rms) 0-0.5/0.5-1/1-1.5/1.5-2 mm: ' + ', '.join(f'{b[0]:+.1f} ({b[1]:.1f})' for b in be)
        + '; correlations of the mu with a_0: ' + ' '.join(f'{corr[0, j]:+.2f}' for j in range(a.K, len(x))))
    tag = f'fitpmu_{a.data}_z{int(a.zfit)}_K{a.K}' + (f'_{a.tag}' if a.tag else '')
    np.savez(f'{KP.OUTD}/{tag}.npz', x=x, cov=cov, chi2=f, chi2_true=c2t, n=n, zc=KMd.zl, v_est=vl, v_true=vt, bands=np.array(be),
             mu=np.array([m1, m2]), mu_sd=smu, mu_true=np.array(mt), kappa=KMd.kappa, kappa_hist=np.array(khist),
             g_data=gd, g_fit=F.g(x)[0], sig=sig, Z=Zp, taus=taus, start=a.start, fix_mu1=a.fix_mu1,
             grid1=grid.m1s, grid2=grid.m2s)


if __name__ == '__main__':
    main()
