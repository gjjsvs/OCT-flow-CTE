"""Doppler-variance kernel of model C: closure test, Fisher analysis and kernel-model fits (CPU; Claude, 2 Dec 2026).

Uses the outputs of kernel_closure.py (moments of the 2^22-chain library and its exact evaluations at test profiles).
Model of the wide part at gate Z_g, with W0(Z_g) = G_wide(Z_g, 0) (does not depend on v):
  gauss  W0 exp(-tau^2 <Q> / 2),                        <Q> = c^T K(Z_g) c
  cum4   W0 exp(-tau^2 <Q> / 2 + tau^4 (<R> - <Q>^2 / 8))  (fourth cumulant; only at the test profiles, as R is quartic in v)
  mix    Sum_c W0_c exp(-tau^2 <Q>_c / 2), classes c of the deepest vertex of the chain (250 um)
  pade   W0 exp(-y / (1 + kappa y)) (kappa >= 0) or W0 exp(-y (1 - kappa y)) (kappa < 0), y = tau^2 <Q> / 2,
         kappa = 4 (<R> - <Q>^2 / 8) / <Q>^2: the tau^2 and tau^4 terms of cum4, bounded at long lags (test profiles only)
  mix4   the mixture with the fourth cumulant in each class (test profiles only)
compared with the exact library evaluation on the same chains, with the b_c table replaced by its series below
0.25 um (kernel_closure.fix_b; the table's linear first cell adds a decay linear in tau at short lags; its effect on
the 1/e rates is given separately).

--closure : rate of |g| of each closure model over that of the exact evaluation, per gate and band; chi2 of the
            closure error in units of the MC data noise (sigma of the fits) per band; with and without the fits'
            smoothing over gates (w1 = 200 um from 1 mm).
--fisher  : Fisher matrix of the B-spline coefficients (the fits' basis, 12 coefficients) for |g| at the true profile,
            kernel model (gauss) for the wide part and the EHF for n = 1 (as the fits), data noise of the MC data,
            gates to 2 and 3 mm; eigen-profiles, their 1-sigma amplitude, and the change of the 1/e rate that a 10 %
            (of v_max) amplitude of each makes at the 1-2 and 2-3 mm gates.
--fit CASE: LM fit with the kernel model (invert_model_c.Fit, EHF start, n = 1 by the EHF plus the Delta of the
            smoothed MC fit, held fixed). Data of the closure cases: exact library evaluation at the true profile,
            noise-free, smoothed over gates as the fits (as are the kernel and kappa in every case; isolates the closure
            error, apart from the library's chain noise in the shape). closure_gauss: Gaussian kernel model; closure_pade: pade with
            kappa(Z_g) from the true profile's moments (optimistic); closure_pade_k: kappa from the moments at the
            estimate of the smoothed model-C fit of the MC data (as an outer iteration at an estimate would);
            closure_pade_k_noisy: the same plus MC-level noise (seed 1). mc_gauss / mc_pade: the MC data, kernel
            and kappa smoothed over gates as the fits, level W0 from the 2^26-chain run, kappa from that estimate.
            --zfit z: only gates to z (output fit_<case>_z<z>).
--halves  : closure error at the true profile from the two halves of the library: systematic part against chain noise.
Usage: python kernel_analyse.py --closure | --halves | --fisher | --fit CASE [--threads 8]
"""
import os, sys, math, time, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
import invert_model_c as IMC
from invert_model_c import load_data, smooth_matrix, smooth_wide, Fit, band_errors, ModelC
from ehf_core import rate

OUT = 'results_kernel/kc_n26'
DATA = 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz'
MCFIT = 'results_modelC/fits/invc_blood_zg6000_cap15_C_th20_z3000_n26w200.npz'
CTRUE = 'results_modelC/deep_blood/modelC_blood_th20_n26.npz'
START = 'results_modelC/fits/invc_blood_zg6000_cap15_ehf_z2000.npz'
ZMOD = 2000.0                                       # medium depth of the n = 1 EHF term (the library's zmed)
PROFS = ('true', 'skew', 'tube1', 'mcfit', 'synfit')
CASES = {'static': dict(OUT='results_kernel/kc_n26_static', DATA='results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz',
                        MCFIT='results_modelC/fits/invc_blood_static_zg6000_cap15_C_th20_z3000_n26.npz',
                        CTRUE='results_modelC/case_static/modelC_blood_th20_n26.npz',
                        START='results_modelC/fits/invc_blood_static_zg6000_cap15_ehf_z3000.npz', ZMOD=3000.0)}


def use_case(name):
    """Other backdrop (kernel_closure.CASES; static bottom, asked by Gijs 3 Dec 2026): moments, data, the model-C fit
    giving Delta and the reference kappa, the 2^26-chain run giving W0, the EHF start, and the medium depth of n = 1."""
    global OUT, DATA, MCFIT, CTRUE, START, ZMOD
    c = CASES[name]; OUT, DATA, MCFIT, CTRUE, START, ZMOD = (c[k] for k in ('OUT', 'DATA', 'MCFIT', 'CTRUE', 'START', 'ZMOD'))
BANDS = [(500, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000)]
ZS = [500, 750, 1000, 1250, 1500, 1750, 2000, 2250, 2500, 2750, 3000]


def load_all():
    M = dict(np.load(OUT + '_moments.npz', allow_pickle=True))
    Zp, taus, gd, sig, meta = load_data(DATA, 3000, 50.0)
    Zc = M['edges0'] + M['dZ'] * (np.arange(int(M['nb'])) + 0.5)
    bins = np.array([int(np.argmin(np.abs(Zc - z))) for z in Zp]); assert np.allclose(Zc[bins], Zp)
    return M, Zp, taus, gd, sig, bins


def class_moments(M, bins, name, S=None):
    """Per-class fractions f_c, <Q>_c, <R>_c and totals at the gates (nan-free: empty classes get f = 0)."""
    S0c = M['S0'][:, bins]; S0 = S0c.sum(axis=0)
    Qc = M['SQ_' + name][:, bins]; Rc = M['SR_' + name][:, bins]
    f = S0c / S0; m = Qc.sum(axis=0) / S0; r = Rc.sum(axis=0) / S0
    with np.errstate(invalid='ignore', divide='ignore'):            # empty classes: the gate's totals (weight 0)
        mc = np.where(S0c > 0, Qc / S0c, m[None, :]); rc = np.where(S0c > 0, Rc / S0c, r[None, :])
    if S is not None:
        m, r = S @ m, S @ r; mc = np.maximum((S @ mc.T).T, 0.0); rc = (S @ rc.T).T
        f = np.maximum((S @ f.T).T, 0.0); f = f / f.sum(axis=0)
    return f, m, r, mc, rc


def monotone(g):
    return np.minimum.accumulate(np.clip(g, 0, 1), axis=1)


def pade(m, r, taus):
    """ln g = -y / (1 + kappa y) (kappa >= 0) or -y (1 - kappa y) (kappa < 0), y = tau^2 <Q> / 2,
    kappa = 4 (<R> - <Q>^2 / 8) / <Q>^2: the same tau^2 and tau^4 terms as cum4, bounded at long lags."""
    y = 0.5 * taus[None, :] ** 2 * m[:, None]; k = (4 * (r - m ** 2 / 8) / m ** 2)[:, None]
    return np.exp(np.where(k >= 0, -y / (1 + np.abs(k) * y), -y * (1 + np.abs(k) * y)))


def closure_curves(f, m, r, mc, rc, taus):
    t2 = taus[None, :] ** 2
    out = {'gauss': np.exp(-0.5 * t2 * m[:, None]),
           'cum4': monotone(np.exp(np.minimum(-0.5 * t2 * m[:, None] + t2 ** 2 * (r - m ** 2 / 8)[:, None], 0.0))),
           'pade': pade(m, r, taus),
           'mix': (f[:, :, None] * np.exp(-0.5 * t2[None] * mc[:, :, None])).sum(axis=0),
           'mix4': monotone((f[:, :, None] * np.exp(np.minimum(-0.5 * t2[None] * mc[:, :, None]
                                                               + t2[None] ** 2 * (rc - mc ** 2 / 8)[:, :, None], 0.0))).sum(axis=0))}
    return out


def exact_H(name, bins, tag='exactq'):
    X = np.load(f'{OUT}_{tag}_{name}.npz')
    return X['H'].sum(axis=0).T[bins]                          # (nZ, ntau), EHF units


def at(Zp, x, z):
    return x[int(np.argmin(np.abs(Zp - z)))]


def closure(a):
    M, Zp, taus, gd, sig, bins = load_all()
    S = smooth_matrix(Zp, 1000.0, 200.0)
    L = ['# Closure test of the Doppler-variance kernel on model C (kernel_analyse.py --closure)\n',
         f'Library {M["lib"]} ({int(M["nchain"])} chains); exact = library evaluation with the b_c series below 0.25 um. '
         'Rate: 1/e rate of |g| of the wide part, closure / exact. chi2: Sum over lags of ((g_closure - g_exact) / sigma)^2 '
         'with sigma the MC data noise per gate (as the fits), per band (each band 10 gates x 26 lags = 260 points).\n']
    for sm in (False, True):
        L.append(f'\n## {"smoothed over gates as the fits (w1 = 200 um from 1 mm)" if sm else "unsmoothed"}\n')
        for name in PROFS:
            H = exact_H(name, bins)
            if sm:
                H = smooth_wide(H, S)
            gx = np.abs(H) / np.abs(H[:, :1]); rx = rate(gx, taus)
            cl = closure_curves(*class_moments(M, bins, name, S if sm else None), taus)
            L += [f'\n### {name}\n', '| closure | ' + ' | '.join(f'{z / 1000:g}' for z in ZS) + ' mm | chi2 per band '
                  + ' / '.join(f'{lo / 1000:g}-{hi / 1000:g}' for lo, hi in BANDS) + ' mm |',
                  '|---|' + '---|' * len(ZS) + '---|']
            if name == 'true' and not sm:
                Ht = exact_H('true', bins, 'exact'); rt = rate(np.abs(Ht) / np.abs(Ht[:, :1]), taus)
                L.append('| b table as in model C | ' + ' | '.join(f'{at(Zp, rt / rx, z):.3f}' for z in ZS) + ' | |')
            for k, g in cl.items():
                rr = rate(g, taus) / rx
                c2 = (((g - gx)[:, 1:] / sig[:, None]) ** 2).sum(axis=1)
                L.append(f'| {k} | ' + ' | '.join(f'{at(Zp, rr, z):.3f}' for z in ZS) + ' | '
                         + ' / '.join(f'{c2[(Zp > lo) & (Zp <= hi)].sum():.0f}' for lo, hi in BANDS) + ' |')
    # total g at the true profile (n = 1 part of the 2^26-chain forward run added; exact in both)
    T = np.load(CTRUE); ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp]); G1 = T['G1'][ix]
    H = exact_H('true', bins); gx = np.abs(G1 + H) / np.abs(G1[:, :1] + H[:, :1]); rx = rate(gx, taus)
    cl = closure_curves(*class_moments(M, bins, 'true'), taus)
    L += ['\n## Total g at the true profile (n = 1 part added, exact in both; unsmoothed)\n',
          '| closure | ' + ' | '.join(f'{z / 1000:g}' for z in ZS) + ' mm | chi2 per band |', '|---|' + '---|' * len(ZS) + '---|',
          '| n = 1 share of G(0) | ' + ' | '.join(f'{at(Zp, np.abs(G1[:, 0]) / np.abs(G1[:, 0] + H[:, 0]), z):.3f}' for z in ZS) + ' | |']
    for k, g in cl.items():
        gt = np.abs(G1 + H[:, :1] * g) / np.abs(G1[:, :1] + H[:, :1])
        c2 = (((gt - gx)[:, 1:] / sig[:, None]) ** 2).sum(axis=1)
        L.append(f'| {k} | ' + ' | '.join(f'{at(Zp, rate(gt, taus) / rx, z):.3f}' for z in ZS) + ' | '
                 + ' / '.join(f'{c2[(Zp > lo) & (Zp <= hi)].sum():.0f}' for lo, hi in BANDS) + ' |')
    # small-lag check and identity
    m = class_moments(M, bins, 'true')[1]; j = 1
    L += ['\n## Checks\n', f'- -ln g at the first lag ({taus[j] * 1e6:.0f} us), exact (series b) / (tau^2 <Q> / 2), at '
          + ', '.join(f'{z / 1000:g} mm: {at(Zp, -np.log(gx_) / (0.5 * taus[j] ** 2 * m), z):.4f}' for z, gx_ in
                      [(z, (np.abs(exact_H("true", bins)) / np.abs(exact_H("true", bins)[:, :1]))[:, j]) for z in (500, 1000, 2000, 3000)])]
    open('results_kernel/closure.md', 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


def halves(a):
    """Closure error at the true profile in the two halves of the library (gid even / odd, kernel_closure.py --half):
    e_h = g_closure,h - g_exact,h = s + n_h. The mean of the halves holds s and noise of the full library's size, half
    their difference the same noise alone, so chi2(mean) - chi2(difference) estimates the chi2 of the systematic
    closure error s."""
    global OUT
    base = OUT; Zp = taus = sig = None; E = {}
    S = None
    for h in (0, 1):
        OUT = f'{base}_h{h}'
        M, Zp, taus, gd, sig, bins = load_all()
        S = smooth_matrix(Zp, 1000.0, 200.0)
        for sm in (False, True):
            H = exact_H('true', bins)
            if sm:
                H = smooth_wide(H, S)
            gx = np.abs(H) / np.abs(H[:, :1])
            cl = closure_curves(*class_moments(M, bins, 'true', S if sm else None), taus)
            for k in ('gauss', 'pade', 'mix'):
                E[h, sm, k] = (cl[k] - gx, rate(cl[k], taus) / rate(gx, taus))
    OUT = base
    L = ['# Closure error at the true profile: systematic part and chain noise, from the two halves of the library\n',
         'chi2 per band (MC data noise, lags 1-26, 10 gates per band) of the mean of the halves\' closure errors (systematic + '
         'noise of the full library) and of half their difference (that noise alone); their difference estimates the '
         'systematic part. Rate: closure / exact per half.\n']
    for sm in (False, True):
        L += [f'\n## {"smoothed (w1 = 200 um from 1 mm)" if sm else "unsmoothed"}\n',
              '| closure | quantity | ' + ' | '.join(f'{lo / 1000:g}-{hi / 1000:g} mm' for lo, hi in BANDS) + ' |',
              '|---|---|' + '---|' * len(BANDS)]
        for k in ('gauss', 'pade', 'mix'):
            e0, e1 = E[0, sm, k][0], E[1, sm, k][0]
            band = lambda x: [(((x[:, 1:]) / sig[:, None]) ** 2)[(Zp > lo) & (Zp <= hi)].sum() for lo, hi in BANDS]
            cm, cd = band(0.5 * (e0 + e1)), band(0.5 * (e0 - e1))
            L.append(f'| {k} | chi2 mean of halves | ' + ' | '.join(f'{x:.0f}' for x in cm) + ' |')
            L.append(f'| {k} | chi2 half difference | ' + ' | '.join(f'{x:.0f}' for x in cd) + ' |')
            L.append(f'| {k} | systematic (difference) | ' + ' | '.join(f'{x - y:.0f}' for x, y in zip(cm, cd)) + ' |')
        L += ['\n| closure, half | ' + ' | '.join(f'{z / 1000:g}' for z in ZS) + ' mm |', '|---|' + '---|' * len(ZS)]
        for k in ('gauss', 'pade'):
            for h in (0, 1):
                L.append(f'| {k}, {h} | ' + ' | '.join(f'{at(Zp, E[h, sm, k][1], z):.3f}' for z in ZS) + ' |')
    open('results_kernel/halves.md', 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


class KernelModel:
    """Duck-typed ModelC for invert_model_c.Fit: n = 1 by the EHF (+ Delta, fixed), wide part by the kernel model."""
    g1_ehf = ModelC.g1_ehf

    def __init__(self, Zp, taus, Kc, fc, W0, Delta, mode, kappa=None):
        self.kappa = kappa
        from run_model_c import _medium
        from model_b import kernel_cut
        from ehf_fast import EHFfast
        self.pdf, self.med = _medium('blood', 0.49, ZMOD); med = self.med
        self.Zp, self.taus, self.D, self.model = Zp, taus, 2000.0, 'C'
        self.js = np.round(Zp / med.dz).astype(int) - 1; self.inmed = self.js < med.nz; self.zl = med.zc
        self.E1 = EHFfast(med.mus, med.g, med.dz, med.nz, kernel=kernel_cut(self.pdf, 20.0))
        self.Kc, self.fc, self.W0, self.Delta, self.mode = Kc, fc, W0, Delta, mode
        kin = np.linspace(0.0, 2000.0, 12)[1:-1]
        from invert_global import bspline_basis
        B = bspline_basis(np.minimum(self.zl, 2000.0), kin, 0.0, 2000.0)[:, 1:-1]; B[self.zl >= 2000.0] = 0.0
        self.Bpinv = np.linalg.pinv(B); self.nev = 0

    def wide(self, c):
        t2 = self.taus[None, :] ** 2
        mc = np.einsum('i,czij,j->cz', c, self.Kc, c)
        if self.mode in ('gauss', 'pade'):
            m = (self.fc * mc).sum(axis=0)
            y = 0.5 * t2 * m[:, None]
            if self.mode == 'gauss':
                return self.W0[:, None] * np.exp(-y)
            k = self.kappa[:, None]                     # shape parameter kappa(Z_g), held fixed (see fit())
            return self.W0[:, None] * np.exp(np.where(k >= 0, -y / (1 + np.abs(k) * y), -y * (1 + np.abs(k) * y)))
        return self.W0[:, None] * (self.fc[:, :, None] * np.exp(-0.5 * t2[None] * mc[:, :, None])).sum(axis=0)

    def G(self, vl, vp, parts=None):
        self.nev += 1
        g1 = self.g1_ehf(vl, vp) if parts is None or 'g1' not in parts else parts['g1']
        self.last_g1 = g1
        return g1 + self.Delta + self.wide(self.Bpinv @ vl)


def kernel_arrays(M, bins, Zp, S=None):
    S0c = M['S0'][:, bins]; S0 = S0c.sum(axis=0); fc = S0c / S0
    with np.errstate(invalid='ignore', divide='ignore'):
        Kc = np.where(S0c[:, :, None, None] > 0, M['SM'][:, bins] / S0c[:, :, None, None], 0.0)
    if S is not None:
        Kc = np.einsum('ij,cjab->ciab', S, Kc); fc = (S @ fc.T).T
    return Kc, fc


def fisher(a):
    M, Zp, taus, gd, sig, bins = load_all()
    R = np.load(MCFIT, allow_pickle=True)
    Kc, fc = kernel_arrays(M, bins, Zp)
    H = exact_H('true', bins); W0 = H[:, 0]
    KM = KernelModel(Zp, taus, Kc, fc, W0, R['Delta'], 'gauss')
    ct = M['ct']; vmax = 5000.0
    F = Fit(KM, gd, sig)
    Bl = F.Bl
    def gmod(c):
        return F.g(c)[0]
    g0 = gmod(ct); h = 20.0
    Jc = np.stack([(gmod(ct + h * np.eye(len(ct))[j]) - g0) / h for j in range(len(ct))], axis=-1)   # (nZ, ntau, p)
    t2 = taus ** 2
    Kt = (Kc * fc[:, :, None, None]).sum(axis=0)
    m = np.einsum('i,zij,j->z', ct, Kt, ct)
    L = ['# Fisher analysis of the kernel model at the true profile (kernel_analyse.py --fisher)\n',
         'B-spline coefficients of the fits (12), |g| at lags 1-26, MC data noise sigma per gate, no smoothing penalty. '
         'Eigen-profile k: v = alpha_k phi_k(z), max |phi_k| = 1; sigma_k = 1-sigma uncertainty of alpha_k in % of v_max; '
         'chi2(10 %) = chi2 change for alpha_k = 10 % of v_max; rate change = rms over the band of the change of the '
         'Gaussian 1/e rate of the wide part (1/2 d<Q>/<Q>) for alpha_k = 10 % of v_max.\n']
    for zfit in (2000.0, 3000.0):
        s = Zp <= zfit
        J = (Jc[s, 1:, :] / sig[s, None, None]).reshape(-1, len(ct))
        lam, U = np.linalg.eigh(J.T @ J); o = np.argsort(lam)[::-1]; lam, U = lam[o], U[:, o]
        L += [f'\n## Gates to {zfit / 1000:g} mm ({s.sum()} gates)\n',
              '| k | eigenvalue | sigma_k (% v_max) | chi2(10 %) | peak of phi_k (mm) | rms depth of phi_k (mm) | rate change 1-2 mm | 2-3 mm |',
              '|---|---|---|---|---|---|---|---|']
        zl = KM.zl
        for k in range(len(lam)):
            ph = Bl @ U[:, k]; amp = np.abs(ph).max(); phn = ph / amp
            sk = 100 * amp / math.sqrt(max(lam[k], 1e-300)) / vmax
            dc = 0.1 * vmax * U[:, k] / amp
            dm = 2 * np.einsum('i,zij,j->z', ct, Kt, dc)
            dr = 0.5 * dm / m
            wz = phn ** 2 * (zl <= 2000); zc_ = math.sqrt((wz * zl ** 2).sum() / wz.sum())
            L.append(f'| {k + 1} | {lam[k]:.3g} | {sk:.2f} | {lam[k] * (0.1 * vmax / amp) ** 2:.3g} | '
                     f'{zl[int(np.argmax(np.abs(phn)))] / 1000:.2f} | {zc_ / 1000:.2f} | '
                     f'{100 * np.sqrt(np.mean(dr[(Zp > 1000) & (Zp <= 2000)] ** 2)):.2f} % | '
                     f'{100 * np.sqrt(np.mean(dr[(Zp > 2000) & (Zp <= 3000)] ** 2)):.2f} % |')
        np.savez(f'results_kernel/fisher_z{int(zfit)}.npz', lam=lam, U=U, Bl=Bl, zl=zl, Jc=Jc, sig=sig, Zp=Zp, taus=taus)
    open('results_kernel/fisher.md', 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


def fit(a):
    M, Zp, taus, gdm, sig, bins = load_all()
    R = np.load(MCFIT, allow_pickle=True); Delta = R['Delta']
    case = a.fit; mode = 'gauss' if 'gauss' in case else 'pade'
    kname = 'true' if case == 'closure_pade' else 'mcfit'      # profile whose moments set kappa(Z_g)
    sm = smooth_matrix(Zp, 1000.0, 200.0)                 # all cases smoothed as the fits (kernel, kappa and data)
    _, mk, rk, _, _ = class_moments(M, bins, kname, sm)
    kappa = 4 * (rk - mk ** 2 / 8) / mk ** 2
    if case.startswith('closure'):
        Kc, fc = kernel_arrays(M, bins, Zp, sm)
        H = smooth_wide(exact_H('true', bins), sm); W0 = H[:, 0]
        KM = KernelModel(Zp, taus, Kc, fc, W0, Delta, mode, kappa)
        Ft = Fit(KM, gdm, sig); vl, vp = Ft.vel(M['ct'])
        Gd = KM.g1_ehf(vl, vp) + Delta + H                               # exact data: same n = 1, exact wide part
        gd = np.abs(Gd) / np.abs(Gd[:, :1])
        if case.endswith('noisy'):
            rng = np.random.default_rng(1)
            gd = gd + rng.standard_normal(gd.shape) * sig[:, None]; gd[:, 0] = 1.0
    else:
        S = smooth_matrix(Zp, 1000.0, 200.0)
        Kc, fc = kernel_arrays(M, bins, Zp, S)
        T = np.load(CTRUE); ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp])
        W0 = np.real(T['G'][ix, 0] - T['G1'][ix, 0])                     # wide level at tau = 0 (v-independent)
        KM = KernelModel(Zp, taus, Kc, fc, W0, Delta, mode, kappa); gd = gdm
    if mode == 'pade':
        print(f'kappa(Z_g) from the {kname} profile at ' + ', '.join(f'{z / 1000:g}' for z in ZS) + ' mm: '
              + ' '.join(f'{at(Zp, kappa, z):+.3f}' for z in ZS), flush=True)
    F = Fit(KM, gd, sig); F.sel = Zp <= a.zfit + 1e-6
    if a.zfit < 3000:
        case = f"{case}_z{int(a.zfit)}"
    E = np.load(START, allow_pickle=True)
    c0 = np.linalg.lstsq(F.Bl, np.interp(KM.zl, E['zc'], E['v_est']), rcond=None)[0]
    t0 = time.time()
    log = lambda s: print(s, flush=True)
    c, f = F.lm(c0, maxit=40, log=log)
    from invert_global import vprof
    vl, vp = F.vel(c); vt = vprof(KM.zl, 2000.0, 5000.0, 0.0)
    gm, Gm = F.g(c); gt, _ = F.g(M['ct'])
    n = gd[F.sel, 1:].size
    c2t = float(F.resid_from_g(gt, M['ct']) @ F.resid_from_g(gt, M['ct']))
    be = band_errors(KM.zl, vl, vt, 5000.0, 3000.0)
    sv = F.sigma_v(c, f / n)
    log(f'kernel fit {case}: chi2/n {f / n:.3f} (true profile {c2t / n:.3f}); error % of vmax median (rms) 0-0.5/0.5-1/1-1.5/1.5-2 mm: '
        + ', '.join(f'{b[0]:+.1f} ({b[1]:.1f})' for b in be) + f'; {time.time() - t0:.0f} s; {KM.nev} evaluations')
    zs = [750, 1000, 1125, 1250, 1375, 1500, 1625, 1750, 1875, 1950]
    log('v_est - v_true (% of v_max) at ' + ', '.join(f'{z / 1000:g}' for z in zs) + ' mm: '
        + ' '.join(f'{np.interp(z, KM.zl, 100 * (vl - vt) / 5000.0):+.1f}' for z in zs))
    log('formal sigma_v (% of v_max) per band: ' + ' / '.join(f'{100 * np.median(sv[(KM.zl >= lo) & (KM.zl < lo + 500)]) / 5000.0:.1f}' for lo in (0, 500, 1000, 1500)))
    np.savez(f'results_kernel/fit_{case}.npz', zc=KM.zl, v_est=vl, v_true=vt, coef=c, chi2=f, chi2_true=c2t, n=n,
             bands=np.array(be), g_data=gd, g_fit=gm, sig=sig, Z=Zp, taus=taus, sigma_v=sv)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--closure', action='store_true'); p.add_argument('--fisher', action='store_true')
    p.add_argument('--halves', action='store_true')
    p.add_argument('--fit', default='', choices=('', 'closure_gauss', 'closure_pade', 'closure_pade_k', 'closure_pade_k_noisy',
                                                 'mc_gauss', 'mc_pade'))
    p.add_argument('--threads', type=int, default=8)
    p.add_argument("--zfit", type=float, default=3000.0, help="deepest gate used by --fit (um); output fit_<case>_z<zfit>")
    a = p.parse_args()
    from concurrent.futures import ThreadPoolExecutor
    IMC.POOL = ThreadPoolExecutor(a.threads)
    if a.closure:
        closure(a)
    if a.halves:
        halves(a)
    if a.fisher:
        fisher(a)
    if a.fit:
        fit(a)
