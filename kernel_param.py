"""Parametric flow profiles with the Doppler-variance kernel model of model C (CPU; Claude, 2 Dec 2026; asked by Gijs).

Family (walls assumed at z = 0 and z = D_fit, default D_fit = D = 2 mm), u = 2 z / D_fit - 1:
    v(z) = (1 - u^2) (a0 + a1 u + a2 u^2 + a3 u^3) on 0 < z < D_fit, 0 elsewhere; nested in K = 1..4 parameters:
  K = 1  Poiseuille, a0 = v_max
  K = 2  + skew: the family of the MC's skewed profile, (1 - u^2)(1 - s u) up to scale, s = -a1 / a0 (s = 0: parabola;
         s > 0: maximum towards the probe)
  K = 3  + bluntness a2 (a2 = a0 gives 1 - u^4, flat-topped; a2 < 0 more peaked)
  K = 4  + a3 (second antisymmetric term: peak position and wall-shear asymmetry no longer tied together)
Derived, with formal sigma: v_mean = (1 / D) int v dz over the nominal D = 2 mm (flow per unit width / 2 mm; equal to
2/3 a0 + 2/15 a2 for D_fit = D), v_max, s, and the depth of the maximum.
The model sees the profile through the fits' B-spline space on 0-2 mm (12 coefficients, kernel_analyse.KernelModel):
K <= 2 is exactly in it (cubic), K = 3, 4 by least squares (relative projection error printed). With D_fit != D the
kernel is computed in the family basis itself (kernel_closure.py --basis-dfit D_fit), as the splines cannot hold the kink.

Forward model as kernel_analyse.py --fit: n = 1 by the EHF plus a fixed Delta (path-delay correction of the model-C
fit of an MC data set: the skewed one for the skew data, the Poiseuille one otherwise; in the exact-model test the same
Delta is in data and model), wide part W0 exp(-y / (1 + kappa y)), y = tau^2 c^T K(Z_g) c / 2 (Pade closure), kernel,
kappa and exact-model data smoothed over gates as the fits (w1 = 200 um from 1 mm).

--data   ex_<profile> : exact-model data, the library's exact evaluation (b_c series, kernel_closure --exact --bfix),
                        noise-free (--noisy: MC-level noise, seed 1). Profiles: true (Poiseuille), skew (0.8), and,
                        outside the family (kernel_closure.xprofile): skewexp (strongly skewed, steep near-wall
                        gradient), blunt3 (1 - |u|^3), tube18 (Poiseuille in a 1.8 mm channel)
         mc_true / mc_skew : the gated MC data (results_mcG12 Poiseuille / results_mcG12_cases skew 0.8)
         mc_skewexp / mc_blunt3 : the gated MC runs of the out-of-family profiles (run_mc_xprof.bat; matched bottom,
                        or with --case static the static one); Delta and the start as for the Poiseuille data
--kappa  own : kappa(Z_g) from the moments of the profile that made the data (a converged outer iteration, if the
               estimate were right)
         ref : from another profile, as a first pass would: the Poiseuille for the skew 0.8 data, the estimate of the
               smoothed model-C fit of the MC data (mcfit) otherwise
--outer N: after each fit, kappa(Z_g) from the library's moments at the estimate (kernel_closure.scalar_moments), refit;
           N times per K, starting from --kappa (K = 1) or the previous K's final kappa
--dfit   : assumed far-wall depth D_fit (um; wall-position error when it differs from the true channel)
--fisher : formal sigma of the parameters and of v(z) at the true profiles (Poiseuille and skew 0.8), gates to 2 and
           3 mm, K = 1..4, MC data noise, kernel model -> results_kernel/param/fisher_param.md
Fits run K = 1..4 in turn, each started from the previous solution (K = 1 from the EHF fit of the Poiseuille MC data,
or the skewed one for the skew data, projected over 0-1 mm).
--case static: the MC data with blood at rest below the channel (results_mcG12_cases, Poiseuille), kernel from the
           static model-C library (medium to 3 mm, kernel_closure.py --case static --moments), Delta and the reference
           kappa from the model-C fit of those data, n = 1 by the EHF in the 3 mm medium (3 Dec 2026, asked by Gijs)
--moments f1,f2,..: kernel from several libraries pooled (sums of the moments of kernel_closure.py --moments, same bins and
           spline basis; nchain summed), e.g. independent seeds; profiles case-specific in name (mcfit, synfit) are left
           out, so with --kappa own only, and without --outer (the kappa passes run over one library). --pool-below Z: pool
           only the gate bins centred below Z (um), deeper bins from f1 alone: for the static backdrop pooled with matched
           libraries (a path reaching below the channel has Z_g >= 2 mm, so the two backdrops give the same moments above
           it). --mtag: label added to the output name (3 Dec 2026).
-> results_kernel/param/fitp_[<case>_]<data>_<kappa>[_noisy]_z<zfit>[_d<dfit>][_o<outer>][_<mtag>]_K<K>.npz
Usage: python kernel_param.py --data ex_true --kappa ref [--zfit 3000] [--noisy] [--dfit 1800] [--outer 3] [--threads 4] | --fisher
"""
import os, sys, math, time, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
import invert_model_c as IMC
from invert_model_c import load_data, smooth_matrix, smooth_wide, Fit, band_errors
from invert_global import vprof
import kernel_analyse as KA
import kernel_closure as KC

D, VMAX, KMAX = 2000.0, 5000.0, 4
DFIT = 2000.0                                                     # assumed far wall (--dfit)
OUTD = 'results_kernel/param'
SKEWDATA = 'results_mcG12_cases/mcC_GX_blood_skew0.8_zg6000_cap15.npz'
SKEWFIT = 'results_modelC/fits/invc_blood_skew0.8_zg6000_cap15_C_th20_z3000_n26.npz'
SKEWSTART = 'results_modelC/fits/invc_blood_skew0.8_zg6000_cap15_ehf_z2000.npz'
PROFILES = ('true', 'skew') + KC.XPROF
CASE = ''                                                         # backdrop (--case): '' matched, 'static'
XDATA = {'': {k: f'results_mcG12_cases/mcC_GX_blood_{k}_zg6000_cap15.npz' for k in ('skewexp', 'blunt3')},
         'static': {k: f'results_mcG12_cases/mcC_GX_blood_static_{k}_zg6000_cap15.npz' for k in ('skewexp', 'blunt3')}}
ZZ = np.linspace(0.0, D, 4001)
WZ = np.full(len(ZZ), ZZ[1] - ZZ[0]); WZ[[0, -1]] *= 0.5; WZ /= D        # trapezoid weights of (1 / D) int_0^D dz
ZS = [250, 500, 750, 1000, 1250, 1500, 1750, 1900]
MOMENTS, POOL_BELOW = [], np.inf                                  # --moments, --pool-below
CASE_NAMES = ('mcfit', 'synfit')                                  # profiles whose meaning depends on the library's case


def pool_dicts(Ms, keys, below=np.inf, per_chain=False):
    """Arrays `keys` (axis 1: gate bins) summed over the moment dicts Ms in the bins centred below `below`, from Ms[0] alone
    deeper. per_chain: each bin divided by the number of chains that contributed to it (nchain then 1), so that sums over
    bins (W0 smoothed over gates) do not jump where the pooling stops."""
    M = dict(Ms[0]); nb = int(M['nb']); Zc = float(M['edges0']) + float(M['dZ']) * (np.arange(nb) + 0.5); pb = Zc < below
    for X in Ms[1:]:
        assert int(X['nb']) == nb and np.isclose(float(X['edges0']), float(M['edges0'])) and np.isclose(float(X['dZ']), float(M['dZ']))
    n0, nall = int(Ms[0]['nchain']), sum(int(X['nchain']) for X in Ms)
    for k in keys:
        A = np.array(Ms[0][k], float); A[:, pb] = sum(np.asarray(X[k], float)[:, pb] for X in Ms)
        if per_chain:
            A[:, pb] /= nall; A[:, ~pb] /= n0
        M[k] = A
    M['nchain'] = 1 if per_chain else nall
    return M


def pooled_moments(files, below=np.inf, per_chain=False):
    """Moments of several libraries pooled (see --moments); bins centred at or below `below` from files[0] alone."""
    Ms = [dict(np.load(f, allow_pickle=True)) for f in files]
    for X in Ms[1:]:
        assert all(np.allclose(X[k], Ms[0][k]) for k in ('zcls', 'ct', 'cb', 'db')), 'moments not compatible'
    names = [k for k in Ms[0]['names'] if k not in CASE_NAMES and all(k in X['names'] for X in Ms)]
    keys = ['S0', 'SM'] + [f'{p}_{k}' for k in names for p in ('SQ', 'SQ2', 'SR')]
    M = pool_dicts(Ms, keys, below, per_chain)
    for k in [k for k in M if k.startswith(('SQ_', 'SQ2_', 'SR_')) and k not in keys]:
        del M[k]
    M['names'] = np.array(names); M['lib'] = ' + '.join(str(X['lib']) for X in Ms)
    print(f'kernel from {len(Ms)} libraries pooled ({sum(int(X["nchain"]) for X in Ms)} chains) in the gate bins below '
          f'{below:g} um: ' + ', '.join(files), flush=True)
    return M


def phi(z, K=KMAX):
    z = np.asarray(z, float); u = 2 * z / DFIT - 1; inside = (z > 0) & (z < DFIT)
    return np.stack([np.where(inside, (1 - u * u) * u ** k, 0.0) for k in range(K)], -1)


def truth(name):
    """The profile that made the data, and its skewness in the family's sense (nan outside the family)."""
    if name == 'true':
        return (lambda z: vprof(z, D, VMAX, 0.0)), 0.0
    if name == 'skew':
        return (lambda z: vprof(z, D, VMAX, 0.8)), 0.8
    return KC.xprofile(name, VMAX), np.nan


def derived(a, cov):
    """v_max (envelope theorem: d v_max / d a = phi(z_peak)), v_mean, s = -a1 / a0, with formal sigma; z_peak."""
    K = len(a); a4 = np.zeros(KMAX); a4[:K] = a; C4 = np.zeros((KMAX, KMAX)); C4[:K, :K] = cov
    P = phi(ZZ); v = P @ a4; i = int(np.argmax(v))
    gr = {'v_max': P[i], 'v_mean': WZ @ P, 's': np.array([a4[1] / a4[0] ** 2, -1 / a4[0], 0, 0])}
    val = {'v_max': v[i], 'v_mean': WZ @ v, 's': -a4[1] / a4[0]}
    return {k: (val[k], math.sqrt(max(gr[k] @ C4 @ gr[k], 0.0))) for k in gr} | {'z_peak': (ZZ[i], np.nan)}


def derived_true(vfun, s_true):
    v = vfun(ZZ); i = int(np.argmax(v))
    return {'v_max': (v[i], 0.0), 'v_mean': (WZ @ v, 0.0), 's': (s_true, 0.0), 'z_peak': (ZZ[i], np.nan)}


class ParamFit(Fit):
    """invert_model_c.Fit with v = B T a (T: least-squares spline coefficients of the family's K basis profiles), no
    smoothing penalty; Jacobian columns by full evaluations (every parameter touches every depth)."""

    def __init__(self, M, gd, sig, K):
        super().__init__(M, gd, sig)
        P = phi(M.zl, K)
        self.K = K; self.T = np.linalg.lstsq(self.Bl, P, rcond=None)[0]
        self.proj_err = np.abs(self.Bl @ self.T - P).max(axis=0) / np.abs(P).max(axis=0)
        self.R = np.zeros((0, K))
        self.direct = DFIT != D                     # kernel in the family basis itself (build): no spline projection
        if self.direct:
            self.Pl, self.Pp = P, phi(M.Zp, K); self.proj_err = np.zeros(K)

    def vel(self, a):
        if self.direct:
            return self.Pl @ np.asarray(a, float), self.Pp @ np.asarray(a, float)
        c = self.T @ np.asarray(a, float)
        return self.Bl @ c, self.Bp @ c

    def g(self, a, base=None, col=None):
        return Fit.g(self, a)

    def jac(self, a):
        gm, _ = self.g(a); r0 = self.resid_from_g(gm, a); cols = []
        for i in range(self.K):
            ap = np.array(a, float); ap[i] += self.h
            cols.append((self.resid_from_g(self.g(ap)[0], ap) - r0) / self.h)
        return np.array(cols).T

    def cov(self, J, chi2n=1.0):
        return np.linalg.inv(J.T @ J) * max(chi2n, 1.0)

    def sigma_v_a(self, cov):
        BT = self.Pl if self.direct else self.Bl @ self.T
        return np.sqrt(np.einsum('ij,jk,ik->i', BT, cov, BT))


_LIB = {}


def kappa_of(vfun, bins, sm):
    """kappa(Z_g) of the Pade closure from the library's moments at the profile vfun (smoothed as the fits)."""
    if not _LIB:
        S = KC.setup(); P = KC.load_lib(argparse.Namespace(lib=KC.LIB, half=-1)); _LIB.update(S=S, P=P)
    S0, SQ, SR = KC.scalar_moments(_LIB['P'], _LIB['S'], {'est': vfun})
    _, mk, rk, _, _ = KA.class_moments({'S0': S0, 'SQ_est': SQ['est'], 'SR_est': SR['est']}, bins, 'est', sm)
    return 4 * (rk - mk ** 2 / 8) / mk ** 2


def build(data, kappa_from, noisy=False):
    M, Zp, taus, gdm, sig, bins = KA.load_all()
    if MOMENTS:
        M = pooled_moments(MOMENTS, POOL_BELOW)
    sm = smooth_matrix(Zp, 1000.0, 200.0)
    prof = data.split('_', 1)[1]; vfun, s_true = truth(prof)
    if kappa_from == 'own' and prof not in ('true', 'skew'):
        kname = prof; kappa = kappa_of(vfun, bins, sm)
    else:
        kname = prof if kappa_from == 'own' else ('true' if prof == 'skew' else 'mcfit')
        _, mk, rk, _, _ = KA.class_moments(M, bins, kname, sm)
        kappa = 4 * (rk - mk ** 2 / 8) / mk ** 2
    Kc, fc = KA.kernel_arrays(M, bins, Zp, sm)
    Delta = np.load(SKEWFIT if prof == 'skew' else KA.MCFIT, allow_pickle=True)['Delta']
    if prof == 'skew':
        Zs, taus_s, gdm, sig, meta = load_data(SKEWDATA, 3000, 50.0)
        assert np.allclose(Zs, Zp) and np.allclose(taus_s, taus) and abs(meta['skew'] - 0.8) < 1e-9
    elif data.startswith('mc') and prof != 'true':          # MC runs of the out-of-family profiles (run_mc_xprof.bat)
        fn = XDATA[CASE][prof]
        Zs, taus_s, gdm, sig, meta = load_data(fn, 3000, 50.0)
        assert np.allclose(Zs, Zp) and np.allclose(taus_s, taus) and str(np.load(fn)['profile']) == prof
        assert meta['bottom'] == ('static' if CASE == 'static' else 'matched')
    if data.startswith('ex'):
        H = smooth_wide(KA.exact_H(prof, bins), sm); W0 = H[:, 0]
    else:
        T = np.load(KA.CTRUE); ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp])
        W0 = np.real(T['G'][ix, 0] - T['G1'][ix, 0])                      # wide level at tau = 0 (v-independent)
    KM = KMs = KA.KernelModel(Zp, taus, Kc, fc, W0, Delta, 'pade', kappa)
    if DFIT != D:
        # the 2 mm spline space cannot hold the kink at D_fit: kernel in the family basis itself (kernel_closure
        # --basis-dfit), coefficients a = pinv(phi(zl)) v; KMs (spline kernel) only for the chi2 of the true profile
        F = dict(np.load(f'{KA.OUT}_fam_d{int(DFIT)}_moments.npz'))
        assert abs(float(F['dfit']) - DFIT) < 1e-9 and np.allclose(F['S0'], M['S0'])
        Kf, ff = KA.kernel_arrays(F, bins, Zp, sm)
        KM = KA.KernelModel(Zp, taus, Kf, ff, W0, Delta, 'pade', kappa)
        KM.Bpinv = np.linalg.pinv(phi(KM.zl, KMAX))
    if data.startswith('ex'):
        Gd = KM.g1_ehf(vfun(KM.zl), vfun(Zp)) + Delta + H                   # exact data: same n = 1, exact wide part
        gd = np.abs(Gd) / np.abs(Gd[:, :1])
        if noisy:
            gd = gd + np.random.default_rng(1).standard_normal(gd.shape) * sig[:, None]; gd[:, 0] = 1.0
    else:
        gd = gdm
    return dict(KM=KM, KMs=KMs, Zp=Zp, taus=taus, gd=gd, sig=sig, prof=prof, vfun=vfun, s_true=s_true, kappa=kappa,
                kname=kname, bins=bins, sm=sm)


def fisher(a):
    L = ['# Formal precision of the parametric profiles (kernel_param.py --fisher)\n',
         'Kernel model (Pade, kappa of the true profile, smoothed as the fits) at the true profile; MC data noise sigma per '
         'gate (of the matching MC run), lags 1-26, no penalty, chi2/n = 1. sigma in % of v_max (5 mm/s) except s '
         '(dimensionless); sigma_v: largest formal 1-sigma of v(z) in the band, % of v_max.\n']
    for data in ('ex_true', 'ex_skew'):
        B = build(data, 'own'); KM, Zp = B['KM'], B['Zp']
        u = np.linspace(-1, 1, 200001); s = B['s_true']
        at = VMAX / float(((1 - u * u) * (1 - s * u)).max()) * np.array([1.0, -s, 0.0, 0.0])
        F4 = ParamFit(KM, B['gd'], B['sig'], KMAX); t0 = time.time()
        J4 = F4.jac(at)                                                   # all gates; rows: gate-major, lags 1-26
        nl = len(B['taus']) - 1
        L += [f'\n## {"Poiseuille" if B["prof"] == "true" else "skew 0.8"} (Jacobian in {time.time() - t0:.0f} s; '
              f'relative projection error of the basis profiles on the splines: '
              + ' '.join(f'{x:.1e}' for x in F4.proj_err) + ')\n',
              '| gates to | K | sigma a0..a(K-1) | v_mean | v_max | s | sigma_v 0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm |',
              '|---|---|---|---|---|---|---|']
        for zfit in (2000.0, 3000.0):
            rows = np.repeat(Zp <= zfit, nl)
            for K in range(1 if B['prof'] == 'true' else 2, KMAX + 1):
                J = J4[rows][:, :K]; cov = np.linalg.inv(J.T @ J)
                FK = ParamFit(KM, B['gd'], B['sig'], K); sv = FK.sigma_v_a(cov)
                dv = derived(at[:K], cov)
                bands = [100 * sv[(KM.zl >= lo) & (KM.zl < lo + 500)].max() / VMAX for lo in (0, 500, 1000, 1500)]
                L.append(f'| {zfit / 1000:g} mm | {K} | ' + ' '.join(f'{100 * math.sqrt(cov[k, k]) / VMAX:.2f}' for k in range(K))
                         + f' | {100 * dv["v_mean"][1] / VMAX:.2f} | {100 * dv["v_max"][1] / VMAX:.2f} | '
                         + (f'{dv["s"][1]:.4f}' if K > 1 else '-') + ' | ' + ' / '.join(f'{x:.2f}' for x in bands) + ' |')
        np.savez(f'{OUTD}/fisher_{data}.npz', J4=J4, Zp=Zp, taus=B['taus'], sig=B['sig'], at=at)
    open(f'{OUTD}/fisher_param.md', 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L), flush=True)


def fit(a):
    B = build(a.data, a.kappa, a.noisy); KM, Zp, gd, sig = B['KM'], B['Zp'], B['gd'], B['sig']
    log = lambda s: print(s, flush=True)
    kz = lambda k: ' '.join(f'{KA.at(Zp, k, z):+.3f}' for z in KA.ZS)
    sel = Zp <= a.zfit + 1e-6
    vt = B['vfun'](KM.zl)
    Fs = Fit(B['KMs'], gd, sig); ct = np.linalg.lstsq(Fs.Bl, vt, rcond=None)[0]   # the truth through the spline basis
    gt, _ = Fs.g(ct); c2t = float((((gt - gd)[sel, 1:] / sig[sel, None]) ** 2).sum())
    log(f'{a.data}, kappa from {B["kname"]}{", noisy" if a.noisy else ""}, gates to {a.zfit / 1000:g} mm, walls assumed '
        f'at 0 and {DFIT / 1000:g} mm, {a.outer} outer iterations of kappa per K; kappa at '
        + ', '.join(f'{z / 1000:g}' for z in KA.ZS) + ' mm: ' + kz(B['kappa']))
    log(f'    projection on the splines: family basis {" ".join(f"{x:.1e}" for x in ParamFit(KM, gd, sig, KMAX).proj_err)}, '
        f'true profile {np.abs(Fs.Bl @ ct - vt).max() / VMAX:.1e} of v_max (max)')
    E = np.load(SKEWSTART if B['prof'] == 'skew' else KA.START, allow_pickle=True)
    m = (E['zc'] > 0) & (E['zc'] <= 1000.0)
    aprev = np.linalg.lstsq(phi(E['zc'][m], 1), E['v_est'][m], rcond=None)[0]
    tag = (f'{a.case}_' if a.case else '') + f'{a.data}_{a.kappa}' + ('_noisy' if a.noisy else '') + f'_z{int(a.zfit)}' \
        + (f'_d{int(DFIT)}' if DFIT != D else '') + (f'_o{a.outer}' if a.outer else '') + (f'_{a.mtag}' if a.mtag else '')
    dvt = derived_true(B['vfun'], B['s_true'])
    n = gd[sel, 1:].size
    for K in range(1, KMAX + 1):
        F = ParamFit(KM, gd, sig, K); F.sel = sel
        c = np.zeros(K); c[:len(aprev)] = aprev
        t0 = time.time(); KM.nev = 0; khist = []
        for it in range(a.outer + 1):
            lines = []
            c, f = F.lm(c, maxit=40, log=lines.append)
            vl, _ = F.vel(c); be = band_errors(KM.zl, vl, vt, VMAX, 3000.0)
            if a.outer:
                log(f'    K = {K}, outer {it}: chi2/n {f / n:.3f}, error ' + ' / '.join(f'{b[0]:+.1f}' for b in be)
                    + f', a = {" ".join(f"{x:.0f}" for x in c)}, {len(lines)} LM iterations')
            if it < a.outer:
                t1 = time.time(); kn = kappa_of(KC._layers(KM.zl, vl), B['bins'], B['sm'])
                dk = float(np.max(np.abs(kn - KM.kappa)[sel]))
                log(f'      kappa at the estimate ({time.time() - t1:.0f} s; max change {dk:.3f}): {kz(kn)}')
                KM.kappa = kn; khist.append(kn)
        J = F.jac(c); cov = F.cov(J, f / n); sv = F.sigma_v_a(cov)
        vl, _ = F.vel(c); dv = derived(c, cov); be = band_errors(KM.zl, vl, vt, VMAX, 3000.0)
        log(f'K = {K}: chi2/n {f / n:.3f} (true profile {c2t / n:.3f}); a = ' + ' '.join(f'{x:.0f}' for x in c)
            + f' um/s; v_mean {dv["v_mean"][0]:.0f} +- {dv["v_mean"][1]:.0f} (true {dvt["v_mean"][0]:.0f}), v_max {dv["v_max"][0]:.0f}'
            f' +- {dv["v_max"][1]:.0f} (true {dvt["v_max"][0]:.0f}), s {dv["s"][0]:+.3f} +- {dv["s"][1]:.3f} (true {dvt["s"][0]:+.3f}), '
            f'peak at {dv["z_peak"][0]:.0f} um (true {dvt["z_peak"][0]:.0f}); {time.time() - t0:.0f} s, {KM.nev} evaluations')
        log('    error % of v_max median (rms) 0-0.5/0.5-1/1-1.5/1.5-2 mm: ' + ', '.join(f'{b[0]:+.1f} ({b[1]:.1f})' for b in be)
            + '; at ' + ', '.join(f'{z / 1000:g}' for z in ZS) + ' mm: '
            + ' '.join(f'{np.interp(z, KM.zl, 100 * (vl - vt) / VMAX):+.1f}' for z in ZS)
            + '; formal sigma_v max per band: ' + ' / '.join(f'{100 * sv[(KM.zl >= lo) & (KM.zl < lo + 500)].max() / VMAX:.1f}' for lo in (0, 500, 1000, 1500)))
        gm, _ = F.g(c)
        np.savez(f'{OUTD}/fitp_{tag}_K{K}.npz', a=c, cov=cov, chi2=f, chi2_true=c2t, n=n, zc=KM.zl, v_est=vl, v_true=vt,
                 sigma_v=sv, bands=np.array(be), g_data=gd, g_fit=gm, sig=sig, Z=Zp, taus=B['taus'],
                 kappa=KM.kappa, kappa0=B['kappa'], kappa_hist=np.array(khist), kname=B['kname'], data=a.data, zfit=a.zfit,
                 dfit=DFIT, outer=a.outer, proj_err=F.proj_err,
                 derived=np.array([[dv[k][0], dv[k][1], dvt[k][0]] for k in ('v_mean', 'v_max', 's', 'z_peak')]))
        aprev = c



if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--data', default='', choices=('', 'mc_true', 'mc_skew', 'mc_skewexp', 'mc_blunt3')
                   + tuple(f'ex_{k}' for k in PROFILES))
    p.add_argument('--kappa', default='ref', choices=('own', 'ref'))
    p.add_argument('--zfit', type=float, default=3000.0)
    p.add_argument('--dfit', type=float, default=D, help='assumed far-wall depth of the family (um)')
    p.add_argument('--outer', type=int, default=0, help='outer iterations of kappa at the estimate, per K')
    p.add_argument('--noisy', action='store_true')
    p.add_argument('--fisher', action='store_true')
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--case', default='', choices=('', 'static'),
                   help='other backdrop (kernel_closure.CASES): static = blood at rest below the channel, its MC data, '
                        'library, model-C fit and EHF start; mc_true only (-> fitp_static_mc_true_...)')
    p.add_argument('--moments', default='', help='comma-separated moments files to pool (kernel_closure.py --moments)')
    p.add_argument('--pool-below', type=float, default=np.inf, help='pool only the gate bins centred below this depth (um)')
    p.add_argument('--mtag', default='', help='label added to the output name')
    a = p.parse_args()
    if a.moments:
        MOMENTS = a.moments.split(','); POOL_BELOW = a.pool_below
        assert a.kappa == 'own' and a.outer == 0 and a.dfit == D and not a.fisher, '--moments: --kappa own, no --outer / --dfit'
    if a.case:
        assert a.data in ('mc_true', 'mc_skewexp', 'mc_blunt3') and a.dfit == D, '--case: MC data, walls at 0 and 2 mm'
        KC.use_case(a.case); KA.use_case(a.case); CASE = a.case
    DFIT = a.dfit
    from concurrent.futures import ThreadPoolExecutor
    IMC.POOL = ThreadPoolExecutor(a.threads)
    os.makedirs(OUTD, exist_ok=True)
    if a.fisher:
        fisher(a)
    if a.data:
        fit(a)
