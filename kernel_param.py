"""Parametric flow profiles with the Doppler-variance kernel model of model C (CPU; Claude, 2 Dec 2026; asked by Gijs).

Family (walls known at z = 0 and z = D = 2 mm), u = 2 z / D - 1:
    v(z) = (1 - u^2) (a0 + a1 u + a2 u^2 + a3 u^3),  nested in K = 1..4 parameters:
  K = 1  Poiseuille, a0 = v_max
  K = 2  + skew: the family of the MC's skewed profile, (1 - u^2)(1 - s u) up to scale, s = -a1 / a0 (s = 0: parabola;
         s > 0: maximum towards the probe)
  K = 3  + bluntness a2 (a2 = a0 gives 1 - u^4, flat-topped; a2 < 0 more peaked)
  K = 4  + a3 (second antisymmetric term: peak position and wall-shear asymmetry no longer tied together)
Derived: v_mean = (1/D) int v dz = 2/3 a0 + 2/15 a2 (flow per unit width / D), v_max, s, each with its formal sigma.
The model sees the profile through the fits' B-spline space (12 coefficients, kernel_analyse.KernelModel): K <= 2 is
exactly in it (cubic), K = 3, 4 by least squares (relative projection error printed).

Forward model as kernel_analyse.py --fit: n = 1 by the EHF plus a fixed Delta (path-delay correction of the model-C
fit of the same MC data), wide part W0 exp(-y / (1 + kappa y)), y = tau^2 c^T K(Z_g) c / 2 (Pade closure), kernel,
kappa and exact-model data smoothed over gates as the fits (w1 = 200 um from 1 mm).

--data   ex_true / ex_skew : exact-model data, the library's exact evaluation (b_c series, kernel_closure --bfix) at
                             the true profile / the skewed profile (skew 0.8), noise-free (--noisy: MC-level noise, seed 1)
         mc_true / mc_skew : the gated MC data (results_mcG12 Poiseuille / results_mcG12_cases skew 0.8)
--kappa  own : kappa(Z_g) from the moments of the profile that made the data (a converged outer iteration)
         ref : from another profile, as a first pass would: the estimate of the smoothed model-C fit of the MC data
               (mcfit) for the Poiseuille data, the Poiseuille for the skewed data
--fisher : formal sigma of the parameters and of v(z) at the true profiles (Poiseuille and skew 0.8), gates to 2 and
           3 mm, K = 1..4, MC data noise, kernel model -> results_kernel/param/fisher_param.md
Fits run K = 1..4 in turn, each started from the previous solution (K = 1 from the EHF fit of the same data, projected
over 0-1 mm). -> results_kernel/param/fitp_<data>_<kappa>[_noisy]_z<zfit>_K<K>.npz
Usage: python kernel_param.py --data ex_true --kappa ref [--zfit 3000] [--noisy] [--threads 4] | --fisher
"""
import os, sys, math, time, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
import invert_model_c as IMC
from invert_model_c import load_data, smooth_matrix, smooth_wide, Fit, band_errors
import kernel_analyse as KA

D, VMAX, KMAX = 2000.0, 5000.0, 4
OUTD = 'results_kernel/param'
SKEWDATA = 'results_mcG12_cases/mcC_GX_blood_skew0.8_zg6000_cap15.npz'
SKEWFIT = 'results_modelC/fits/invc_blood_skew0.8_zg6000_cap15_C_th20_z3000_n26.npz'
SKEWSTART = 'results_modelC/fits/invc_blood_skew0.8_zg6000_cap15_ehf_z2000.npz'
ZZ = np.linspace(0.0, D, 4001)
ZS = [250, 500, 750, 1000, 1250, 1500, 1750, 1900]


def phi(z, K=KMAX):
    z = np.asarray(z, float); u = 2 * z / D - 1; inside = (z > 0) & (z < D)
    return np.stack([np.where(inside, (1 - u * u) * u ** k, 0.0) for k in range(K)], -1)


def a_true(skew):
    u = np.linspace(-1, 1, 200001)
    nrm = 1.0 if skew == 0 else float(((1 - u * u) * (1 - skew * u)).max())
    return VMAX / nrm * np.array([1.0, -skew, 0.0, 0.0])


def derived(a, cov):
    """v_max, v_mean, s with formal sigma (v_max by the envelope theorem: d v_max / d a = phi(z_peak))."""
    K = len(a); a4 = np.zeros(KMAX); a4[:K] = a; C4 = np.zeros((KMAX, KMAX)); C4[:K, :K] = cov
    P = phi(ZZ); v = P @ a4; i = int(np.argmax(v))
    gr = {'v_max': P[i], 'v_mean': np.array([2 / 3, 0, 2 / 15, 0]), 's': np.array([a4[1] / a4[0] ** 2, -1 / a4[0], 0, 0])}
    val = {'v_max': v[i], 'v_mean': 2 / 3 * a4[0] + 2 / 15 * a4[2], 's': -a4[1] / a4[0]}
    return {k: (val[k], math.sqrt(max(gr[k] @ C4 @ gr[k], 0.0))) for k in gr} | {'z_peak': (ZZ[i], np.nan)}


class ParamFit(Fit):
    """invert_model_c.Fit with v = B T a (T: least-squares spline coefficients of the family's K basis profiles), no
    smoothing penalty; Jacobian columns by full evaluations (every parameter touches every depth)."""

    def __init__(self, M, gd, sig, K):
        super().__init__(M, gd, sig)
        P = phi(M.zl, K)
        self.K = K; self.T = np.linalg.lstsq(self.Bl, P, rcond=None)[0]
        self.proj_err = np.abs(self.Bl @ self.T - P).max(axis=0) / np.abs(P).max(axis=0)
        self.R = np.zeros((0, K))

    def vel(self, a):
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
        BT = self.Bl @ self.T
        return np.sqrt(np.einsum('ij,jk,ik->i', BT, cov, BT))


def build(data, kappa_from, noisy=False):
    M, Zp, taus, gdm, sig, bins = KA.load_all()
    sm = smooth_matrix(Zp, 1000.0, 200.0)
    prof = 'skew' if data.endswith('skew') else 'true'; skew = 0.8 if prof == 'skew' else 0.0
    kname = prof if kappa_from == 'own' else ('mcfit' if prof == 'true' else 'true')
    _, mk, rk, _, _ = KA.class_moments(M, bins, kname, sm)
    kappa = 4 * (rk - mk ** 2 / 8) / mk ** 2
    Kc, fc = KA.kernel_arrays(M, bins, Zp, sm)
    Delta = np.load(KA.MCFIT if prof == 'true' else SKEWFIT, allow_pickle=True)['Delta']
    if prof == 'skew':
        Zs, taus_s, gdm, sig, meta = load_data(SKEWDATA, 3000, 50.0)
        assert np.allclose(Zs, Zp) and np.allclose(taus_s, taus) and abs(meta['skew'] - 0.8) < 1e-9
    if data.startswith('ex'):
        H = smooth_wide(KA.exact_H(prof, bins), sm); W0 = H[:, 0]
    else:
        T = np.load(KA.CTRUE); ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp])
        W0 = np.real(T['G'][ix, 0] - T['G1'][ix, 0])                      # wide level at tau = 0 (v-independent)
    KM = KA.KernelModel(Zp, taus, Kc, fc, W0, Delta, 'pade', kappa)
    at = a_true(skew)
    Ft = ParamFit(KM, gdm, sig, KMAX)
    if data.startswith('ex'):
        vl, vp = Ft.vel(at)
        Gd = KM.g1_ehf(vl, vp) + Delta + H                                 # exact data: same n = 1, exact wide part
        gd = np.abs(Gd) / np.abs(Gd[:, :1])
        if noisy:
            gd = gd + np.random.default_rng(1).standard_normal(gd.shape) * sig[:, None]; gd[:, 0] = 1.0
    else:
        gd = gdm
    return dict(KM=KM, Zp=Zp, taus=taus, gd=gd, sig=sig, at=at, prof=prof, skew=skew, kappa=kappa, kname=kname)


def fisher(a):
    L = ['# Formal precision of the parametric profiles (kernel_param.py --fisher)\n',
         'Kernel model (Pade, kappa of the true profile, smoothed as the fits) at the true profile; MC data noise sigma per '
         'gate (of the matching MC run), lags 1-26, no penalty, chi2/n = 1. sigma in % of v_max (5 mm/s) except s '
         '(dimensionless); sigma_v: largest formal 1-sigma of v(z) in the band, % of v_max.\n']
    for data in ('ex_true', 'ex_skew'):
        B = build(data, 'own'); KM, Zp = B['KM'], B['Zp']
        F4 = ParamFit(KM, B['gd'], B['sig'], KMAX); t0 = time.time()
        J4 = F4.jac(B['at'])                                              # all gates; rows: gate-major, lags 1-26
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
                dv = derived(B['at'][:K], cov)
                bands = [100 * sv[(KM.zl >= lo) & (KM.zl < lo + 500)].max() / VMAX for lo in (0, 500, 1000, 1500)]
                L.append(f'| {zfit / 1000:g} mm | {K} | ' + ' '.join(f'{100 * math.sqrt(cov[k, k]) / VMAX:.2f}' for k in range(K))
                         + f' | {100 * dv["v_mean"][1] / VMAX:.2f} | {100 * dv["v_max"][1] / VMAX:.2f} | '
                         + (f'{dv["s"][1]:.4f}' if K > 1 else '-') + ' | ' + ' / '.join(f'{x:.2f}' for x in bands) + ' |')
        np.savez(f'{OUTD}/fisher_{data}.npz', J4=J4, Zp=Zp, taus=B['taus'], sig=B['sig'], at=B['at'])
    open(f'{OUTD}/fisher_param.md', 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L), flush=True)


def fit(a):
    B = build(a.data, a.kappa, a.noisy); KM, Zp, gd, sig, at = B['KM'], B['Zp'], B['gd'], B['sig'], B['at']
    log = lambda s: print(s, flush=True)
    log(f'{a.data}, kappa from {B["kname"]}{", noisy" if a.noisy else ""}, gates to {a.zfit / 1000:g} mm; kappa at '
        + ', '.join(f'{z / 1000:g}' for z in KA.ZS) + ' mm: ' + ' '.join(f'{KA.at(Zp, B["kappa"], z):+.3f}' for z in KA.ZS))
    E = np.load(KA.START if B['prof'] == 'true' else SKEWSTART, allow_pickle=True)
    m = (E['zc'] > 0) & (E['zc'] <= 1000.0)
    a0 = np.linalg.lstsq(phi(E['zc'][m], 1), E['v_est'][m], rcond=None)[0]
    sel = Zp <= a.zfit + 1e-6
    Ft = ParamFit(KM, gd, sig, KMAX); Ft.sel = sel
    gt, _ = Ft.g(at); c2t = float(Ft.resid_from_g(gt, at) @ Ft.resid_from_g(gt, at))
    vt = (Ft.Bl @ Ft.T) @ at
    tag = f'{a.data}_{a.kappa}' + ('_noisy' if a.noisy else '') + f'_z{int(a.zfit)}'
    aprev = a0
    for K in range(1, KMAX + 1):
        F = ParamFit(KM, gd, sig, K); F.sel = sel
        c0 = np.zeros(K); c0[:len(aprev)] = aprev
        t0 = time.time(); KM.nev = 0; lines = []
        c, f = F.lm(c0, maxit=40, log=lines.append)
        n = gd[sel, 1:].size
        J = F.jac(c); cov = F.cov(J, f / n); sv = F.sigma_v_a(cov)
        vl, _ = F.vel(c); dv = derived(c, cov); be = band_errors(KM.zl, vl, vt, VMAX, 3000.0)
        dvt = derived(at, np.zeros((KMAX, KMAX)))
        log(f'K = {K}: chi2/n {f / n:.3f} (true profile {c2t / n:.3f}); a = ' + ' '.join(f'{x:.0f}' for x in c)
            + f' um/s; v_mean {dv["v_mean"][0]:.0f} +- {dv["v_mean"][1]:.0f} (true {dvt["v_mean"][0]:.0f}), v_max {dv["v_max"][0]:.0f}'
            f' +- {dv["v_max"][1]:.0f} (true {dvt["v_max"][0]:.0f}), s {dv["s"][0]:+.3f} +- {dv["s"][1]:.3f} (true {dvt["s"][0]:+.3f}), '
            f'peak at {dv["z_peak"][0]:.0f} um (true {dvt["z_peak"][0]:.0f}); {time.time() - t0:.0f} s, {KM.nev} evaluations, {len(lines)} LM iterations')
        log('    error % of v_max median (rms) 0-0.5/0.5-1/1-1.5/1.5-2 mm: ' + ', '.join(f'{b[0]:+.1f} ({b[1]:.1f})' for b in be)
            + '; at ' + ', '.join(f'{z / 1000:g}' for z in ZS) + ' mm: '
            + ' '.join(f'{np.interp(z, KM.zl, 100 * (vl - vt) / VMAX):+.1f}' for z in ZS)
            + '; formal sigma_v max per band: ' + ' / '.join(f'{100 * sv[(KM.zl >= lo) & (KM.zl < lo + 500)].max() / VMAX:.1f}' for lo in (0, 500, 1000, 1500)))
        gm, _ = F.g(c)
        np.savez(f'{OUTD}/fitp_{tag}_K{K}.npz', a=c, cov=cov, chi2=f, chi2_true=c2t, n=n, zc=KM.zl, v_est=vl, v_true=vt,
                 sigma_v=sv, bands=np.array(be), g_data=gd, g_fit=gm, sig=sig, Z=Zp, taus=B['taus'], a_true=at,
                 kappa=B['kappa'], kname=B['kname'], data=a.data, zfit=a.zfit, proj_err=F.proj_err,
                 derived=np.array([[dv[k][0], dv[k][1], dvt[k][0]] for k in ('v_mean', 'v_max', 's', 'z_peak')]))
        aprev = c


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--data', default='', choices=('', 'ex_true', 'ex_skew', 'mc_true', 'mc_skew'))
    p.add_argument('--kappa', default='ref', choices=('own', 'ref'))
    p.add_argument('--zfit', type=float, default=3000.0)
    p.add_argument('--noisy', action='store_true')
    p.add_argument('--fisher', action='store_true')
    p.add_argument('--threads', type=int, default=4)
    a = p.parse_args()
    from concurrent.futures import ThreadPoolExecutor
    IMC.POOL = ThreadPoolExecutor(a.threads)
    os.makedirs(OUTD, exist_ok=True)
    if a.fisher:
        fisher(a)
    if a.data:
        fit(a)
