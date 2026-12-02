"""Where the misfit of the parametric fits to profiles outside the family comes from (Claude, 2 Dec 2026; CPU).
For each test profile of kernel_param.py (exact-model data, gates to 3 mm):
(1) family error: the best least-squares approximation of the true profile over 0-2 mm by the family with N_a = 1..4
    (walls assumed at 0 and D_fit), as median (rms) error per band in % of v_max: what N_a parameters could reach with a
    perfect forward model;
(2) closure error: chi2/n of the true profile (through the 2 mm splines) with the kernel model, kappa of the reference
    profile (as in the fit logs) and kappa of the true profile itself (library moments at the truth): what the Pade
    closure costs at the truth when the profile is known.
Usage: python param_misspec_check.py [--threads 6] -> results_kernel/param/misspec_check.md / .npz
       python param_misspec_check.py --closure   (closure models against the exact evaluation, appended to the .md)
"""
import os, sys, argparse
sys.path.insert(0, os.getcwd())
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import invert_model_c as IMC
from invert_model_c import Fit, band_errors
import kernel_param as KP

CASES = [('skewexp', 2000.0), ('blunt3', 2000.0), ('tube18', 2000.0), ('true', 1800.0)]


def family_error(vfun, dfit, K):
    KP.DFIT = dfit
    z = KP.ZZ; P = KP.phi(z, K); vt = vfun(z)
    a = np.linalg.lstsq(P, vt, rcond=None)[0]
    KP.DFIT = KP.D
    return band_errors(z, P @ a, vt, KP.VMAX, 3000.0), float(np.abs(P @ a - vt).max() / KP.VMAX * 100)


def closure_xprof():
    """kernel_analyse --closure for the out-of-family profiles: 1/e rate of |g| of the wide part, closure / exact, and
    chi2 per band (MC noise sigma), smoothed over gates as the fits; moments from kernel_closure.scalar_moments."""
    import argparse as AP
    import kernel_analyse as KA, kernel_closure as KC
    from invert_model_c import smooth_matrix, smooth_wide
    M, Zp, taus, gd, sig, bins = KA.load_all(); S = smooth_matrix(Zp, 1000.0, 200.0)
    St = KC.setup(); P = KC.load_lib(AP.Namespace(lib=KC.LIB, half=-1))
    L = ['\n## Closure test for the out-of-family profiles (as kernel_analyse.py --closure, smoothed)\n',
         'Rate: 1/e rate of |g| of the wide part, closure / exact; chi2: per band of 10 gates x 26 lags, MC noise sigma '
         '(the Pade row of a profile in the family: SUMMARY_kernel.md).\n']
    for name in ('true',) + KC.XPROF:
        S0, SQ, SR = KC.scalar_moments(P, St, {name: KC.xprofile(name, KP.VMAX) if name != 'true' else KP.truth('true')[0]})
        Mx = {'S0': S0, 'SQ_' + name: SQ[name], 'SR_' + name: SR[name]}
        H = smooth_wide(KA.exact_H(name, bins), S); gx = np.abs(H) / np.abs(H[:, :1]); rx = KA.rate(gx, taus)
        cl = KA.closure_curves(*KA.class_moments(Mx, bins, name, S), taus)
        L += [f'\n### {name}\n', '| closure | ' + ' | '.join(f'{z / 1000:g}' for z in KA.ZS) + ' mm | chi2 per band '
              + ' / '.join(f'{lo / 1000:g}-{hi / 1000:g}' for lo, hi in KA.BANDS) + ' mm |',
              '|---|' + '---|' * len(KA.ZS) + '---|']
        for k, g in cl.items():
            rr = KA.rate(g, taus) / rx; c2 = (((g - gx)[:, 1:] / sig[:, None]) ** 2).sum(axis=1)
            L.append(f'| {k} | ' + ' | '.join(f'{KA.at(Zp, rr, z):.3f}' for z in KA.ZS) + ' | '
                     + ' / '.join(f'{c2[(Zp > lo) & (Zp <= hi)].sum():.0f}' for lo, hi in KA.BANDS) + ' |')
        print('\n'.join(L[-7:]), flush=True)
    open('results_kernel/param/misspec_check.md', 'a').write('\n'.join(L) + '\n')


def main():
    p = argparse.ArgumentParser(); p.add_argument('--threads', type=int, default=6)
    p.add_argument('--closure', action='store_true', help='only the closure test, appended to misspec_check.md')
    a = p.parse_args()
    IMC.POOL = ThreadPoolExecutor(a.threads)
    if a.closure:
        return closure_xprof()
    L = ['# Family error and closure error for the out-of-family tests (param_misspec_check.py)\n',
         'Family error: best least-squares approximation of the true profile over 0-2 mm by v = (1 - u^2)(a0 + ... + '
         'a_{N-1} u^{N-1}), walls at 0 and D_fit; median (rms) of v_fam - v_true per band 0-0.5/0.5-1/1-1.5/1.5-2 mm and '
         'the largest |error|, % of v_max. Closure error: chi2/n of the true profile (through the 2 mm splines) on its '
         'exact-model data, gates to 3 mm, lags 1-26, MC noise sigma, with kappa of the reference profile (mcfit, as '
         'the first pass of the fits) and with kappa of the true profile.\n',
         '| profile | D_fit | N_a | family error per band | max |', '|---|---|---|---|---|']
    for prof, dfit in CASES:
        vfun = KP.truth(prof)[0]
        for K in range(1, 5):
            be, mx = family_error(vfun, dfit, K)
            L.append(f'| {prof} | {dfit / 1000:g} mm | {K} | ' + ' / '.join(f'{b[0]:+.1f} ({b[1]:.1f})' for b in be)
                     + f' | {mx:.1f} |')
    print('\n'.join(L), flush=True)
    L += ['', '| profile | spline projection error of the truth (max, % of v_max) | chi2/n, kappa of mcfit | '
          'chi2/n, own kappa |', '|---|---|---|---|']
    out = {}
    for prof in ('true', 'skewexp', 'blunt3', 'tube18'):
        B = KP.build('ex_' + prof, 'ref'); KM, gd, sig, Zp = B['KMs'], B['gd'], B['sig'], B['Zp']
        sel = Zp <= 3000.0 + 1e-6; n = gd[sel, 1:].size
        vt = B['vfun'](KM.zl); F = Fit(KM, gd, sig); ct = np.linalg.lstsq(F.Bl, vt, rcond=None)[0]
        c2 = []
        for kap in (B['kappa'], KP.kappa_of(B['vfun'], B['bins'], B['sm'])):
            KM.kappa = kap; gt, _ = F.g(ct)
            c2.append(float((((gt - gd)[sel, 1:] / sig[sel, None]) ** 2).sum()) / n)
        L.append(f'| {prof} | {100 * np.abs(F.Bl @ ct - vt).max() / KP.VMAX:.2f} | {c2[0]:.3f} | {c2[1]:.3f} |')
        print(L[-1], flush=True)
        out[f'chi2_true_{prof}'] = np.array(c2)                         # [kappa of mcfit, own kappa], per n
    np.savez('results_kernel/param/misspec_check.npz', **out)
    open('results_kernel/param/misspec_check.md', 'w').write('\n'.join(L) + '\n')
    print('wrote results_kernel/param/misspec_check.md')


if __name__ == '__main__':
    main()
