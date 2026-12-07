"""Precision of the flow profile from whole curves at the lags of a swept source, against the A-line period (CPU,
seconds; Claude, 7 Dec 2026). Fisher analysis with the whole-curve model of curve_model.py.

The curves depend on v tau only: a flow F times faster than the MC's v_max = 5 mm/s measured at the A-line rate f_A has
the curves of the MC at the lags n dtau, dtau = F / f_A (v_max / f_A = 5 mm/s dtau is the displacement of the fastest
blood per A-line: dtau = 67 us is 0.33 um, i.e. 0.5 m/s at 1.5 MHz or 33 mm/s at 100 kHz).
Noise of the measured |g| at each gate and lag: speckle only, sigma = (1 - g_m^2) / sqrt(2 Ns) with Ns independent
speckle realisations (large Ns; the lags are treated as independent, which is optimistic), g_m = g SNR / (1 + SNR);
SNR(Z) = snr0 G0(Z) / G0(first gate) with G0 the model's signal (--snr0 in dB; inf: no additive noise).
Points with g_m below --gmin are left out (bias of the modulus). The sigma of v scales with 1 / sqrt(Ns).

    python curve_fisher.py --profiles pois skewexp --dtau 1e-5 2.5e-5 5e-5 1e-4 2e-4 4e-4 8e-4 --Ns 1000 [--snr0 40]
-> results_cte/curve/fisher_<tag>.md"""
import os, sys, math, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
from cte_kernel import shear_coef, DCH
from invert_cte import Basis, VMAX, BANDS
from curve_model import CurveBlock, load_gates, make_shape

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--profiles', nargs='+', default=['pois']); ap.add_argument('--backdrop', default='matched')
    ap.add_argument('--shape', nargs='+', default=['mc:own'])
    ap.add_argument('--dtau', type=float, nargs='+', default=[1e-5, 2.5e-5, 5e-5, 1e-4, 2e-4, 4e-4, 8e-4])
    ap.add_argument('--nlag', type=int, nargs='+', default=[4, 16]); ap.add_argument('--Ns', type=float, default=1000.0)
    ap.add_argument('--snr0', type=float, nargs='+', default=[math.inf], help='SNR at the first gate (dB)')
    ap.add_argument('--gmin', type=float, default=0.1)
    ap.add_argument('--zmin', type=float, default=100.0); ap.add_argument('--zmax', type=float, nargs='+', default=[2300.0, 5500.0])
    ap.add_argument('--K', type=int, default=4); ap.add_argument('--dknot', type=float, default=200.0); ap.add_argument('--lam', type=float, default=1.0)
    ap.add_argument('--NS', type=int, default=48); ap.add_argument('--ND', type=int, default=32); ap.add_argument('--w', type=float, default=31.5)
    ap.add_argument('--NC', type=int, default=32); ap.add_argument('--out', default='results_cte'); ap.add_argument('--tag', default='mc')
    a = ap.parse_args(); od = f'{a.out}/curve'; bd = a.backdrop
    from run_cte_beam import vprime
    zf = np.linspace(0.0, DCH, 401); BS = [Basis('param', K=a.K), Basis('spline', dknot=a.dknot, lam=a.lam)]
    L = [f'# Precision of the flow profile from whole curves at the lags n dtau (curve_fisher.py, tag {a.tag})', '',
         f'Speckle noise with Ns = {a.Ns:g} realisations per gate and lag (sigma scales with 1 / sqrt(Ns)); points with g_m >= {a.gmin:g}; shape {" ".join(a.shape)}; backdrop {bd}.',
         f'Formal sigma of v, median per depth band, in % of v_max: parametric family K = {a.K} / spline of v\' (knots {a.dknot:g} um, penalty {a.lam:g}).',
         'g at lag 1: at the gates 100 / 300 / 1100 / 1900 um. v_max / f_A: displacement of the fastest blood per A-line.', '']
    for pr in a.profiles:
        for zmax in a.zmax:
            Z, K, G0, mz, parts = load_gates(a.out, a.NS, a.ND, a.w, bd, zmax); mz &= Z >= a.zmin - 1e-6
            st = shear_coef(lambda z: vprime(z, pr))[0]; sh, _ = make_shape(a.shape, pr, bd, Z, K, G0, parts, a.out, a.NC)
            for snr0 in a.snr0:
                snr = np.full(len(Z), math.inf) if math.isinf(snr0) else 10 ** (snr0 / 10) * G0 / G0[np.argmax(mz)]; att = snr / (1 + snr) if not math.isinf(snr0) else np.ones(len(Z))
                L += [f'## {pr}, gates {a.zmin:g}-{zmax:g} um, SNR at the first gate {snr0:g} dB' + ('' if math.isinf(snr0) else f' (SNR = 1 at {Z[np.argmin(abs(np.log(snr)))]:.0f} um)'), '',
                      '| dtau (us) | v_max / f_A (um) | lags | points | g at lag 1 | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 |', '|---|---|---|---|---|---|---|---|---|']
                for dt in a.dtau:
                    for nl in a.nlag:
                        t = dt * np.arange(1, nl + 1); blk = CurveBlock(Z, t, None, None, None, K, G0, sh); g, dg, _ = blk.model(st); gm = g * att[:, None]
                        mask = (gm >= a.gmin) & mz[:, None]; sig = (1 - gm ** 2) / math.sqrt(2 * a.Ns); row = []
                        for B in BS:
                            c = B.project(lambda z: np.interp(z, zf, np.cumsum(np.r_[0.0, 0.5 * (vprime(zf, pr)[1:] + vprime(zf, pr)[:-1]) * np.diff(zf)])))[0]
                            dq = 2 * ((K @ (B.P @ c)) @ B.P) / G0[:, None]
                            J = ((att[:, None] * dg * blk.t2 / sig)[:, :, None] * dq[:, None, :])[mask]; A = J.T @ J + B.R.T @ B.R
                            if mask.sum() < 1 or np.linalg.cond(A) > 1e14: row.append(None); continue
                            cov = np.linalg.inv(A); sv = np.sqrt(np.einsum('zi,ij,zj->z', B.phi(zf), cov, B.phi(zf)))
                            row.append([100 * float(np.median(sv[(zf > lo) & (zf < hi)])) / VMAX for lo, hi in BANDS])
                        g1 = ' / '.join(f'{g[int(np.argmin(abs(Z - z))), 0] * att[int(np.argmin(abs(Z - z)))]:.2f}' for z in (100, 300, 1100, 1900))
                        cells = [(('-' if row[0] is None else f'{row[0][i]:.2f}') + ' / ' + ('-' if row[1] is None else f'{row[1][i]:.2f}')) for i in range(4)]
                        L.append(f'| {1e6 * dt:g} | {5000 * dt:.3g} | {nl} | {int(mask.sum())} | {g1} | ' + ' | '.join(cells) + ' |')
                L.append('')
    open(f'{od}/fisher_{a.tag}.md', 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n'); print('\n'.join(L))
