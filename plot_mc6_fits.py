"""Model-C fits of the 12 mm gated MC run (blood, matched backdrop, gates to 6 mm; results_mcG12/mcC_GX_blood_zg6000_cap15)
(Claude, 2 Dec 2026; asked by Gijs). Fits with gates to 6 mm (2^22 library, unsmoothed and smoothed w1 = 200 um from
1 mm) and, for comparison, the smoothed fit with gates to 3 mm.
(a) v(z), true and retrieved; (b) v_est - v_true in % of v_max; (c) |g| of the data (points) and of the smoothed 6 mm
fit (lines) at six gates; (d) 1/e rate of the fit over that of the data per gate, and of model C at the true profile
(2^26-chain forward run with gates to 6 mm, smoothed as the fits); (e) chi2 per point against the data per gate (data
noise only, running mean over 5 gates); (f) |g| of model C at the true profile against the data at the same gates.
Usage: python plot_mc6_fits.py -> results_modelC/fits/invert_c_mc6.png / .md
"""
import os, sys
sys.path.insert(0, os.getcwd())
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from invert_model_c import smooth_matrix, smooth_wide
from ehf_core import rate

F = 'results_modelC/fits'
FITS = [('gates to 6 mm, unsmoothed', f'{F}/invc_blood_zg6000_cap15_C_th20_z6000_n26.npz', '#8c8c8c', '-'),
        ('gates to 6 mm, smoothed', f'{F}/invc_blood_zg6000_cap15_C_th20_z6000_n26w200.npz', '#f47230', '-'),
        ('gates to 3 mm, smoothed', f'{F}/invc_blood_zg6000_cap15_C_th20_z3000_n26w200.npz', '#0e3d7e', '--')]
GATES = [500, 1000, 2000, 3000, 4500, 6000]
GC = ['#1b64be', '#00b894', '#f47230', '#a05195', '#8c8c8c', '#191919']
GRID = '#666666'
fig, ax = plt.subplots(2, 3, figsize=(17, 9))
L = ['# Model-C fits of the 12 mm gated MC run (blood, matched, gates to 6 mm)\n',
     'Error v_est - v_true in % of v_max, median (rms) per band; chi2/n with the data noise only (true profile, separate '
     'forward run, in brackets).\n', '| fit | chi2/n (true) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm |', '|---|---|---|---|---|---|']
for name, fn, col, ls in FITS:
    R = np.load(fn, allow_pickle=True)
    zc, ve, vt = R['zc'], R['v_est'], R['v_true']; vm = float(R['vmax']); Z = R['Z']
    m = zc <= 2000
    ax[0, 0].plot(zc[m], ve[m] / 1000, color=col, ls=ls, lw=1.8, label=name)
    ax[0, 1].plot(zc[m], 100 * (ve[m] - vt[m]) / vm, color=col, ls=ls, lw=1.8, label=name)
    ax[1, 0].plot(Z / 1000, R['rate_fit'] / R['rate_data'], color=col, ls=ls, lw=1.3, label=f'fit, {name}')
    c2z = (((R['g_fit'][:, 1:] - R['g_data'][:, 1:]) / R['sig'][:, None]) ** 2).mean(axis=1)
    ax[1, 1].plot(Z / 1000, np.convolve(np.pad(c2z, 2, mode='edge'), np.ones(5) / 5, 'valid'), color=col, ls=ls, lw=1.3, label=name)
    c2 = float(R['chi2_data']) if 'chi2_data' in R.files else float(R['chi2'])
    c2t = float(R['chi2_true_data']) if 'chi2_true_data' in R.files else float(R['chi2_true'])
    n = int(R['n']); b = R['bands']
    L.append(f'| {name} | {c2 / n:.2f} ({c2t / n:.2f}) | ' + ' | '.join(f'{x[0]:+.1f} ({x[1]:.1f})' for x in b) + ' |')
ax[0, 0].plot(zc[m], vt[m] / 1000, color='#191919', lw=1.0, ls=':', label='true')
# (c) |g| data and smoothed 6 mm fit
R = np.load(FITS[1][1], allow_pickle=True); Z, taus = R['Z'], R['taus']
for z, c in zip(GATES, GC):
    i = int(np.argmin(np.abs(Z - z)))
    ax[0, 2].semilogx(taus[1:] * 1e3, R['g_data'][i, 1:], 'o', color=c, ms=3.5)
    ax[0, 2].semilogx(taus[1:] * 1e3, R['g_fit'][i, 1:], '-', color=c, lw=1.3, label=f'Z_g = {z / 1000:g} mm')
# model C at the true profile (2^26 chains, gates to 6 mm), smoothed as the fits
T = np.load('results_modelC/deep6_blood/modelC_blood_th20_n26.npz')
ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Z])
G1, Gw = T['G1'][ix], T['G'][ix] - T['G1'][ix]
G = G1 + smooth_wide(Gw, smooth_matrix(Z, 1000.0, 200.0)); gt = np.abs(G) / np.abs(G[:, :1])
ax[1, 0].plot(Z / 1000, rate(gt, taus) / R['rate_data'], color='#191919', lw=1.0, ls=':', label='model C at the true profile')
for z, c in zip(GATES, GC):
    i = int(np.argmin(np.abs(Z - z)))
    ax[1, 2].semilogx(taus[1:] * 1e3, R['g_data'][i, 1:], 'o', color=c, ms=3.5)
    ax[1, 2].semilogx(taus[1:] * 1e3, gt[i, 1:], '-', color=c, lw=1.3, label=f'Z_g = {z / 1000:g} mm')
L.append('\nRate of model C at the true profile over that of the data, per gate (smoothed as the fits): '
         + ', '.join(f'{z / 1000:g} mm {rate(gt, taus)[int(np.argmin(np.abs(Z - z)))] / R["rate_data"][int(np.argmin(np.abs(Z - z)))]:.3f}'
                     for z in (500, 1000, 1500, 2000, 3000, 4000, 5000, 6000)))
for a, t in ((ax[0, 0], '(a) flow profile'), (ax[0, 1], '(b) v_est - v_true'),
             (ax[0, 2], '(c) |g|: data (points), smoothed 6 mm fit (lines)'), (ax[1, 0], '(d) 1/e rate over that of the data'),
             (ax[1, 1], '(e) chi2 per point against the data'), (ax[1, 2], '(f) |g|: data (points), model C at the true profile (lines)')):
    a.set_title(t, loc='left', fontsize=10); a.grid(color='#e6e6e6', lw=0.6); a.spines[['top', 'right']].set_visible(False)
ax[0, 0].set_xlabel('depth z (um)'); ax[0, 0].set_ylabel('v (mm/s)'); ax[0, 0].legend(fontsize=8, frameon=False)
ax[0, 1].set_xlabel('depth z (um)'); ax[0, 1].set_ylabel('% of v_max'); ax[0, 1].axhline(0, color=GRID, lw=0.8)
ax[0, 1].legend(fontsize=8, frameon=False, loc='upper left')
for a in (ax[0, 2], ax[1, 2]):
    a.set_xlabel('lag tau (ms)'); a.set_ylabel('|g|'); a.set_ylim(-0.02, 1.02); a.legend(fontsize=8, frameon=False, loc='lower left')
ax[1, 0].set_xlabel('gate depth Z_g (mm)'); ax[1, 0].set_ylabel('rate ratio'); ax[1, 0].axhline(1, color=GRID, lw=0.8)
ax[1, 0].set_ylim(0.85, 1.15); ax[1, 0].legend(fontsize=8, frameon=False, loc='upper left')
ax[1, 1].set_xlabel('gate depth Z_g (mm)'); ax[1, 1].set_ylabel('chi2 per point (1 = data noise)'); ax[1, 1].set_yscale('log')
ax[1, 1].axhline(1, color=GRID, lw=0.8); ax[1, 1].legend(fontsize=8, frameon=False)
for a in (ax[1, 0], ax[1, 1]):
    a.axvline(2.0, color=GRID, lw=0.6, ls=':')
fig.tight_layout()
fig.savefig(f'{F}/invert_c_mc6.png', dpi=130)
open(f'{F}/invert_c_mc6.md', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
