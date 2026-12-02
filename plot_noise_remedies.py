"""Remedies for the chain noise of model C, compared on the same cases (Claude, 1 Dec 2026; asked by Gijs).

Variants (gates to 3 mm, theta_c 20, plain-EHF start, 3 outer iterations, 2^25 control-variate chains):
  2^22 as run             label _n26        (library 2^22, no smoothing, data-noise weights)
  2^24 library            label _n26L24p    (library 2^24 chains)
  2^22 smoothed           label _n26w200    (wide part smoothed over gates, w1 = 200 um; synthetic truth smoothed too)
  2^22 model-noise weights label _n26mn     (residuals weighted by data + control-variate chain noise)
  2^24 smoothed           label _n26w200L24 (both)
Cases: the exact-model test (synthetic data) and the MC data, blood, matched backdrop. Per case: (a) v_est - v_true in %
of v_max, (b) rate ratio fit / data per gate (1/e rate of |g|), (c) chi2 per point of the fit against the data per gate
with the data noise only (running mean over 5 gates). The fitted signal G(Z, 0) is not compared per variant: at tau = 0
there is no decorrelation, so it does not depend on v, and all variants share the same control-variate chains; its
ratio to the data is given once in the table (absolute scale, as compare_legdiff.py). Missing fits are skipped.
Writes <out>.png and <out>.md.
Usage: python plot_noise_remedies.py [--out results_modelC/fits/noise_remedies]
"""
import os, math, argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ehf_core import NIDX, LAM0
from model_b import p_per_sr
from run_model_c import _medium

INK, GRID = '#191919', '#666666'
F = 'results_modelC/fits'
VARIANTS = [('2^22 as run', '_n26', '#8c8c8c', '-'), ('2^24 library', '_n26L24p', '#1b64be', '-'),
            ('2^22 smoothed', '_n26w200', '#f47230', '-'), ('2^22 model-noise weights', '_n26mn', '#00b894', '-'),
            ('2^24 smoothed', '_n26w200L24', '#0e3d7e', '--')]
CASES = [('exact-model test (synthetic data)', lambda lab: f'{F}/invc_blood_synthC20s3{"w200" if "w200" in lab else ""}'
          f'_zg6000_cap15_C_th20_z3000{lab}.npz'),
         ('MC data', lambda lab: f'{F}/invc_blood_zg6000_cap15_C_th20_z3000{lab}.npz')]
BANDS = [(0, 500), (500, 1000), (1000, 1500), (1500, 2000)]
GB = [(0, 1000), (1000, 2000), (2000, 3000)]

p = argparse.ArgumentParser()
p.add_argument('--out', default=f'{F}/noise_remedies')
a = p.parse_args()
o = np.load('results_mcG12/mcC_GX_blood_zg6000_cap15.npz', allow_pickle=True)
Zm, P0 = o['Z'], np.real(o['P0'])
pdf, med = _medium('blood', 0.49, 2000.0)
sig_c = float(o['fwhm_gate']) / (2 * math.sqrt(2 * math.log(2)))
scale = med.mus * 1e-3 * p_per_sr(pdf)[-1] * (LAM0 / NIDX) ** 2 * sig_c * math.sqrt(2 * math.pi)

L = ['# Chain-noise remedies for model C: band errors and fitted rate / signal\n',
     'Gates to 3 mm, theta_c 20, plain-EHF start, 3 outer iterations. Error v_est - v_true in % of v_max, median (rms). '
     'chi2/n with the data noise only (the objective of the unweighted fits; true profile with the separate run in '
     'brackets). Rate and signal: fitted model / data, band means (geometric for the rate) over gates 0-1 / 1-2 / 2-3 mm.\n']
fig, ax = plt.subplots(len(CASES), 3, figsize=(16, 4.3 * len(CASES)), squeeze=False)
for r, (case, path) in enumerate(CASES):
    L += [f'\n## {case}\n', '| variant | chi2/n data noise (true) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | '
          'rate 0-1 / 1-2 / 2-3 mm | signal 0-1 / 1-2 / 2-3 mm (v-independent) |', '|---|---|---|---|---|---|---|---|']
    first = True
    for name, lab, col, ls in VARIANTS:
        fn = path(lab)
        if not os.path.exists(fn):
            L.append(f'| {name} | {"dropped by Gijs (2 Dec)" if lab == "_n26L24p" else "not run yet"} | | | | | | |'); continue
        R = np.load(fn, allow_pickle=True)
        zc, ve, vt, vmax = R['zc'], R['v_est'], R['v_true'], float(R['vmax'])
        Z = R['Z']; n = float(R['n'])
        c2 = float(R['chi2_data']) if 'chi2_data' in R.files else float(R['chi2'])
        c2t = float(R['chi2_true_data']) if 'chi2_true_data' in R.files else float(R['chi2_true'])
        rr = R['rate_fit'] / R['rate_data']
        D = np.load(str(R['data']), allow_pickle=True)
        Pd = np.interp(Z, D['Z'], np.real(D['P0']) if 'P0' in D.files else np.interp(D['Z'], Zm, P0))
        sr = np.abs(R['G_fit'][:, 0]) * scale / Pd
        c2z = (((R['g_fit'][:, 1:] - R['g_data'][:, 1:]) / R['sig'][:, None]) ** 2).mean(axis=1)
        c2z = np.convolve(np.pad(c2z, 2, mode='edge'), np.ones(5) / 5, 'valid')
        m = zc <= 2000
        e = 100 * (ve - vt) / vmax
        ax[r, 0].plot(zc[m], e[m], color=col, ls=ls, lw=1.8, label=name)
        ax[r, 1].plot(Z / 1000, rr, color=col, ls=ls, lw=1.4, label=name)
        ax[r, 2].plot(Z / 1000, c2z, color=col, ls=ls, lw=1.4, label=name)
        be = []
        for b0, b1 in BANDS:
            s = (zc >= b0) & (zc < b1)
            be.append(f'{np.median(e[s]):+.1f} ({np.sqrt(np.mean(e[s] ** 2)):.1f})')
        gr = ' / '.join(f'{math.exp(np.nanmean(np.log(rr[(Z > b0) & (Z <= b1)]))):.3f}' for b0, b1 in GB)
        gs = ' / '.join(f'{np.mean(sr[(Z > b0) & (Z <= b1)]):.3f}' for b0, b1 in GB)
        L.append(f'| {name} | {c2 / n:.2f} ({c2t / n:.2f}) | ' + ' | '.join(be) + f' | {gr} | {gs} |')
    ax[r, 0].set_title(f'{case}: v_est - v_true', loc='left', fontsize=10)
    ax[r, 0].set_ylabel('error (% of v_max)'); ax[r, 0].set_xlabel('depth z (um)'); ax[r, 0].set_ylim(-60, 100)
    ax[r, 1].set_title(f'{case}: rate ratio fit / data', loc='left', fontsize=10); ax[r, 1].set_ylim(0.7, 1.3)
    ax[r, 2].set_title(f'{case.split(" (")[0]}: chi2 per point vs data', loc='left', fontsize=10); ax[r, 2].set_yscale('log')
    for x in ax[r, 1:]:
        x.set_xlabel('gate depth Z_g (mm)'); x.axvline(2.0, color=GRID, lw=0.8, ls=':')
    for x in ax[r]:
        x.axhline(0 if x is ax[r, 0] else 1, color=GRID, lw=0.8); x.grid(alpha=0.25, lw=0.6)
        for sp in ('top', 'right'):
            x.spines[sp].set_visible(False)
    ax[r, 1].set_ylabel('rate fit / data'); ax[r, 2].set_ylabel('chi2 per point (1 = data noise)')
    ax[r, 0].legend(fontsize=8, frameon=False, loc='upper left')
fig.tight_layout()
fig.savefig(a.out + '.png', dpi=130)
open(a.out + '.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('wrote', a.out + '.png', a.out + '.md')
