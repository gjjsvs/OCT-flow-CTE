"""Velocity profiles retrieved with the plain EHF and with models A and B (iterated correction, iterate_model.py)
from the 12 mm gated MC (results_mcG12) (Claude, 26 Nov 2026).

Per medium: v_est(z) of each model with the true profile, and the error in % of v_max. Table: median (rms) error per
depth band 0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm, chi2/n of the fit and of the true profile.
Usage: python plot_model_fits.py [--it 2]
"""
import os, glob, argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

VMAX = 5000.0
COL = dict(true='#191919', ehf='#257de0', A='#f47230', B='#00b894', lobe='#f2a600')
LAB = dict(ehf='plain EHF', lobe='EHF + backscatter lobe', A='model A (path delay)', B='model B (wide events)')
CASES = [('blood', 'blood_zg6000_cap15', '_0.49', 2000), ('ps5', 'ps5_zg6000_cap15', '', 2000),
         ('ps10', 'ps10_zg6000_cap15', '', 1300)]
TITLE = dict(ps5='PS 4 um, 5/mm', ps10='PS 4 um, 10/mm', blood='blood (GK 0.49), 35/mm')

p = argparse.ArgumentParser()
p.add_argument('--it', type=int, default=2)
p.add_argument('--out', default='results_models/model_fits')
a = p.parse_args()
os.makedirs(os.path.dirname(a.out), exist_ok=True)


def files(tag, al, z):
    f = {'ehf': f'results_mcG12/fits/invg_{tag}_GX_real_results_mcG12{al}_z{z}.npz',
         'lobe': f'results_mcG12/fits/invg_{tag}_GXL1_real_results_mcG12_lobe{al}_z{z}.npz'}
    for m in ('A', 'B'):
        cand = [f'results_modelfits/invg_{tag}_GX{m}{i}_real_results_mcG12_{m}{al}_z{z}.npz' for i in range(a.it, 0, -1)]
        hit = [c for c in cand if os.path.exists(c)]
        if hit:
            f[m] = hit[0]
    return {k: v for k, v in f.items() if os.path.exists(v)}


def bands(zc, e, zmax):
    out = []
    for lo, hi in ((0, 500), (500, 1000), (1000, 1500), (1500, 2000)):
        s = (zc >= lo) & (zc < hi) & (zc <= zmax)
        out.append(f'{np.median(e[s]):+.1f} ({np.sqrt(np.mean(e[s] ** 2)):.1f})' if s.any() else '-')
    return out


rows = [c for c in CASES if files(c[1], c[2], c[3])]
fig, ax = plt.subplots(len(rows), 2, figsize=(12, 3.8 * len(rows)), squeeze=False)
L = ['# Velocity retrieval with the plain EHF and models A and B (12 mm gated MC)\n',
     'Error v_est - v_true in % of v_max, median (rms) per depth band; iterated correction (iterate_model.py), '
     f'up to {a.it} iterations from the plain-EHF fit.\n']
for r, (m, tag, al, zmax) in enumerate(rows):
    F = files(tag, al, zmax)
    x0, x1 = ax[r]
    L.append(f'\n## {m} (fit to {zmax} um)\n\n| model | file | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm | chi2/n fit | chi2/n true |\n'
             '|---|---|---|---|---|---|---|---|')
    first = True
    for k in ('ehf', 'lobe', 'A', 'B'):
        if k not in F:
            continue
        d = np.load(F[k], allow_pickle=True)
        zc, ve, vt = d['zc'], d['v_est'], d['v_true']
        sel = zc <= zmax
        if first:
            x0.plot(zc[sel], vt[sel] / 1000, color=COL['true'], lw=2.2, label='true profile'); first = False
        x0.plot(zc[sel], ve[sel] / 1000, color=COL[k], lw=1.6, label=LAB[k])
        e = 100 * (ve - vt) / VMAX
        x1.plot(zc[sel], e[sel], color=COL[k], lw=1.6, label=LAB[k])
        n = float(d['n'])
        L.append(f'| {LAB[k]} | {os.path.basename(F[k])} | ' + ' | '.join(bands(zc, e, zmax))
                 + f' | {float(d["chi2"]) / n:.2f} | {float(d["chi2_true"]) / n:.2f} |')
    x0.set_ylabel('v (mm/s)'); x0.set_title(f'{TITLE[m]}: retrieved v(z)', loc='left', fontsize=10)
    x1.axhline(0, color='#666666', lw=0.8); x1.set_ylim(-40, 40)
    x1.set_ylabel('error (% of v_max)'); x1.set_title(f'{TITLE[m]}: v_est - v_true', loc='left', fontsize=10)
    for x in (x0, x1):
        x.set_xlim(0, zmax); x.set_xlabel('depth z (um)'); x.grid(alpha=0.25, lw=0.6)
        for sp in ('top', 'right'):
            x.spines[sp].set_visible(False)
    if True:                                                   # legend per row (EHF + lobe only for PS)
        x0.legend(fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig(a.out + '.png', dpi=130)
open(a.out + '.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('wrote', a.out + '.png', a.out + '.md')
