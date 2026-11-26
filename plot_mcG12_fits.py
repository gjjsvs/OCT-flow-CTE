"""Fits (plain EHF, and EHF + backscatter lobe for PS) on the 12-mm gated MC (results_mcG12, gates to 6 mm, fitted on
Z_g <= 2 mm) compared with the same fits on the earlier 2-mm-limited gated MC (results_invgated). With a transparent
index-matched backdrop, gates <= 2 mm only receive paths <= 4 mm, so the two data sets should agree within noise
(differences: independent walks, and the junction cap that removes the spikes).
Writes results_mcG12/fits/mcG12_fits.png and SUMMARY_mcG12_fits.md."""
import os, glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from invert_global import vtrue
V = 5000.0
F = 'results_mcG12/fits'


def ld(f):
    if not os.path.exists(f):
        return None
    o = np.load(f); k = o['zc'] <= float(np.max(o['Z'])) + 1e-6
    return o['zc'][k], o['v_est'][k]


rows = {
    'ps5': [('12 mm, plain EHF', f'{F}/invg_ps5_zg6000_cap15_GX_real_results_mcG12_z2000.npz', '#1f6fd1', '-'),
            ('12 mm, EHF + lobe', f'{F}/invg_ps5_zg6000_cap15_GXL1_real_results_mcG12_lobe_z2000.npz', '#1d9e75', '-'),
            ('2 mm, plain EHF', 'results_invgated/invg_ps5_GX_real_results_mcG.npz', '#888780', '--'),
            ('2 mm, EHF + lobe', 'results_invgated/invg_ps5_GXL1_real_results_mcG_lobe.npz', '#888780', ':')],
    'ps10': [('12 mm, plain EHF, to 1.3 mm', f'{F}/invg_ps10_zg6000_cap15_GX_real_results_mcG12_z1300.npz', '#1f6fd1', '-'),
             ('12 mm, plain EHF, to 2 mm', f'{F}/invg_ps10_zg6000_cap15_GX_real_results_mcG12_z2000.npz', '#1f6fd1', (0, (6, 2))),
             ('12 mm, EHF + lobe, to 1.3 mm', f'{F}/invg_ps10_zg6000_cap15_GXL1_real_results_mcG12_lobe_z1300.npz', '#1d9e75', '-'),
             ('2 mm, plain EHF, to 1.3 mm', 'results_invgated/invg_ps10_GX_real_results_mcG_z1300.npz', '#888780', '--'),
             ('2 mm, EHF + lobe, to 1.3 mm', 'results_invgated/invg_ps10_GXL1_real_results_mcG_lobe_z1300.npz', '#888780', ':')],
    'blood': [('12 mm, to 0.6 mm', f'{F}/invg_blood_zg6000_cap15_GX_real_results_mcG12_0.49_z600.npz', '#1f6fd1', '-'),
              ('12 mm, to 1 mm', f'{F}/invg_blood_zg6000_cap15_GX_real_results_mcG12_0.49_z1000.npz', '#1f6fd1', (0, (6, 2))),
              ('12 mm, to 2 mm', f'{F}/invg_blood_zg6000_cap15_GX_real_results_mcG12_0.49_z2000.npz', '#1f6fd1', (0, (2, 2))),
              ('2 mm, to 0.6 mm', 'results_invgated/invg_blood_GX_real_results_mcG_0.49_z600.npz', '#888780', '-'),
              ('2 mm, to 1 mm', 'results_invgated/invg_blood_GX_real_results_mcG_0.49_z1000.npz', '#888780', (0, (6, 2))),
              ('2 mm, to 2 mm', 'results_invgated/invg_blood_GX_real_results_mcG_0.49.npz', '#888780', (0, (2, 2)))]}
fig, ax = plt.subplots(3, 2, figsize=(13, 11.5), squeeze=False)
L = ['# Fits on the 12-mm gated MC (fitted on Z_g <= 2 mm) vs the 2-mm-limited gated MC\n',
     'Error in % of v_max: median (rms) per depth band.\n']
for r, (m, cur) in enumerate(rows.items()):
    zt = np.linspace(0, 2000, 401)
    ax[r, 0].plot(zt, vtrue(zt), color='#444441', lw=2.2, label='true')
    L.append(f'\n## {m}\n\n| fit | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm |\n|---|---|---|---|---|')
    for lab, f, c, ls in cur:
        d = ld(f)
        if d is None:
            continue
        z, v = d; e = 100 * (v - vtrue(z)) / V
        ax[r, 0].plot(z, v, color=c, ls=ls, lw=1.5, label=lab)
        ax[r, 1].plot(z, e, color=c, ls=ls, lw=1.5, label=lab)
        row = []
        for lo, hi in ((0, 500), (500, 1000), (1000, 1500), (1500, 2001)):
            k = (z > lo) & (z <= hi) & (z > 15) & (z < 1985)
            row.append(f'{np.median(e[k]):+.1f} ({np.sqrt(np.mean(e[k] ** 2)):.1f})' if k.any() else '-')
        L.append(f'| {lab} | ' + ' | '.join(row) + ' |')
    ax[r, 0].set_title(f'{m}: retrieved profile', fontsize=10, loc='left'); ax[r, 0].set_ylabel('velocity (um/s)')
    ax[r, 1].set_title(f'{m}: error (blue/green: 12-mm MC, grey: 2-mm MC)', fontsize=10, loc='left')
    ax[r, 1].axhline(0, color='#444441', lw=0.6); ax[r, 1].set_ylim(-60, 60); ax[r, 1].set_ylabel('error (% of v_max)')
    for c in range(2):
        ax[r, c].set_xlabel('depth (um)'); ax[r, c].grid(alpha=0.3)
    ax[r, 0].legend(fontsize=7, frameon=False, loc='lower center', ncol=2)
fig.tight_layout(); os.makedirs(F, exist_ok=True)
fig.savefig(f'{F}/mcG12_fits.png', dpi=130)
open(f'{F}/SUMMARY_mcG12_fits.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('wrote', f'{F}/mcG12_fits.png')
