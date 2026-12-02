"""Figure of the Doppler-variance kernel test on model C (Claude, 2 Dec 2026): (a) 1/e rate of the closure models over
that of the exact library evaluation, true profile, smoothed as the fits, full library and its two halves; (b) profiles
retrieved with the kernel model (exact-model data and MC data, gates to 2, 2.5 and 3 mm) against the model-C library fit
of the MC data; (c) change of the 1/e rate made by a 10 % (of v_max) amplitude of each Fisher eigen-profile (gates to
3 mm), against the depth of its peak.
Usage: python plot_kernel.py  -> results_kernel/kernel_test.png
"""
import os, sys
sys.path.insert(0, os.getcwd())
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import kernel_analyse as KA
from invert_model_c import smooth_matrix, smooth_wide
from ehf_core import rate

INK, GRID = '#191919', '#666666'
C1, C2, C3, C4, C5 = '#8c8c8c', '#1b64be', '#f47230', '#00b894', '#0e3d7e'
fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))

# (a) closure rate ratios
for tag, lw, alpha, lab in (('', 2.0, 1.0, 'full library'), ('_h0', 1.0, 0.6, 'half 0'), ('_h1', 1.0, 0.6, 'half 1')):
    KA.OUT = 'results_kernel/kc_n26' + tag
    M, Zp, taus, gd, sig, bins = KA.load_all()
    S = smooth_matrix(Zp, 1000.0, 200.0)
    H = smooth_wide(KA.exact_H('true', bins), S); gx = np.abs(H) / np.abs(H[:, :1])
    cl = KA.closure_curves(*KA.class_moments(M, bins, 'true', S), taus)
    for k, col in (('gauss', C1), ('pade', C2)):
        ax[0].plot(Zp / 1000, rate(cl[k], taus) / rate(gx, taus), color=col, lw=lw, alpha=alpha,
                   label=(f'{"Gaussian" if k == "gauss" else "Pade (fourth cumulant)"}, ' + ('full library' if tag == '' else 'halves (dotted, dashed)')) if tag in ('', '_h0') else None,
                   ls='-' if tag == '' else (':' if tag == '_h0' else '--'))
KA.OUT = 'results_kernel/kc_n26'
ax[0].axhspan(0.99, 1.01, color='#e7f1fb', zorder=0)
ax[0].axhline(1, color=GRID, lw=0.8)
ax[0].set_ylim(0.9, 1.1); ax[0].set_xlabel('gate depth Z_g (mm)'); ax[0].set_ylabel('1/e rate, closure / exact')
ax[0].set_title('(a) closure error, true profile, smoothed as the fits', loc='left', fontsize=10)
ax[0].legend(fontsize=8, frameon=False, loc='lower left')

# (b) profiles
R = np.load('results_modelC/fits/invc_blood_zg6000_cap15_C_th20_z3000_n26w200.npz', allow_pickle=True)
ax[1].plot(R['zc'], 100 * (R['v_est'] - R['v_true']) / 5000.0, color=C1, lw=1.8, label='MC data, model-C library (smoothed 2^22), gates to 3 mm')
for fn, col, ls, lab in (('fit_closure_pade_k', C2, '-', 'exact-model data, kernel (Pade), gates to 3 mm'),
                         ('fit_closure_pade_k_z2500', C2, '--', '... gates to 2.5 mm'),
                         ('fit_closure_pade_k_z2000', C2, ':', '... gates to 2 mm'),
                         ('fit_mc_pade', C3, '-', 'MC data, kernel (Pade), gates to 3 mm'),
                         ('fit_mc_pade_z2500', C3, '--', '... gates to 2.5 mm'),
                         ('fit_mc_pade_z2000', C3, ':', '... gates to 2 mm')):
    f = f'results_kernel/{fn}.npz'
    if os.path.exists(f):
        F = np.load(f)
        ax[1].plot(F['zc'], 100 * (F['v_est'] - F['v_true']) / 5000.0, color=col, ls=ls, lw=1.6, label=lab)
ax[1].axhline(0, color=GRID, lw=0.8); ax[1].set_xlim(0, 2000); ax[1].set_ylim(-40, 170)
ax[1].set_xlabel('depth z (um)'); ax[1].set_ylabel('v_est - v_true (% of v_max)')
ax[1].set_title('(b) retrieved profiles', loc='left', fontsize=10); ax[1].legend(fontsize=7.5, frameon=False, loc='upper left')

# (c) Fisher: rate change per eigen-profile
Fz = np.load('results_kernel/fisher_z3000.npz')
txt = open('results_kernel/fisher.md').read().split('## Gates to 3 mm')[1]
rows = [r.split('|')[1:-1] for r in txt.strip().splitlines() if r.startswith('| ') and r.split('|')[1].strip().isdigit()]
pk = np.array([float(r[4]) for r in rows]); r12 = np.array([float(r[6].strip(' %')) for r in rows])
r23 = np.array([float(r[7].strip(' %')) for r in rows]); sk = np.array([float(r[2]) for r in rows])
ax[2].semilogy(pk, r12, 'o', color=C2, ms=8, label='gates 1-2 mm')
ax[2].semilogy(pk, r23, 's', color=C3, ms=8, label='gates 2-3 mm')
ax[2].axhspan(0.5, 1.0, color='#f0efec', zorder=0)
ax[2].text(0.05, 0.6, 'model C against the MC: 3-7 %;\nrequired: about 0.5-1 % (shaded)', fontsize=8, color=INK)
ax[2].set_xlabel('depth of the peak of the eigen-profile (mm)'); ax[2].set_ylabel('rms change of the 1/e rate (%)')
ax[2].set_title('(c) rate change for a 10 % eigen-profile, gates to 3 mm', loc='left', fontsize=10)
ax[2].legend(fontsize=8, frameon=False, loc='upper right')
for a in ax:
    a.grid(color='#e6e6e6', lw=0.6); a.spines[['top', 'right']].set_visible(False)
fig.tight_layout()
fig.savefig('results_kernel/kernel_test.png', dpi=130)
print('wrote results_kernel/kernel_test.png')
