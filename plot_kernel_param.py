"""Figure of the parametric-profile fits with the kernel model (kernel_param.py; Claude, 2 Dec 2026): v_est - v_true
in % of v_max against depth for K = 1..4 parameters, gates to 3 mm, kappa from a reference profile (solid: Poiseuille
data from the mcfit estimate, skewed data from the Poiseuille) and from the profile that made the data (dashed).
Panels: exact-model data (closure error only) and MC data, Poiseuille and skew 0.8.
Usage: python plot_kernel_param.py -> results_kernel/param/kernel_param.png
"""
import os, sys
sys.path.insert(0, os.getcwd())
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

D = 'results_kernel/param'
COL = {1: '#8c8c8c', 2: '#1b64be', 3: '#f47230', 4: '#00b894'}
PAN = [('ex_true', '(a) exact-model data, Poiseuille'), ('ex_skew', '(b) exact-model data, skew 0.8'),
       ('mc_true', '(c) MC data, Poiseuille'), ('mc_skew', '(d) MC data, skew 0.8')]
fig, ax = plt.subplots(2, 2, figsize=(13, 8.5), sharex=True)
for (data, title), a in zip(PAN, ax.ravel()):
    txt = []
    for K in range(1, 5):
        for kap, ls in (('ref', '-'), ('own', '--')):
            f = f'{D}/fitp_{data}_{kap}_z3000_K{K}.npz'
            if not os.path.exists(f):
                continue
            R = np.load(f)
            m = R['zc'] <= 2000
            a.plot(R['zc'][m], 100 * (R['v_est'][m] - R['v_true'][m]) / 5000.0, color=COL[K], ls=ls, lw=1.7,
                   label=f'K = {K}' if kap == 'ref' else None)
            if K == 2:
                dv = R['derived']
                txt.append(f'K = 2, kappa {kap}: s = {dv[2, 0]:.3f} +- {dv[2, 1]:.3f} (true {dv[2, 2]:.1f}), '
                           f'v_mean {100 * (dv[0, 0] / dv[0, 2] - 1):+.1f} %, chi2/n {float(R["chi2"]) / int(R["n"]):.2f}')
    a.axhline(0, color='#666666', lw=0.8); a.axhspan(-2, 2, color='#e7f1fb', zorder=0)
    a.set_ylim(-20, 50); a.set_title(title, loc='left', fontsize=10)
    a.text(0.02, 0.97, '\n'.join(txt), transform=a.transAxes, va='top', fontsize=7.5, color='#191919')
    a.grid(color='#e6e6e6', lw=0.6); a.spines[['top', 'right']].set_visible(False)
    a.set_ylabel('v_est - v_true (% of v_max)')
for a in ax[1]:
    a.set_xlabel('depth z (um)')
ax[0, 0].plot([], [], color='#191919', ls='-', label='kappa from a reference profile (first pass)')
ax[0, 0].plot([], [], color='#191919', ls='--', label='kappa from the profile that made the data')
ax[0, 0].legend(fontsize=8, frameon=False, loc='lower left', ncol=2)
fig.suptitle('Parametric profiles v = (1 - u^2)(a0 + a1 u + a2 u^2 + a3 u^3), walls known; kernel model (Pade), gates to 3 mm',
             fontsize=11, x=0.01, ha='left')
fig.tight_layout()
fig.savefig(f'{D}/kernel_param.png', dpi=130)
print(f'wrote {D}/kernel_param.png')
