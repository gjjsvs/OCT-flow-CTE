"""Figure of the parametric-profile fits with a static backdrop (kernel_param.py --case static; Claude, 3 Dec 2026; asked
by Gijs). MC data of the Poiseuille channel with blood at rest below it; kernel from the static model-C library; kappa
iterated at the estimate (3 outer iterations).
Top row: v_est - v_true (% of v_max) against depth for N_a = 1..4 parameters: (a) static backdrop, gates to 3 mm, with
the best model-C fit with free B-splines of the same data for comparison (generic start, invc_..._n26g); (b) static
backdrop, gates to 2 mm; (c) matched backdrop, gates to 3 mm (the fits of SUMMARY_param.md, for comparison).
Bottom row: (d) retrieved v(z) for N_a = 1..4 against the true profile, static backdrop, gates to 3 mm; (e) chi2 per
gate of the N_a = 2 fit in units of the data noise (mean over the lags); (f) 1/e decorrelation rate of the fitted g over
that of the data, per gate, N_a = 2. In (e) and (f), gates used in each fit only: static backdrop solid (gates to 3 mm), dash-dot (gates to
2 mm), matched backdrop dashed.
Usage: python plot_kernel_param_static.py -> results_kernel/param/kernel_param_static.png
"""
import os, sys
sys.path.insert(0, os.getcwd())
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ehf_core import rate

D = 'results_kernel/param'
COL = {1: '#8c8c8c', 2: '#1b64be', 3: '#f47230', 4: '#00b894'}
VMAX = 5000.0
MCC = 'results_modelC/fits/invc_blood_static_zg6000_cap15_C_th20_z3000_n26g.npz'


def load(tag, K):
    f = f'{D}/fitp_{tag}_K{K}.npz'
    return np.load(f, allow_pickle=True) if os.path.exists(f) else None


fig, ax = plt.subplots(2, 3, figsize=(16, 9))
TOP = [('static_mc_true_ref_z3000_o3', '(a) static backdrop, gates to 3 mm'),
       ('static_mc_true_ref_z2000_o3', '(b) static backdrop, gates to 2 mm'),
       ('mc_true_ref_z3000_o3', '(c) matched backdrop, gates to 3 mm (comparison)')]
for (tag, title), a in zip(TOP, ax[0]):
    txt = []
    for K in range(1, 5):
        R = load(tag, K)
        if R is None:
            continue
        m = R['zc'] <= 2000
        a.plot(R['zc'][m] / 1000, 100 * (R['v_est'][m] - R['v_true'][m]) / VMAX, color=COL[K], lw=1.6, label=f'N_a = {K}')
        n = int(R['n'])
        txt.append(f'N_a = {K}: chi2/n {float(R["chi2"]) / n:.2f}; ' + ' / '.join(f'{b:+.1f}' for b in R['bands'][:, 0]))
        tt = float(R['chi2_true']) / n
    txt.insert(0, f'true profile: chi2/n {tt:.2f}')
    txt.insert(1, 'band medians 0-0.5 / ... / 1.5-2 mm, % of v_max')
    if tag.startswith('static') and tag.endswith('z3000_o3') and os.path.exists(MCC):
        C = np.load(MCC, allow_pickle=True); m = C['zc'] <= 2000
        a.plot(C['zc'][m] / 1000, 100 * (C['v_est'][m] - C['v_true'][m]) / VMAX, color='#191919', ls='--', lw=1.2,
               label='model C, free B-splines')
        txt.append('model C, free B-splines: chi2/n ' + f'{float(C["chi2"]) / int(C["n"]):.2f}; '
                   + ' / '.join(f'{b:+.1f}' for b in C['bands'][:, 0]))
    a.axhline(0, color='#666666', lw=0.8); a.axhspan(-5, 5, color='#e7f1fb', zorder=0)
    a.set_ylim(-20, 35); a.set_title(title, loc='left', fontsize=10)
    a.text(0.02, 0.97, '\n'.join(txt), transform=a.transAxes, va='top', fontsize=7.5, color='#191919')
    a.set_xlabel('depth z (mm)'); a.set_ylabel('v_est - v_true (% of v_max)')
ax[0, 0].legend(fontsize=8, frameon=False, loc='lower left', ncol=2)
# (d) profiles
a = ax[1, 0]
for K in range(1, 5):
    R = load('static_mc_true_ref_z3000_o3', K)
    if R is None:
        continue
    m = R['zc'] <= 2000
    a.plot(R['zc'][m] / 1000, R['v_est'][m] / 1000, color=COL[K], lw=1.6, label=f'N_a = {K}')
a.plot(R['zc'][m] / 1000, R['v_true'][m] / 1000, color='#191919', ls=':', lw=1.8, label='true profile')
a.set_title('(d) retrieved profiles, static backdrop, gates to 3 mm', loc='left', fontsize=10)
a.set_xlabel('depth z (mm)'); a.set_ylabel('v (mm/s)'); a.legend(fontsize=8, frameon=False, loc='lower center')
a.set_ylim(0, 5.5)
# (e), (f) chi2 per gate and rate ratio, N_a = 2
SETS = [('static_mc_true_ref_z3000_o3', '-', 'static, gates to 3 mm'), ('static_mc_true_ref_z2000_o3', '-.', 'static, gates to 2 mm'),
        ('mc_true_ref_z3000_o3', '--', 'matched, gates to 3 mm')]
for tag, ls, lab in SETS:
    R = load(tag, 2)
    if R is None:
        continue
    k = R['Z'] <= float(R['zfit']) + 1.0                     # gates used in the fit
    Z = R['Z'][k] / 1000; gd, gf, sig, taus = R['g_data'][k], R['g_fit'][k], R['sig'][k], R['taus']
    c2 = (((np.abs(gf) - np.abs(gd)) / sig[:, None]) ** 2)[:, 1:].mean(axis=1)
    c2s = np.convolve(c2, np.ones(3) / 3, mode='same'); c2s[0], c2s[-1] = c2[0], c2[-1]
    ax[1, 1].plot(Z, c2s, color=COL[2], ls=ls, lw=1.6, label=lab)
    rr = rate(np.abs(gf), taus) / rate(np.abs(gd), taus)
    ax[1, 2].plot(Z, rr, color=COL[2], ls=ls, lw=1.6, label=lab)
a = ax[1, 1]
a.axhline(1, color='#666666', lw=0.8); a.set_yscale('log')
a.set_title('(e) chi2 per gate of the N_a = 2 fit (running mean over 3 gates)', loc='left', fontsize=10)
a.set_ylim(0.3, 30)
a.set_xlabel('gate depth Z_g (mm)'); a.set_ylabel('chi2 per point (1 = data noise only)'); a.legend(fontsize=8, frameon=False, loc='lower left')
a = ax[1, 2]
a.axhline(1, color='#666666', lw=0.8); a.axhspan(0.98, 1.02, color='#e7f1fb', zorder=0); a.set_ylim(0.85, 1.15)
a.set_title('(f) 1/e rate of the fitted g / rate of the data, N_a = 2', loc='left', fontsize=10)
a.set_xlabel('gate depth Z_g (mm)'); a.set_ylabel('rate ratio'); a.legend(fontsize=8, frameon=False)
for a in ax.flat:
    a.grid(color='#e6e6e6', lw=0.6); a.spines[['top', 'right']].set_visible(False)
for a in ax[0]:
    a.axvline(2.0, color='#bbbbbb', lw=0.8)
fig.suptitle('Kernel model with parametric profiles: MC data, Poiseuille channel, blood at rest below it (static backdrop); '
             'kappa iterated at the estimate', fontsize=11, x=0.01, ha='left')
fig.tight_layout(); fig.savefig(f'{D}/kernel_param_static.png', dpi=120)
print(f'-> {D}/kernel_param_static.png')
