"""Second figure of the parametric-profile fits (kernel_param.py; Claude, 2 Dec 2026; asked by Gijs): the kappa outer
iteration and profiles outside the family.
Top row: v_est - v_true (% of v_max) against depth for N_a = 1..4 parameters, kappa iterated at the estimate (solid,
3 outer iterations per N_a) and kappa from a reference profile (dashed, the first pass of SUMMARY_param.md):
(a) exact-model data, skew 0.8; (b) MC data, Poiseuille; (c) MC data, skew 0.8; (d) the same, gates to 2 mm.
Bottom row: retrieved v(z) for N_a = 1..4 against the true profile (black, dotted), kappa iterated, exact-model data
unless stated: (e) skewexp, strongly skewed with a steep near-wall gradient; (f) blunt3, 1 - |u|^3; (g) Poiseuille in a
1.8 mm channel fitted with the walls assumed at 0 and 2 mm; (h) Poiseuille in the 2 mm channel fitted with the walls
assumed at 0 and 1.8 mm (exact-model data solid, MC data dashed). Text: chi2/n of the true profile with kappa of the
reference profile (mcfit, as the fits start) and with its own kappa (exact-model data: param_misspec_check.py,
misspec_check.npz; MC data: the own-kappa fit fitp_mc_true_own_z3000), then chi2/n and median error per band per N_a.
Usage: python plot_kernel_param2.py -> results_kernel/param/kernel_param2.png
"""
import os, sys
sys.path.insert(0, os.getcwd())
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

D = 'results_kernel/param'
COL = {1: '#8c8c8c', 2: '#1b64be', 3: '#f47230', 4: '#00b894'}


def load(tag, K):
    f = f'{D}/fitp_{tag}_K{K}.npz'
    return np.load(f) if os.path.exists(f) else None


fig, ax = plt.subplots(2, 4, figsize=(19, 8.8))
TOP = [('ex_skew_ref_z3000', '(a) exact-model data, skew 0.8'), ('mc_true_ref_z3000', '(b) MC data, Poiseuille'),
       ('mc_skew_ref_z3000', '(c) MC data, skew 0.8'), ('mc_skew_ref_z2000', '(d) MC data, skew 0.8, gates to 2 mm')]
for (base, title), a in zip(TOP, ax[0]):
    txt = []
    for K in range(1, 5):
        for tag, ls in ((base + '_o3', '-'), (base, '--')):
            R = load(tag, K)
            if R is None:
                continue
            m = R['zc'] <= 2000
            a.plot(R['zc'][m], 100 * (R['v_est'][m] - R['v_true'][m]) / 5000.0, color=COL[K], ls=ls, lw=1.6,
                   label=f'N_a = {K}' if ls == '-' else None)
            if K == 2:
                dv = R['derived']
                txt.append(f'N_a = 2, {"kappa iterated" if ls == "-" else "kappa reference"}: s = {dv[2, 0]:.3f} '
                           f'(true {dv[2, 2]:.1f}), chi2/n {float(R["chi2"]) / int(R["n"]):.2f}')
    a.axhline(0, color='#666666', lw=0.8); a.axhspan(-2, 2, color='#e7f1fb', zorder=0)
    a.set_ylim(-25, 45); a.set_title(title, loc='left', fontsize=10)
    a.text(0.02, 0.97, '\n'.join(txt), transform=a.transAxes, va='top', fontsize=7.5, color='#191919')
    a.set_xlabel('depth z (um)'); a.set_ylabel('v_est - v_true (% of v_max)')
ax[0, 0].plot([], [], color='#191919', ls='-', label='kappa iterated at the estimate')
ax[0, 0].plot([], [], color='#191919', ls='--', label='kappa from a reference profile')
ax[0, 0].legend(fontsize=7.5, frameon=False, loc='lower left', ncol=2)
BOT = [(['ex_skewexp_ref_z3000_o3'], '(e) strongly skewed, steep near-wall gradient'),
       (['ex_blunt3_ref_z3000_o3'], '(f) blunt, 1 - |u|^3'),
       (['ex_tube18_ref_z3000_o3'], '(g) channel 1.8 mm, walls assumed at 2 mm'),
       (['ex_true_ref_z3000_d1800_o3', 'mc_true_ref_z3000_d1800_o3'], '(h) channel 2 mm, walls assumed at 1.8 mm')]
CHK = dict(np.load(f'{D}/misspec_check.npz')) if os.path.exists(f'{D}/misspec_check.npz') else {}
OWNMC = load('mc_true_own_z3000', 1)                 # chi2 of the true profile with its own kappa, MC data


def true_line(tag, R):
    """chi2/n of the true profile with kappa of mcfit (as in the fit) and with the profile's own kappa."""
    prof = tag.split('_')[1]; own = None
    if tag.startswith('mc'):
        own = float(OWNMC['chi2_true']) / int(OWNMC['n']) if OWNMC is not None else None
    elif f'chi2_true_{prof}' in CHK:
        own = float(CHK[f'chi2_true_{prof}'][1])
    return (f'{"MC " if tag.startswith("mc") else ""}true profile: chi2/n {float(R["chi2_true"]) / int(R["n"]):.2f} '
            f'(kappa of mcfit)' + (f', {own:.2f} (own kappa)' if own is not None else ''))


for (tags, title), a in zip(BOT, ax[1]):
    txt = []; vt = None
    for tag, ls in zip(tags, ('-', '--')):
        for K in range(1, 5):
            R = load(tag, K)
            if R is None:
                continue
            if K == 1:
                txt.append(true_line(tag, R))
            a.plot(R['zc'] / 1000, R['v_est'] / 1000, color=COL[K], ls=ls, lw=1.6, label=f'N_a = {K}' if ls == '-' else None)
            vt = R
            be = R['bands']
            txt.append(f'{"MC " if tag.startswith("mc") else ""}N_a = {K}: chi2/n {float(R["chi2"]) / int(R["n"]):.2f}; '
                       + ' / '.join(('0' if abs(b[0]) < 0.5 else f'{b[0]:+.0f}') for b in be) + ' %')
    if vt is not None:
        a.plot(vt['zc'] / 1000, vt['v_true'] / 1000, color='#191919', ls=':', lw=1.4, label='true')
    a.axhline(0, color='#666666', lw=0.8)
    a.set_title(title, loc='left', fontsize=10); a.set_xlim(0, 2.0); a.set_ylim(-1.0, 8.8)
    a.text(0.02, 0.98, '\n'.join(txt), transform=a.transAxes, va='top', fontsize=6.8, color='#191919')
    a.set_xlabel('depth z (mm)'); a.set_ylabel('v (mm/s)')
ax[1, 0].legend(fontsize=7.5, frameon=False, loc='lower center', ncol=3)
for a in ax.ravel():
    a.grid(color='#e6e6e6', lw=0.6); a.spines[['top', 'right']].set_visible(False)
fig.suptitle('Parametric profiles with the kernel model (Pade), gates to 3 mm unless stated: kappa iterated at the estimate '
             '(top) and profiles outside the family (bottom; text: chi2/n and median error per band 0-0.5/0.5-1/1-1.5/1.5-2 mm)',
             fontsize=10.5, x=0.01, ha='left')
fig.tight_layout()
fig.savefig(f'{D}/kernel_param2.png', dpi=125)
print(f'wrote {D}/kernel_param2.png')
