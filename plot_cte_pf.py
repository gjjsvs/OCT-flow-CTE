"""Figure of compare_cte_pf.py: GK alpha 1.7 against 0.49 per gate, and the 5 um PS media against the gated MC (Claude, 9 Dec 2026).
-> results_cte/pf/pf.png (from pf_alpha_fine.npz, pf_ps.npz)"""
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

BLUE, ORANGE, INK, GREY = '#257de0', '#f47230', '#191919', '#666666'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': GREY, 'axes.labelcolor': INK, 'xtick.color': GREY, 'ytick.color': GREY, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.color': '#e6e6e6', 'grid.linewidth': 0.6, 'legend.frameon': False})
A = np.load('results_cte/pf/pf_alpha_fine.npz'); P = np.load('results_cte/pf/pf_ps.npz')
fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(13.5, 4.1))
a1.plot(A['Z'], A['rq_pois'], color=BLUE, lw=2, label='Poiseuille'); a1.plot(A['Z'], A['rq_skewexp'], color=ORANGE, lw=2, label='skewexp')
a1.axhline(0.744, color=GREY, lw=1, ls=(0, (4, 2))); a1.text(2280, 0.78, 'diffusive scaling (1 - g2) ratio, 0.74', color=GREY, ha='right', fontsize=8)
a1.axhline(1.0, color=GREY, lw=0.8); a1.axvline(2000, color=GREY, lw=0.8, ls=':'); a1.text(2010, 2.7, 'wall', color=GREY, fontsize=8)
a1.set_ylim(0.6, 3.0); a1.set_ylabel(r'$\langle\Omega^2\rangle$ at alpha 1.7 / at alpha 0.49'); a1.legend(fontsize=8, loc='upper center')
a1.set_title('Blood, GK alpha 1.7 against 0.49: Doppler second moment', loc='left', color=INK, fontsize=9.5)
a2.semilogy(A['Z'], A['rG0'], color=INK, lw=2); a2.axhline(0.128, color=GREY, lw=1, ls=(0, (4, 2))); a2.text(2280, 0.135, 'ratio of p(180 deg), 0.128', color=GREY, ha='right', fontsize=8)
a2.axvline(2000, color=GREY, lw=0.8, ls=':'); a2.set_ylim(0.07, 1.2); a2.set_ylabel('gate signal G(Z, 0) at alpha 1.7 / at alpha 0.49')
a2.set_title('... and the signal per gate', loc='left', color=INK, fontsize=9.5)
for mu, col in ((10, BLUE), (5, ORANGE)):
    if f'mu{mu}/Z' not in P.files: continue
    Z, e, se = P[f'mu{mu}/Z'], P[f'mu{mu}/err'], P[f'mu{mu}/se']
    a3.fill_between(Z, -2 * se, 2 * se, color=col, alpha=0.13, lw=0); a3.plot(Z, e, color=col, lw=2, label=f'{mu} /mm')
a3.axhline(0.0, color=GREY, lw=0.8); a3.set_ylim(-3, 3); a3.set_ylabel(r'$\langle\Omega^2\rangle$: transfer model / gated MC - 1 (%)'); a3.legend(fontsize=8, loc='lower right', title='mu_s (band: 2 s.e. of the MC)', title_fontsize=8)
a3.set_title('5 um PS spheres: model against the gated MC', loc='left', color=INK, fontsize=9.5)
for a in (a1, a2, a3): a.set_xlabel('gate depth Z_g (um)'); a.set_xlim(100, 2300 if a is not a3 else 1950)
fig.tight_layout(); fig.savefig('results_cte/pf/pf.png', dpi=170); print('saved results_cte/pf/pf.png')
