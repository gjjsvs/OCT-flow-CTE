"""Figure of the one-kernel test (invert_cte_wide.py): kernel at the true profiles against the gated MC per gate, and the
fitted profiles with the width as an input -> results_cte/wide/wide.png. CPU, seconds."""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = 'results_cte/wide'
CASES = ['pois', 'skew0.8', 'skewexp', 'blunt3', 'pois_static', 'skewexp_static', 'blunt3_static', 'D1000v10']
NAME = {'pois': 'Poiseuille', 'skew0.8': 'skew 0.8', 'skewexp': 'skewexp', 'blunt3': 'blunt3', 'pois_static': 'Poiseuille, blood at rest below',
        'skewexp_static': 'skewexp, blood at rest below', 'blunt3_static': 'blunt3, blood at rest below', 'D1000v10': '1 mm channel, 10 mm/s'}
BLUE, ORANGE, INK, GREY = '#257de0', '#f47230', '#191919', '#666666'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': GREY, 'xtick.color': GREY, 'ytick.color': GREY,
                     'axes.labelcolor': INK, 'text.color': INK})

fig = plt.figure(figsize=(11.5, 8.6)); gs = fig.add_gridspec(2, 4, top=0.56, bottom=0.06, left=0.07, right=0.98, hspace=0.42, wspace=0.3)
ax = fig.add_subplot(fig.add_gridspec(1, 1, top=0.95, bottom=0.71, left=0.07, right=0.98)[0, 0])
ax.axhspan(-1, 1, color='#eef1f5', lw=0); ax.axhline(0, color=GREY, lw=0.6)
for c in CASES:
    d = np.load(f'{OUT}/forward_{c}.npz'); e = 100 * (d['q_model'] / d['q_mc'] - 1)
    hl = {'D1000v10': ORANGE, 'skewexp_static': BLUE}.get(c)
    ax.plot(d['Z'] / 1000, e, color=hl or '#a9b2bd', lw=1.6 if hl else 0.9, zorder=3 if hl else 2, label=NAME[c] if hl else None)
ax.plot([], [], color='#a9b2bd', lw=0.9, label='the six other cases'); ax.axvline(2.0, color=GREY, lw=0.6, ls=':'); ax.text(2.01, 2.15, 'far wall, 2 mm channels', color=GREY, fontsize=8)
ax.set_xlim(0, 3.4); ax.set_ylim(-2.6, 2.6); ax.set_xlabel('gate depth $Z_g$ (mm)'); ax.set_ylabel(r'kernel / MC $-$ 1  (%)')
ax.set_title(r'$\langle\Omega^2\rangle$ of one kernel (3.5 mm blood slab, depth basis) at the true profile against the gated MC; band: $\pm$1 %', loc='left', fontsize=10)
ax.legend(frameon=False, ncol=3, loc='lower left', fontsize=8)
for i, c in enumerate(CASES):
    a = fig.add_subplot(gs[i // 4, i % 4])
    f1 = np.load(f'{OUT}/fit_{c}_mc_off0_lam1.npz'); f2 = np.load(f'{OUT}/fit_{c}_mc_off0_lam1_nk20.npz'); s = 1000.0
    a.plot(f1['z'] / 1000, f1['v_true'] / s, color=INK, lw=2.6, alpha=0.25, label='true')
    a.plot(f1['z'] / 1000, f1['v_est'] / s, color=BLUE, lw=1.3, label='fit, 10 knot intervals')
    a.plot(f2['z'] / 1000, f2['v_est'] / s, color=ORANGE, lw=1.0, ls='--', label='fit, 20 knot intervals')
    a.set_title(NAME[c], loc='left', fontsize=8.5); a.set_xlim(0, float(f1['D']) / 1000); a.set_ylim(0, None)
    if i >= 4: a.set_xlabel('depth z (mm)')
    if i % 4 == 0: a.set_ylabel('v (mm/s)')
    if i == 0: a.legend(frameon=False, fontsize=7.5, loc='lower center')
fig.text(0.07, 0.605, 'Profiles fitted to the MC moments, channel width given (gates 0.1 mm to the wall, or to 0.3 mm below it with blood at rest there)', fontsize=10)
fig.savefig(f'{OUT}/wide.png', dpi=150); print('saved', f'{OUT}/wide.png')
