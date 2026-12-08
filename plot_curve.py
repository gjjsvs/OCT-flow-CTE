"""Figure of the whole-curve results (results_cte/curve/curves.png): the curves g(tau) of the correlation transfer at
finite lag against the gated MC and the Gaussian closure on the second moment, and the error of the lag at g = 0.5 per
gate for both. Reads curve_<set>_N<N>.npz of run_cte_curve.py --stage report (sets shallow and deep, those present).

    python plot_curve.py [--profile skewexp] [--N 32]"""
import os, argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from curve_shape_mc import tau_at

RAMP = ['#84b9f3', '#6aabf1', '#519ced', '#338ced', '#257de0', '#2370cd', '#1b64be', '#1757ac', '#0f4a96', '#0e3d7e']   # one hue, light to dark with depth
C1, C2, INK, INK2, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e4e4e4'

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--profile', default='skewexp'); ap.add_argument('--N', type=int, default=32); ap.add_argument('--out', default='results_cte/curve')
    ap.add_argument('--gates', type=float, nargs='+', default=[150, 300, 500, 750, 1100, 1500, 2300])
    a = ap.parse_args()
    D = [np.load(f) for f in (f'{a.out}/curve_{st}_N{a.N}.npz' for st in ('shallow', 'deep')) if os.path.exists(f)]
    plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.6), gridspec_kw=dict(width_ratios=[1.25, 1]))
    # left: curves at a few gates
    key = f'{a.profile}_matched'; sel = [(d, int(np.argmin(abs(d['Z'] - z)))) for z in a.gates for d in D if abs(d['Z'] - z).min() < 1e-6 and key + '/g_mc' in d.files]
    for n, (d, i) in enumerate(sel):
        col = RAMP[min(len(RAMP) - 1, round(n * (len(RAMP) - 1) / max(1, len(sel) - 1)))]; t = d['taus']; g = d[key + '/g'][i]; gm = d[key + '/g_mc'][i]
        q = d[key + '/q'][i] if key + '/q' in d.files else -2 * np.log(g[4]) / t[4] ** 2
        ax[0].plot(1e3 * t, np.exp(-0.5 * q * t ** 2), color=INK2, lw=0.8, ls=(0, (2, 2)), zorder=1)
        ax[0].plot(1e3 * t, g, color=col, lw=2, zorder=2); ax[0].plot(1e3 * t, gm, 'o', ms=4.5, mfc='white', mec=col, mew=1.2, zorder=3)
        j = int(np.argmin(abs(g - 0.5))) if g.min() < 0.5 else len(t) - 1
        ax[0].annotate(f'{d["Z"][i] / 1000:g} mm', (1e3 * t[j], g[j]), xytext=(-4, -3), textcoords='offset points', ha='right', va='top', color=INK, fontsize=8)
    ax[0].plot([], [], color=RAMP[5], lw=2, label='correlation transfer at finite lag'); ax[0].plot([], [], 'o', ms=4.5, mfc='white', mec=RAMP[5], mew=1.2, label='gated MC')
    ax[0].plot([], [], color=INK2, lw=0.8, ls=(0, (2, 2)), label='Gaussian closure on the second moment')
    ax[0].set_xscale('log'); ax[0].set_xlim(8e-3, 0.9); ax[0].set_ylim(0, 1.02); ax[0].set_xlabel('lag (ms) at v_max = 5 mm/s'); ax[0].set_ylabel('g')
    ax[0].set_title(f'Whole curves per gate, profile {a.profile} (labels: gate depth)', loc='left', color=INK, fontsize=10); ax[0].legend(frameon=False, loc='lower left', fontsize=8)
    ax[0].grid(axis='y', color=GRID, lw=0.6)
    # right: error of the lag at g = 0.5 per gate
    for pr, col in (('pois', C1), ('skewexp', C2)):
        key = f'{pr}_matched'; zz = []; ec = []; eg = []
        for d in D:
            if key + '/g_mc' not in d.files: continue
            t = d['taus']
            for i, z in enumerate(d['Z']):
                g = d[key + '/g'][i]; gm = d[key + '/g_mc'][i]; tm = tau_at(np.r_[0.0, t], np.r_[1.0, gm], np.array([0.5]))[0]
                tc = tau_at(np.r_[0.0, t], np.r_[1.0, g], np.array([0.5]))[0]
                q = d[key + '/q'][i] if key + '/q' in d.files else -2 * np.log(g[4]) / t[4] ** 2
                zz.append(z); ec.append(100 * (tc / tm - 1)); eg.append(100 * (np.sqrt(2 * np.log(2) / q) / tm - 1))
        zz = np.array(zz) / 1000; ax[1].plot(zz, eg, color=col, lw=1.2, ls=(0, (4, 2)), marker='s', ms=3.5, mfc='white'); ax[1].plot(zz, ec, color=col, lw=2, marker='o', ms=4, label=pr)
    ax[1].plot([], [], color=INK2, lw=2, marker='o', ms=4, label='solid: correlation transfer'); ax[1].plot([], [], color=INK2, lw=1.2, ls=(0, (4, 2)), marker='s', ms=3.5, mfc='white', label='dashed: Gaussian closure')
    ax[1].axhline(0, color=INK2, lw=0.6); ax[1].set_xlabel('gate depth (mm)'); ax[1].set_ylabel('lag at g = 0.5, model / MC - 1 (%)')
    ax[1].set_title('Error of the half-decay lag per gate', loc='left', color=INK, fontsize=10); ax[1].legend(frameon=False, fontsize=8); ax[1].grid(axis='y', color=GRID, lw=0.6)
    fig.tight_layout(); fig.savefig(f'{a.out}/curves.png', dpi=160); print('saved', f'{a.out}/curves.png')
