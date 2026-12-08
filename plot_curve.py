"""Figure of the whole-curve results (results_cte/curve/curves.png): the curves g(tau) of the correlation transfer at
finite lag against the gated MC and the Gaussian closure on the second moment; the error of the half-decay lag per
gate of both; the error of the correlation transfer's lags at three levels. Reads curve_<set>_N<N>.npz of
run_cte_curve.py --stage report (sets shallow and deep, those present); the second moment is the curve file's own
where stored, else the CTE kernel's at the named profile.

    python plot_curve.py [--profile skewexp] [--N 32]"""
import os, argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from curve_shape_mc import tau_at

RAMP = ['#84b9f3', '#519ced', '#257de0', '#1b64be', '#0f4a96', '#0e3d7e']                                # one hue, light to dark with depth
C1, C2, INK, INK2, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e4e4e4'


def kernel_q(out, pr, NS=48, ND=32, w=31.5):
    """<Omega^2> per gate of the CTE kernel at a named profile (matched backdrop): dict gate -> q."""
    from cte_kernel import shear_coef, quad
    from run_cte_beam import vprime
    st = shear_coef(lambda z: vprime(z, pr))[0]; q = {}
    for f, n in ((f'{out}/../kernel/gates_shallow_N{NS}_w{w:g}.npz', 'matched900'), (f'{out}/../kernel/gates_deep_N{ND}_w{w:g}.npz', 'matched2000')):
        g = np.load(f); q.update({float(z): float(x) for z, x in zip(g['Z'], quad(g[n + '/K'], st) / g[n + '/G0'])})
    return q


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--profile', default='skewexp'); ap.add_argument('--N', type=int, default=32); ap.add_argument('--out', default='results_cte/curve')
    ap.add_argument('--gates', type=float, nargs='+', default=[150, 250, 400, 600, 900, 2300])
    a = ap.parse_args()
    D = [np.load(f) for f in (f'{a.out}/curve_{st}_N{a.N}.npz' for st in ('shallow', 'deep')) if os.path.exists(f)]
    QK = {pr: kernel_q(a.out, pr) for pr in {'pois', 'skewexp', a.profile}}
    qof = lambda d, pr, i: float(d[f'{pr}_matched/q'][i]) if f'{pr}_matched/q' in d.files else QK[pr][float(d['Z'][i])]
    plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6), gridspec_kw=dict(width_ratios=[1.25, 1, 1]))
    # (a) curves at a few gates
    key = f'{a.profile}_matched'; sel = [(d, int(np.argmin(abs(d['Z'] - z)))) for z in a.gates for d in D if abs(d['Z'] - z).min() < 1e-6 and key + '/g_mc' in d.files]
    for n, (d, i) in enumerate(sel):
        col = RAMP[min(len(RAMP) - 1, round(n * (len(RAMP) - 1) / max(1, len(sel) - 1)))]; t = d['taus']; g = d[key + '/g'][i]; gm = d[key + '/g_mc'][i]; q = qof(d, a.profile, i)
        tf = np.geomspace(t[0], t[-1], 200); ax[0].plot(1e3 * tf, np.exp(-0.5 * q * tf ** 2), color=INK2, lw=0.8, ls=(0, (2, 2)), zorder=1)
        ax[0].plot(1e3 * t, g, color=col, lw=2, zorder=2); ax[0].plot(1e3 * t, gm, 'o', ms=4.5, mfc='white', mec=col, mew=1.2, zorder=3)
        lev = 0.93 - 0.80 * n / max(1, len(sel) - 1); tl = tau_at(np.r_[0.0, t], np.r_[1.0, g], np.array([lev]))[0]      # labels on a diagonal: no collisions
        if not np.isfinite(tl): tl, lev = t[-1], g[-1]
        ax[0].annotate(f'{d["Z"][i] / 1000:g} mm', (1e3 * tl, lev), xytext=(5, 2), textcoords='offset points', ha='left', va='bottom', color=INK, fontsize=8, zorder=5,
                       bbox=dict(fc='white', ec='none', pad=0.6, alpha=0.85))
    ax[0].plot([], [], color=RAMP[3], lw=2, label='correlation transfer at finite lag'); ax[0].plot([], [], 'o', ms=4.5, mfc='white', mec=RAMP[3], mew=1.2, label='gated MC')
    ax[0].plot([], [], color=INK2, lw=0.8, ls=(0, (2, 2)), label='Gaussian closure on the second moment')
    ax[0].set_xscale('log'); ax[0].set_xlim(8e-3, 1.1); ax[0].set_ylim(0, 1.03); ax[0].set_xlabel('lag (ms) at v_max = 5 mm/s'); ax[0].set_ylabel('g')
    ax[0].set_title(f'Whole curves per gate, profile {a.profile} (labels: gate depth)', loc='left', color=INK, fontsize=10); ax[0].legend(frameon=False, loc='lower left', fontsize=8)
    ax[0].grid(axis='y', color=GRID, lw=0.6)
    # (b) error of the half-decay lag per gate, both models; (c) the correlation transfer alone at three levels
    LV = np.array([0.9, 0.5, 0.1]); LS = ['-', (0, (5, 2)), (0, (1, 1.5))]
    for pr, col in (('pois', C1), ('skewexp', C2)):
        key = f'{pr}_matched'; zz = []; ec = []; eg = []
        for d in D:
            if key + '/g_mc' not in d.files: continue
            t = d['taus']
            for i, z in enumerate(d['Z']):
                tm = tau_at(np.r_[0.0, t], np.r_[1.0, d[key + '/g_mc'][i]], LV); tc = tau_at(np.r_[0.0, t], np.r_[1.0, d[key + '/g'][i]], LV)
                zz.append(z); ec.append(100 * (tc / tm - 1)); eg.append(100 * (np.sqrt(2 * np.log(2) / qof(d, pr, i)) / tm[1] - 1))
        zz = np.array(zz) / 1000; ec = np.array(ec); eg = np.array(eg); ok = np.isfinite(ec[:, 1])
        ax[1].plot(zz[ok], eg[ok], color=col, lw=1.2, ls=(0, (4, 2)), marker='s', ms=3.5, mfc='white'); ax[1].plot(zz[ok], ec[ok, 1], color=col, lw=2, marker='o', ms=3.5, label=pr)
        for j in range(3):
            okj = np.isfinite(ec[:, j]); ax[2].plot(zz[okj], ec[okj, j], color=col, lw=1.6, ls=LS[j])
    ax[1].plot([], [], color=INK2, lw=2, marker='o', ms=3.5, label='solid: correlation transfer'); ax[1].plot([], [], color=INK2, lw=1.2, ls=(0, (4, 2)), marker='s', ms=3.5, mfc='white', label='dashed: Gaussian closure')
    ax[1].axhline(0, color=INK2, lw=0.6); ax[1].set_xlabel('gate depth (mm)'); ax[1].set_ylabel('lag at g = 0.5, model / MC - 1 (%)')
    ax[1].set_title('Half-decay lag: both models', loc='left', color=INK, fontsize=10); ax[1].legend(frameon=False, fontsize=8); ax[1].grid(axis='y', color=GRID, lw=0.6)
    for pr, col in (('pois', C1), ('skewexp', C2)): ax[2].plot([], [], color=col, lw=1.6, label=pr)
    for j in range(3): ax[2].plot([], [], color=INK2, lw=1.6, ls=LS[j], label=f'g = {LV[j]:g}')
    ax[2].axhline(0, color=INK2, lw=0.6); ax[2].set_ylim(-3.5, 2.5); ax[2].set_xlabel('gate depth (mm)'); ax[2].set_ylabel('lag at level g, CTE / MC - 1 (%)')
    ax[2].set_title('Correlation transfer alone, three levels', loc='left', color=INK, fontsize=10); ax[2].legend(frameon=False, fontsize=8, ncol=2); ax[2].grid(axis='y', color=GRID, lw=0.6)
    fig.tight_layout(); fig.savefig(f'{a.out}/curves.png', dpi=160); print('saved', f'{a.out}/curves.png')
