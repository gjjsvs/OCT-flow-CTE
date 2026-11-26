"""Compare velocity retrieval for the three PS scenarios (stage C Monte Carlo, Mie, exact kinematics):
global inversion (real-phase-function EHF), layer peeling (same model, smoothness prior), single-scattering (DLS-type) fit."""
import os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator

B = sys.argv[1] if len(sys.argv) > 1 else '.'
C = {'global': '#257de0', 'peel': '#f47230', 'dls': '#00b894', 'true': '#9c9c9c', 'ink': '#2b2b2b', 'ink2': '#6b6b6b'}
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': '#c8c8c8', 'axes.labelcolor': C['ink'], 'xtick.color': C['ink2'],
                     'ytick.color': C['ink2'], 'axes.spines.top': False, 'axes.spines.right': False})
vmax = 5000.0
fig, ax = plt.subplots(2, 3, figsize=(16, 7.8), sharex=True, gridspec_kw=dict(height_ratios=[1.25, 1]))
for c, mus in enumerate((1, 5, 10)):
    g = np.load(os.path.join(B, 'results_invglobal', f'invg_ps{mus}_XM_real.npz'), allow_pickle=True)
    p = np.load(os.path.join(B, 'results_peelreal', f'peel_ps{mus}_XM_real_smooth100.npz'))
    d = np.load(os.path.join(B, 'results_dls', f'dls_ps{mus}.npz'))
    zc = g['zc'] / 1000
    A, E = ax[0, c], ax[1, c]
    zz = np.linspace(0, 2, 401); vt = vmax * (1 - (zz - 1) ** 2) / 1000
    A.plot(zz, vt, color=C['true'], lw=4, alpha=0.45, solid_capstyle='round', label='true profile', zorder=1)
    A.plot(zc, g['v_est'] / 1000, color=C['global'], lw=2, label='global fit (all depths at once)', zorder=3)
    A.plot(p['Z'] / 1000, p['v_est'] / 1000, color=C['peel'], lw=2, ls=(0, (5, 2)), label='layer peeling (smoothness prior)', zorder=3)
    A.plot(d['Z'] / 1000, d['v_est'] / 1000, color=C['dls'], lw=2, marker='o', ms=4, label='single scattering (DLS-type)', zorder=2)
    fz = os.path.join(B, 'results_invglobal', f'invg_ps{mus}_XM_real_z1300.npz')
    if os.path.exists(fz):
        gz = np.load(fz, allow_pickle=True); mz = gz['zc'] <= 1300
        A.plot(gz['zc'][mz] / 1000, gz['v_est'][mz] / 1000, color=C['global'], lw=1.6, ls=(0, (1, 1.5)),
               label='global fit, planes to 1.3 mm only', zorder=3)
        E_extra = (gz['zc'][mz] / 1000, 100 * (gz['v_est'][mz] - gz['v_true'][mz]) / vmax)
    else:
        E_extra = None
    A.set_ylim(0, 8); A.set_title(f'4 µm polystyrene, µs = {mus} /mm', color=C['ink'], fontsize=11, loc='left')
    eg = 100 * (g['v_est'] - g['v_true']) / vmax
    ep = 100 * (p['v_est'] - p['v_true']) / vmax
    ed = 100 * (d['v_est'] - d['v_true']) / vmax
    E.axhspan(-5, 5, color='#000000', alpha=0.04, lw=0)
    E.axhline(0, color='#c8c8c8', lw=1)
    E.plot(zc, eg, color=C['global'], lw=2)
    E.plot(p['Z'] / 1000, ep, color=C['peel'], lw=2, ls=(0, (5, 2)))
    E.plot(d['Z'] / 1000, ed, color=C['dls'], lw=2, marker='o', ms=4)
    if E_extra is not None:
        E.plot(*E_extra, color=C['global'], lw=1.6, ls=(0, (1, 1.5)))
    if mus > 1:
        E.text(1.98 if mus == 5 else 1.3, 330, 'flat top: capped at 200 mm/s\n(search limit)', color=C['ink2'], fontsize=8.5, ha='right', va='top')
    E.set_yscale('symlog', linthresh=10, linscale=1.2)
    E.set_ylim(-60, 5000)
    E.yaxis.set_major_locator(FixedLocator([-50, -10, 0, 10, 100, 1000]))
    E.set_yticklabels(['−50', '−10', '0', '10', '100', '1000'])
    E.set_xlabel('depth z (mm)')
    for a in (A, E):
        a.grid(axis='y', color='#e6e6e6', lw=0.8); a.set_xlim(0, 2)
        if mus * 1.0 > 0 and 10 / mus < 2:     # mus z = 10: beyond it the paraxial model needs a large-angle correction
            a.axvline(10 / mus, color=C['ink2'], lw=1, ls=':')
    if 10 / mus < 2:
        A.text(10 / mus + 0.03, 7.6, 'µs·z = 10', color=C['ink2'], fontsize=9, va='top')
    # direct labels: where the DLS curve leaves the plot
    if mus > 1:
        k = np.argmax(d['v_est'] / 1000 > 8)
        A.annotate('single scattering\nleaves the scale', xy=(d['Z'][k] / 1000, 7.95), xytext=(d['Z'][k] / 1000 + 0.12, 6.6),
                   fontsize=9, color=C['ink'], arrowprops=dict(arrowstyle='-', color=C['ink2'], lw=0.8))
ax[0, 0].set_ylabel('velocity (mm/s)')
ax[1, 0].set_ylabel('error (% of v_max)\nsymmetric log scale')
ax[1, 0].text(1.97, -7.5, 'shaded: ±5%', color=C['ink2'], fontsize=9, ha='right')
h, l = ax[0, 2].get_legend_handles_labels()
fig.legend(h, l, loc='upper center', ncol=5, frameon=False, bbox_to_anchor=(0.5, 0.995), fontsize=10)
fig.suptitle('')
fig.tight_layout(rect=(0, 0, 1, 0.95))
os.makedirs(os.path.join(B, 'results_compare'), exist_ok=True)
fig.savefig(os.path.join(B, 'results_compare', 'compare_methods_ps.png'), dpi=140)

# table
L = ['# Velocity retrieval for the PS scenarios: global fit vs peeling vs single scattering (Claude, 25 Nov 2026)', '',
     'Data: stage C Monte Carlo (Mie, exact kinematics). Global fit and peeling use the paraxial 3D EHF with the Mie phase function;',
     'peeling has a smoothness (curvature) prior of 100 um/s per 80 um step. Single scattering: the same focused-beam model with',
     'no scattering, fitted plane by plane (DLS-type). Error v_est - v_true in % of v_max (5 mm/s).', '',
     '| µs (1/mm) | method | 0.1 mm | 0.3 mm | 0.5 mm | 1.0 mm | 1.5 mm | 1.9 mm |', '|---|---|---|---|---|---|---|---|']
for mus in (1, 5, 10):
    g = np.load(os.path.join(B, 'results_invglobal', f'invg_ps{mus}_XM_real.npz'), allow_pickle=True)
    p = np.load(os.path.join(B, 'results_peelreal', f'peel_ps{mus}_XM_real_smooth100.npz'))
    d = np.load(os.path.join(B, 'results_dls', f'dls_ps{mus}.npz'))
    for name, z, e in (('global fit', g['zc'], 100 * (g['v_est'] - g['v_true']) / vmax),
                       ('peeling', p['Z'], 100 * (p['v_est'] - p['v_true']) / vmax),
                       ('single scattering', d['Z'], 100 * (d['v_est'] - d['v_true']) / vmax)):
        L.append(f'| {mus} | {name} | ' + ' | '.join(f'{np.interp(zz, z, e):+.0f}' for zz in (100, 300, 500, 1000, 1500, 1900)) + ' |')
open(os.path.join(B, 'results_compare', 'SUMMARY_compare_methods.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('\n'.join(L))
