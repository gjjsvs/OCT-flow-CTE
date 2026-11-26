"""Blood over the full 2 mm channel (results_mcC_deep, Gegenbauer alpha = 0.49): forward check and global inversion."""
import os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator
B = sys.argv[1] if len(sys.argv) > 1 else '.'
C = {'mc': '#2b2b2b', 'real': '#257de0', 'gauss': '#f47230', 'kin': '#00b894', 'fit1': '#257de0', 'fit2': '#f47230', 'fit3': '#00b894',
     'mis': '#ee7fac', 'true': '#9c9c9c', 'ink': '#2b2b2b', 'ink2': '#6b6b6b'}
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': '#c8c8c8', 'axes.labelcolor': C['ink'], 'xtick.color': C['ink2'],
                     'ytick.color': C['ink2'], 'axes.spines.top': False, 'axes.spines.right': False})
f = np.load(os.path.join(B, 'results_blooddeep', 'fwd_blooddeep.npz'))
Z = f['Z'] / 1000
fig, ax = plt.subplots(1, 2, figsize=(14, 5.2))
A = ax[0]
A.plot(Z, f['XM'], color=C['mc'], lw=2.2, label='Monte Carlo, exact kinematics, GK α = 0.49 (reference)')
A.plot(Z, f['ehf049'], color=C['real'], lw=2, ls=(0, (5, 2)), label='paraxial EHF, real phase function')
A.plot(Z, f['EHFg'], color=C['gauss'], lw=2, ls=(0, (1, 1.5)), label='paraxial EHF, Gaussian kernel (old)')
A.set_yscale('log'); A.set_ylabel('decorrelation rate 1/τ (s⁻¹)'); A.set_xlabel('depth z (mm)'); A.set_xlim(0, 2)
A.set_title('Forward model: rate at the 1/e crossing', loc='left', fontsize=11, color=C['ink'])
A.legend(frameon=False, fontsize=9, loc='lower right'); A.grid(color='#e6e6e6', lw=0.8)
R = ax[1]
R.axhspan(0.95, 1.05, color='#000000', alpha=0.04, lw=0)
R.axhline(1, color='#c8c8c8', lw=1)
R.plot(Z, f['XM'] / f['ehf049'], color=C['real'], lw=2, label='MC / EHF with real phase function')
R.plot(Z, f['XG'] / f['P'], color=C['kin'], lw=2, ls=(0, (5, 2)), label='kinematics alone (Gaussian kernel): exact / paraxial MC')
R.plot(Z, f['XM'] / f['EHFg'], color=C['gauss'], lw=2, ls=(0, (1, 1.5)), label='MC / EHF with Gaussian kernel')
R.set_ylim(0.2, 1.5); R.set_xlim(0, 2); R.set_xlabel('depth z (mm)'); R.set_ylabel('rate ratio')
R.set_title('What the paraxial model misses', loc='left', fontsize=11, color=C['ink'])
R.legend(frameon=False, fontsize=9, loc='upper left'); R.grid(color='#e6e6e6', lw=0.8)
R.text(1.98, 0.905, 'shaded: ±5%', color=C['ink2'], fontsize=9, ha='right')
for a in ax:
    t = a.secondary_xaxis('top', functions=(lambda z: 35 * z, lambda m: m / 35)); t.set_xlabel('µs·z', color=C['ink2']); t.tick_params(colors=C['ink2'])
fig.tight_layout(); fig.savefig(os.path.join(B, 'results_blooddeep', 'blooddeep_forward.png'), dpi=140)

# inversion
fits = [('results_blooddeep_s1/invg_blood_XM_real_results_mcC_deep_0.49_z600.npz', 'fitted to 0.6 mm (planes every 20 µm)', C['fit1'], '-'),
        ('results_blooddeep_s1/invg_blood_XM_real_results_mcC_deep_0.49_z1000.npz', 'fitted to 1.0 mm (planes every 40 µm)', C['fit2'], (0, (5, 2))),
        ('results_blooddeep_s1/invg_blood_XM_real_results_mcC_deep_0.49.npz', 'fitted to 2 mm (planes every 40 µm)', C['fit3'], (0, (1, 1.5))),
        ('results_invglobal_blooddeep/invg_blood_XM_real_results_mcC_deep.npz', 'fitted to 2 mm, model assumes α = 1 (mismatch)', C['mis'], (0, (3, 1, 1, 1)))]
fig, ax = plt.subplots(2, 1, figsize=(10, 7.6), sharex=True, gridspec_kw=dict(height_ratios=[1.3, 1]))
A, E = ax
zz = np.linspace(0, 2, 401)
A.plot(zz, 5 * (1 - (zz - 1) ** 2), color=C['true'], lw=4, alpha=0.45, label='true profile')
E.axhspan(-5, 5, color='#000000', alpha=0.04, lw=0); E.axhline(0, color='#c8c8c8', lw=1)
for fn, lab, col, ls in fits:
    p = os.path.join(B, fn)
    if not os.path.exists(p):
        continue
    r = np.load(p, allow_pickle=True); m = r['zc'] <= r['Z'].max() + 1e-9
    A.plot(r['zc'][m] / 1000, r['v_est'][m] / 1000, color=col, lw=2, ls=ls, label=lab)
    E.plot(r['zc'][m] / 1000, 100 * (r['v_est'][m] - r['v_true'][m]) / 5000, color=col, lw=2, ls=ls)
A.set_ylim(0, 8); A.set_ylabel('velocity (mm/s)'); A.legend(frameon=False, fontsize=9, loc='upper right'); A.grid(color='#e6e6e6', lw=0.8)
A.set_title('Blood (µs = 35 /mm, Gegenbauer α = 0.49) across the 2 mm channel: global inversion with the real-phase-function EHF',
            loc='left', fontsize=11, color=C['ink'])
E.set_ylim(-60, 100); E.set_ylabel('error (% of v_max)'); E.set_xlabel('depth z (mm)'); E.grid(color='#e6e6e6', lw=0.8); E.set_xlim(0, 2)
E.text(1.98, 6.5, 'shaded: ±5%', color=C['ink2'], fontsize=9, ha='right')
t = A.secondary_xaxis('top', functions=(lambda z: 35 * z, lambda m: m / 35)); t.set_xlabel('µs·z', color=C['ink2']); t.tick_params(colors=C['ink2'])
fig.tight_layout(); fig.savefig(os.path.join(B, 'results_blooddeep', 'blooddeep_inversion.png'), dpi=140)
