"""Figure: projection strength of a thin vessel on a static plane, field simulation against model R and the EHF.

(a) P = 1 - |g(d >= 12 um)| against the depth h of the plane below the vessel, beam centred on the vessel.
(b) P against the beam offset from the vessel axis at h = 75 um.
Solid with filled markers: field simulation (exact shared paths); open markers: model R (deterministic, circular
double-passage rule); dashed: EHF with independent legs (model R's own Gamma).

    python results_retina/plot_projection.py results_retina/projection.png
"""
import os, sys, json; sys.path.insert(0, os.getcwd())
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CASES = [('cap_gauss', 'capillary 6 um, continuum, g = 0.98', '#257de0'),
         ('cap_cellkernel', 'capillary 6 um, cell kernel (g = 0.998)', '#f47230'),
         ('cap_rbc', 'capillary 6 um, discrete cells', '#00b894'),
         ('art30_gauss', 'arteriole 30 um, continuum, g = 0.98', '#6a4ce2')]
P = lambda G, d: np.mean(1 - np.abs(G[..., d >= 12]) / np.abs(G[..., :1]), axis=-1)
fig, ax = plt.subplots(1, 2, figsize=(11, 4.8))
for tag, lab, col in CASES:
    F = np.load(f'results_retina/field_{tag}.npz', allow_pickle=True)
    M = np.load(f'results_retina/modelr_{tag}.npz', allow_pickle=True)
    d, h, xv = F['d'], F['h'], F['xv']
    Pf, Pm, Pe = P(F['G_ex'], d), P(M['G_rule'], d), P(M['G_ind'], d)
    i75 = int(np.argmin(np.abs(h - 75)))
    ax[1].plot(xv, Pf[:, i75], '-o', color=col, lw=1.5, ms=5, label=lab)
    ax[0].plot(h, Pf[0], '-o', color=col, lw=1.5, ms=5)
    if tag == 'cap_rbc':        # model R treats the cells as the cell-kernel continuum: same curves as cap_cellkernel
        continue
    ax[0].plot(h, Pm[0], 'o', mfc='white', mec=col, ms=9, mew=1.2)
    ax[0].plot(h, Pe[0], '--', color=col, lw=1.2)
    ax[1].plot(xv, Pm[:, i75], 'o', mfc='white', mec=col, ms=9, mew=1.2)
    ax[1].plot(xv, Pe[:, i75], '--', color=col, lw=1.2)
ax[1].plot([], [], 'k-o', ms=5, lw=1.5, label='field simulation (exact)')
ax[1].plot([], [], 'o', mfc='white', mec='k', ms=9, label='model R (discrete cells: orange markers)')
ax[1].plot([], [], 'k--', lw=1.2, label='EHF, independent legs')
for a_ in ax:
    a_.set_ylim(0, 1.02); a_.grid(alpha=0.3, lw=0.5)
    for s in ('top', 'right'):
        a_.spines[s].set_visible(False)
ax[0].set_xlabel('depth of the static plane below the vessel, h (um)')
ax[0].set_ylabel('projection strength 1 - |g| at large uT')
ax[0].set_title('(a) beam centred on the vessel', loc='left', fontsize=10)
ax[1].set_xlabel('beam offset from the vessel axis (um); w0 = 8 um')
ax[1].set_title('(b) plane 75 um below the vessel', loc='left', fontsize=10)
hd, lb = ax[1].get_legend_handles_labels()
fig.legend(hd, lb, fontsize=8, frameon=False, loc='lower center', ncol=3)
fig.tight_layout(rect=(0, 0.15, 1, 1))
fig.savefig(sys.argv[1], dpi=150)
print('saved', sys.argv[1])
