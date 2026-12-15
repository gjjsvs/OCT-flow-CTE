"""Static scattering tissue around a thin vessel: projection strength without tissue, with tissue below the vessel
(vessel on top, as a pial vessel on cortex) and with tissue above and below (vascular layer inside the tissue, as in
the retina). Table (markdown) and figure from the runs of run_field_tissue.sh / run_modelr_tissue.sh (tissue
Henyey-Greenstein g 0.9, mus 10/mm: strongly scattering, a placeholder) and run_tissue_retina.sh (g 0.97, mus 2.3/mm,
above and below: retina-like, after Hammer et al. 1995).

P = 1 - |g| on the plateau: mean over the two largest displacements (48 and 64 um). d_half = displacement at which
the exact 1 - |g| reaches half of P. Field = exact shared-path simulation; model R = circular double-passage rule;
with Pi = the rule with the static screens' non-circular term (retina_model_r.py); EHF = independent legs.
Lateral profiles (panels b, d; second table): model R with Pi at beam offsets every 2 um (run_modelr_lateral.sh).

    python results_retina/tissue_compare.py results_retina/tissue_compare
    python results_retina/tissue_compare.py results_retina/tissue_compare_cortex cortex

The second form (15 Dec 2026) takes the cortex-like runs of run_tissue_cortex.sh (g 0.90, mus 7.0/mm: native human grey
matter after Yaroslavsky et al. 2002, interpolated to 840 nm) in place of the 10/mm placeholder.
"""
import os, sys, json; sys.path.insert(0, os.getcwd())
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = sys.argv[1]
CORTEX = len(sys.argv) > 2 and sys.argv[2] == 'cortex'
GEO = [('notis', 'no tissue', '#257de0'), ('below', 'below, 10/mm, g 0.9', '#f47230'), ('sand', 'above and below, 10/mm, g 0.9', '#00b894'),
       ('ret', 'above and below, 2.3/mm, g 0.97', '#6a4ce2')]
if CORTEX:
    GEO = [GEO[0], ('cxb', 'below, 7/mm, g 0.9', '#f47230'), ('cxs', 'above and below, 7/mm, g 0.9', '#00b894'), GEO[3]]
STRONG = ('7/mm, g 0.90: grey matter after Yaroslavsky et al. 2002' if CORTEX else '10/mm, g 0.9: strongly scattering, a placeholder')
VES = [('cap', 'capillary 6 um'), ('art30', 'arteriole 30 um')]


def load(v, geo):
    M = np.load(f'results_retina/modelr_{v}_gk170_{geo}.npz', allow_pickle=True)
    F = np.load('results_retina/field_' + v + '_gk170' + ('' if geo == 'notis' else '_' + geo) + '.npz', allow_pickle=True)
    return F, M


def plateau(G):
    D = 1 - np.abs(G) / np.abs(G[..., :1])
    return D, D[..., -2:].mean(axis=-1)


def dhalf(Dx, d, P):
    if P < 0.01:
        return np.nan
    i = np.argmax(Dx >= 0.5 * P)
    return float(np.interp(0.5 * P, Dx[:i + 1], d[:i + 1]))


A0 = json.loads(str(load('cap', 'sand')[0]['args']))
o = open(out + '.md', 'w', encoding='utf-8')
o.write(f"# Static scattering tissue around a thin vessel ({A0['lam0'] * 1e3:.0f} nm)\n\nProduced by tissue_compare.py. Blood: "
        f"Gegenbauer kernel alpha {A0['alpha']:g}, mus {A0['mus']:g}/mm, mean cosine {A0['g']:g}. Tissue: Henyey-Greenstein, cut at "
        f"{A0['tis_thc']:g} deg, with mus and mean cosine g as named per geometry ({STRONG}; "
        f"2.3/mm, g 0.97: retina-like); 'below' = between "
        f"the vessel and the plane, 'above and below' = also a {A0['tis_ta']:g} um layer above the vessel. w0 = {A0['w0']:g} um, focus "
        'at the vessel. P = 1 - |g| on the plateau (mean over the two largest displacements); d_half = displacement at which '
        'the field 1 - |g| reaches P / 2. Field = exact shared-path simulation (400 realisations); model R = circular '
        "double-passage rule; with Pi = with the static screens' non-circular term; EHF = independent legs. A dash: no field "
        'run at that beam offset.\n\n')
for v, vl in VES:
    o.write(f'## {vl}\n\n| geometry | x_v (um) | h (um) | P field | P model R | P model R with Pi | P EHF | d_half (um) | '
            'max abs dg, model R - field | max abs dg with Pi |\n|---|---|---|---|---|---|---|---|---|---|\n')
    for geo, gl, _ in GEO:
        F, M = load(v, geo)
        d, h = M['d'], M['h']; fxv = list(F['xv'])
        for iv, xv in enumerate(M['xv']):
            Dm, Pm = plateau(M['G_rule'][iv]); _, Pe = plateau(M['G_ind'][iv])
            Dp, Pp = plateau(M['G_pi'][iv]) if 'G_pi' in M.files else (Dm, Pm)
            if xv in fxv:
                Df, Pf = plateau(F['G_ex'][fxv.index(xv)])
            for ih, hh in enumerate(h):
                if xv in fxv:
                    o.write(f'| {gl} | {xv:g} | {hh:g} | {Pf[ih]:.3f} | {Pm[ih]:.3f} | {Pp[ih]:.3f} | {Pe[ih]:.3f} | '
                            f'{dhalf(Df[ih], d, Pf[ih]):.1f} | {np.max(np.abs(Dm[ih] - Df[ih])):.3f} | {np.max(np.abs(Dp[ih] - Df[ih])):.3f} |\n')
                else:
                    o.write(f'| {gl} | {xv:g} | {hh:g} | - | {Pm[ih]:.3f} | {Pp[ih]:.3f} | {Pe[ih]:.3f} | - | - | - |\n')
    o.write('\n')
o.write('## Lateral profile, model R with Pi (P at beam offset x_v, in um)\n\n')
for v, vl in VES:
    for hsel in (75.0, 250.0):
        Ms = [np.load(f'results_retina/modelr_{v}_gk170_{geo}_lat.npz', allow_pickle=True) for geo, _, _ in GEO]
        ih = int(np.argmin(np.abs(Ms[0]['h'] - hsel)))
        o.write(f'{vl}, plane {hsel:g} um below\n\n| geometry | ' + ' | '.join(f'{x:g}' for x in Ms[0]['xv']) + ' |\n|---|'
                + '---|' * len(Ms[0]['xv']) + '\n')
        for (geo, gl, _), M in zip(GEO, Ms):
            _, P = plateau(M['G_pi'] if 'G_pi' in M.files else M['G_rule'])
            o.write(f'| {gl} | ' + ' | '.join(f'{x:.4f}' if x < 0.1 else f'{x:.3f}' for x in P[:, ih]) + ' |\n')
        o.write('\n')
o.close()

fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
for row, (v, vl) in enumerate(VES):
    for geo, gl, col in GEO:
        F, M = load(v, geo)
        d, h = M['d'], M['h']; fxv = list(F['xv']); mxv = list(M['xv'])
        _, Pm = plateau(M['G_pi'] if 'G_pi' in M.files else M['G_rule'])         # (nxv, nh)
        _, Pf = plateau(F['G_ex'])
        ax[row, 0].plot(h, Pf[fxv.index(0.0)], '-o', color=col, lw=1.5, ms=5, label=gl)
        ax[row, 0].plot(h, Pm[mxv.index(0.0)], 'o', mfc='white', mec=col, ms=9, mew=1.2)
        i75 = int(np.argmin(np.abs(h - 75)))
        ML = np.load(f'results_retina/modelr_{v}_gk170_{geo}_lat.npz', allow_pickle=True)
        _, PL = plateau(ML['G_pi'] if 'G_pi' in ML.files else ML['G_rule'])
        ax[row, 1].plot(ML['xv'], np.maximum(PL[:, i75], 1e-6), '-', color=col, lw=1.5)
        xs = [x for x in fxv if x in mxv or geo == 'notis']
        ax[row, 1].plot(xs, [max(Pf[fxv.index(x), i75], 1e-6) for x in xs], 'o', color=col, ms=5)
    ax[row, 0].set_title(f'({"ac"[row]}) {vl}: beam centred, against depth', loc='left', fontsize=10)
    ax[row, 1].set_title(f'({"bd"[row]}) {vl}: plane 75 um below, against beam offset', loc='left', fontsize=10)
    ax[row, 0].set_xlabel('depth of the static plane below the vessel, h (um)')
    ax[row, 1].set_xlabel('offset of the beam from the vessel axis, x_v (um)')
    ax[row, 1].set_yscale('log'); ax[row, 1].set_ylim(1e-4, 1.5)
    ax[row, 1].axvline(3.0 if v == 'cap' else 15.0, color='0.6', lw=0.8, ls=':')
    ax[row, 1].text((3.0 if v == 'cap' else 15.0) + 0.3, 1.5e-4, 'vessel edge', fontsize=8, color='0.4')
    ax[row, 0].set_ylim(0, 1.02)
    for c in (0, 1):
        ax[row, c].set_ylabel('projection strength 1 - |g| on the plateau')
        ax[row, c].grid(alpha=0.3, lw=0.5)
        for s in ('top', 'right'):
            ax[row, c].spines[s].set_visible(False)
hd, lb = ax[0, 0].get_legend_handles_labels()
hd += [plt.Line2D([], [], color='k', marker='o', ms=5, lw=1.5), plt.Line2D([], [], color='k', marker='o', mfc='white', ms=9, lw=0),
       plt.Line2D([], [], color='k', lw=1.5)]
lb += ['field simulation (exact)', 'model R (a, c)', 'model R (b, d)']
fig.legend(hd, lb, fontsize=8, frameon=False, loc='lower center', ncol=4)
fig.suptitle(f"{A0['lam0'] * 1e3:.0f} nm; blood GK alpha {A0['alpha']:g}, mus {A0['mus']:g}/mm; static tissue (Henyey-Greenstein) below the "
             f"vessel, or {A0['tis_ta']:g} um above and below; w0 = {A0['w0']:g} um", fontsize=10, x=0.01, ha='left')
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig(out + '.png', dpi=150)
print('saved', out + '.md', out + '.png')
