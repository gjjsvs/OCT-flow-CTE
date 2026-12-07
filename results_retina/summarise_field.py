"""Summary tables of the thin-vessel field runs (retina_field.py): projection strength and displacement scale.

Projection strength P = 1 - |g| at large displacement (mean over d >= dmin, default 12 um), for the exact shared-path
signal, the EHF's independent legs and the Gaussian rule; d_half = displacement at which 1 - |g| reaches half of the
exact plateau (linear interpolation).

    python results_retina/summarise_field.py results_retina/SUMMARY_field_tables.md results_retina/field_cap_gauss ...
"""
import os, sys, json; sys.path.insert(0, os.getcwd())
import numpy as np

out = sys.argv[1]; runs = sys.argv[2:]
dmin = 12.0
o = open(out, 'w', encoding='utf-8')
o.write('# Thin vessel over a static plane: field-simulation tables\n\nProduced by summarise_field.py from retina_field.py '
        'runs. P = 1 - |g| averaged over displacements d >= 12 um (the projection strength); exact = shared paths, '
        'EHF = independent legs (integral of Gamma^2), rule = 2 Gamma^2 + |Pi|^2 - 2|c|^4, circ = the circular rule 2 Gamma^2 - |c|^4 (no Pi). d_half = displacement at '
        'which the exact 1 - |g| reaches half its plateau.\n\n')
for r in runs:
    R = np.load(r + '.npz', allow_pickle=True); A = json.loads(str(R['args']))
    d, h, xv = R['d'], R['h'], R['xv']
    big = d >= dmin
    desc = (f"{A['screen']} screen, a = {A['a']:g} um" + (f", mus = {A['mus']:g}/mm, kernel {A['kernel']}" + (f" (g = {A['g']:g})" if A['kernel'] == 'gauss' else '')
            if A['screen'] == 'gauss' else f", cells phi0 = {A['phi0']:g} rad, s = {A['s']:g} um, m = {A['m']:g}, lam = {A['lam']:.4f}/um")
            + f"; w0 = {A['w0']:g} um, focus {A['zf']:g} um below the vessel, {A['nreal']} realisations")
    o.write(f'## {os.path.basename(r)}\n\n{desc}. Max power share in the outer window band: {R["edge_frac"].max():.1e}.\n\n')
    o.write('| x_v (um) | h (um) | P exact | P EHF | P rule | P circ | P EHF / P exact | d_half exact (um) | power exact / EHF |\n'
            '|---|---|---|---|---|---|---|---|---|\n')
    for iv, v in enumerate(xv):
        for ih, hh in enumerate(h):
            GG = {kk: R[kk][iv, ih] for kk in ('G_ex', 'G_ind', 'G_rule')}
            GG['G_circ'] = 2 * R['G_ind'][iv, ih] - R['G_bal'][iv, ih]
            g = {kk: np.abs(G) / abs(G[0]) for kk, G in GG.items()}
            P = {kk: float(np.mean(1 - g[kk][big])) for kk in g}
            Dx = 1 - g['G_ex']
            dh = float(np.interp(0.5 * P['G_ex'], Dx[: np.argmax(Dx) + 1], d[: np.argmax(Dx) + 1])) if P['G_ex'] > 0.01 else np.nan
            ratio = P['G_ind'] / P['G_ex'] if P['G_ex'] > 0.005 else np.nan
            o.write(f"| {v:g} | {hh:g} | {P['G_ex']:.3f} | {P['G_ind']:.3f} | {P['G_rule']:.3f} | {P['G_circ']:.3f} | {ratio:.2f} | "
                    f"{dh:.1f} | {abs(R['G_ex'][iv, ih, 0] / R['G_ind'][iv, ih, 0]):.2f} |\n")
    o.write('\n')
o.close()
print('done')
