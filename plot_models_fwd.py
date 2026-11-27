"""Forward comparison of the large-angle candidates against the gated MC (Claude, 26 Nov 2026).

One row per medium: (a) 1/e decorrelation rate vs gate depth Z_g, (b) OCT signal G(Z_g, 0) vs Z_g (all models scaled
by ONE factor, gated MC / plain EHF averaged over 100-200 um), (c) rate ratio model / gated MC.
Models: plain EHF (real phase function, Z = Z_g), A (EHF + path delay), B (A with b_<60 + 2 and 3 wide events);
C when results_modelC exists. Reference: gated MC in --ref (results_mcG: paths capped at 4 mm, far end of the channel
under-sampled for blood and PS 10; use results_mcG12 when available).
Usage: python plot_models_fwd.py [--ref results_mcG12] [--media ps5 ps10 blood]
"""
import os, argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ehf_core import rate

# categorical slots 1-4 of the dataviz reference palette (validated set); reference MC in text-primary ink
COL = dict(mc='#191919', ehf='#257de0', A='#f47230', B='#00b894', C='#f2a600')
LAB = dict(mc='gated MC', ehf='plain EHF', A='model A (path delay)', B='model B (wide events)', C='model C (CTE)')

p = argparse.ArgumentParser()
p.add_argument('--ref', default='results_mcG')
p.add_argument('--suffix', default='', help="file tag after the medium, e.g. _zg6000_cap15 for results_mcG12")
p.add_argument('--media', nargs='+', default=['ps5', 'ps10', 'blood'])
p.add_argument('--out', default='results_models/models_forward')
a = p.parse_args()
os.makedirs(os.path.dirname(a.out), exist_ok=True)

TITLE = dict(ps5='PS 4 um, 5/mm', ps10='PS 4 um, 10/mm', blood='blood (GK 0.49), 35/mm')
fig, ax = plt.subplots(len(a.media), 3, figsize=(15, 3.9 * len(a.media)), squeeze=False)
L = [f'# Forward comparison of the large-angle candidates\n\nReference: gated MC in {a.ref}. Rates 1/e (1/s); '
     'ratios model / MC.\n']
for r, m in enumerate(a.media):
    o = np.load(os.path.join(a.ref, f'mcC_GX_{m}{a.suffix}.npz'), allow_pickle=True)
    Zm, taus = o['Z'], o['taus']; Gm = o['G']
    sel = Zm <= 2000
    Zm, Gm = Zm[sel], Gm[sel]
    rm = rate(np.abs(Gm) / np.abs(Gm[:, :1]), taus)
    curves = {}
    fa = f'results_modelA/modelA_{m}.npz'; fb = f'results_modelB/modelB_{m}.npz'; fc = f'results_modelC/modelC_{m}.npz'
    if os.path.exists(fa):
        A = np.load(fa)
        curves['ehf'] = (A['Zg'], A['Gehf_real']); curves['A'] = (A['Zg'], A['G_real'])
    if os.path.exists(fb):
        B = np.load(fb)
        curves['B'] = (B['Zg'], B['G'])
        if 'ehf' not in curves:
            curves['ehf'] = (B['Zg'], B['Gehf'])
    if os.path.exists(fc):
        Cc = np.load(fc); curves['C'] = (Cc['Zg'], Cc['G'])
    # one power scale for all models: MC / EHF over 100-200 um
    if 'ehf' in curves:
        Ze, Ge = curves['ehf']; s = (Zm >= 100) & (Zm <= 200)
        scale = np.median(np.real(o['P0'][sel][s]) / np.interp(Zm[s], Ze, Ge[:, 0]))
    else:
        scale = 1.0
    x0, x1, x2 = ax[r]
    x0.semilogy(Zm, rm, color=COL['mc'], lw=2.2, label=LAB['mc'])
    x1.semilogy(Zm, np.real(o['P0'][sel]), color=COL['mc'], lw=2.2, label=LAB['mc'])
    rows = []
    for key in ('ehf', 'A', 'B', 'C'):
        if key not in curves:
            continue
        Z, G = curves[key]
        rr = rate(np.abs(G) / np.abs(G[:, :1]), taus)
        x0.semilogy(Z, rr, color=COL[key], lw=1.6, label=LAB[key])
        x1.semilogy(Z, np.abs(G[:, 0]) * scale, color=COL[key], lw=1.6, label=LAB[key])
        rmi = np.interp(Z, Zm, rm)
        x2.plot(Z, rr / rmi, color=COL[key], lw=1.6, label=LAB[key])
        rows.append((key, Z, rr / rmi, np.abs(G[:, 0]) * scale / np.interp(Z, Zm, np.real(o['P0'][sel]))))
    x0.set_ylabel('decorrelation rate (1/s)'); x0.set_title(f'{TITLE.get(m, m)}: rate', loc='left', fontsize=10)
    x1.set_ylabel('OCT signal G(Z_g, 0)'); x1.set_title(f'{TITLE.get(m, m)}: signal (one scale for all models)',
                                                        loc='left', fontsize=10)
    x2.axhline(1, color='#666666', lw=0.8); x2.set_ylim(0.4, 1.6)
    x2.set_ylabel('rate model / gated MC'); x2.set_title(f'{TITLE.get(m, m)}: rate ratio', loc='left', fontsize=10)
    for x in (x0, x1, x2):
        x.set_xlim(0, 2000); x.grid(alpha=0.25, lw=0.6); x.set_xlabel('gate depth Z_g (um)')
        for sp in ('top', 'right'):
            x.spines[sp].set_visible(False)
    if r == 0:
        x0.legend(fontsize=8, frameon=False)
    L.append(f'\n## {m}\n\n| Z_g (um) | ' + ' | '.join(f'rate {k}/MC' for k, *_ in rows) + ' | '
             + ' | '.join(f'power {k}/MC' for k, *_ in rows) + ' |\n|' + '---|' * (1 + 2 * len(rows)))
    for z in (100, 200, 300, 500, 700, 1000, 1300, 1600, 1900):
        vals = [f'{np.interp(z, Z, q):.2f}' for k, Z, q, _ in rows] + [f'{np.interp(z, Z, pw):.2f}' for k, Z, _, pw in rows]
        L.append(f'| {z} | ' + ' | '.join(vals) + ' |')
fig.tight_layout()
fig.savefig(a.out + '.png', dpi=130)
open(a.out + '.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('wrote', a.out + '.png', a.out + '.md')
