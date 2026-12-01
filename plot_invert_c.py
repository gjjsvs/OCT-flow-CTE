"""Figure and table of plain-EHF and model-C inversions (invert_model_c.py output) (Claude, 30 Nov 2026).

One row per case: (a) v(z) true (ink), plain EHF (grey), model C (blue); (b) error v_est - v_true in % of v_max.
Writes <out>.png and <out>.md (band errors median (rms) and chi2/n of the fit and of the true profile).
Usage: python plot_invert_c.py --cases <name>=<ehf npz>,<C npz>[,<C npz 2>...] ... [--out results_modelC/fits/invert_c]
"""
import os, argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, GRID, REF, BLUE = '#191919', '#666666', '#8c8c8c', '#1b64be'
COLS = [REF, BLUE, '#84b9f3', '#0e3d7e']        # plain EHF, model C, further model-C variants (blue steps 250, 700)
p = argparse.ArgumentParser()
p.add_argument('--cases', nargs='+', required=True)
p.add_argument('--out', default='results_modelC/fits/invert_c')
p.add_argument('--zmax', type=float, default=None, help='plot depth limit in um (default: each fit to its own gate depth)')
p.add_argument('--elim', type=float, default=40.0, help='error axis limit in % of v_max')
a = p.parse_args()
fig, ax = plt.subplots(len(a.cases), 2, figsize=(11, 3.4 * len(a.cases)), squeeze=False)
L = ['# Inversions: plain EHF vs model C\n', 'Error v_est - v_true in % of v_max, median (rms) per depth band; chi2/n of the fit '
     '(true profile in brackets: same data, the model evaluated at the true profile).\n',
     '| case | model | chi2/n (true) | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm |', '|---|---|---|---|---|---|---|']
for r, spec in enumerate(a.cases):
    name, files = spec.split('=')
    x0, x1 = ax[r]
    first = True
    for f, col in zip(files.split(','), COLS):
        lab = 'plain EHF'
        if not os.path.exists(f):
            continue
        o = np.load(f, allow_pickle=True)
        zc, ve, vt, vmax = o['zc'], o['v_est'], o['v_true'], float(o['vmax'])
        zf = float(o['zfit']); m = zc <= (zf if a.zmax is None else min(zf, a.zmax))
        if first:
            x0.plot(zc[m], vt[m] / 1000, color=INK, lw=1.4, label='true')
            first = False
        if str(o['model']) == 'C':
            lab = (f'model C, theta_c {float(o["thc"]):g} deg' + (' + lobe' if bool(o['lobe']) else '')
                   + (' (generic start)' if str(o['start']) == 'None' else '') + f', gates to {zf / 1000:g} mm')
        x0.plot(zc[m], ve[m] / 1000, color=col, lw=1.8, label=lab)
        x1.plot(zc[m], 100 * (ve[m] - vt[m]) / vmax, color=col, lw=1.8, label=lab)
        n = float(o['n'])
        b = o['bands']
        L.append(f'| {name} | {lab} | {float(o["chi2"]) / n:.2f} ({float(o["chi2_true"]) / n:.2f}) | '
                 + ' | '.join('-' if not np.isfinite(bb[0]) else f'{bb[0]:+.1f} ({bb[1]:.1f})' for bb in b) + ' |')
    x0.set_ylabel('v (mm/s)'); x1.set_ylabel('error (% of v_max)')
    x1.axhline(0, color=GRID, lw=0.8)
    for x, ttl in ((x0, 'profile'), (x1, 'error')):
        x.set_title(f'{name}: {ttl}', loc='left', fontsize=10)
        x.set_xlabel('depth z (um)'); x.grid(alpha=0.25, lw=0.6)
        for sp in ('top', 'right'):
            x.spines[sp].set_visible(False)
    x1.set_ylim(-a.elim, a.elim)
    if r == 0:
        x0.legend(fontsize=8, frameon=False)
fig.tight_layout()
os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
fig.savefig(a.out + '.png', dpi=130)
open(a.out + '.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('wrote', a.out + '.png', a.out + '.md')
