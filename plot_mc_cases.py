"""Gated MC of the new blood cases against the baseline blood run (Claude, 30 Nov 2026).

One row per case: (a) velocity profile v(z) (case blue, baseline grey), (b) 1/e decorrelation rate vs gate depth Z_g,
(c) OCT power G(Z_g, 0) (absolute MC units, log scale). Writes <out>.png and <out>.md: rate and power ratios case /
baseline at selected depths. Static background check: gates with Z_g < D see only paths that turn above z = D
(path length >= 2 z_m), so there the static case must equal the baseline within MC noise.
Usage: python plot_mc_cases.py [--dir results_mcG12_cases] [--base results_mcG12/mcC_GX_blood_zg6000_cap15.npz]
       [--cases blood_skew0.8_zg6000_cap15 blood_D1000_v10_zg6000_cap15 blood_static_zg6000_cap15] [--zmax 3000]
"""
import os, argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ehf_core import rate
from invert_global import vprof

INK, GRID, REF, BLUE = '#191919', '#666666', '#8c8c8c', '#257de0'
p = argparse.ArgumentParser()
p.add_argument('--dir', default='results_mcG12_cases')
p.add_argument('--base', default='results_mcG12/mcC_GX_blood_zg6000_cap15.npz')
p.add_argument('--cases', nargs='+', default=['blood_skew0.8_zg6000_cap15', 'blood_D1000_v10_zg6000_cap15',
                                              'blood_static_zg6000_cap15'])
p.add_argument('--zmax', type=float, default=3000.0)
p.add_argument('--out', default='results_mcG12_cases/mc_cases')
a = p.parse_args()


def load(fn):
    o = np.load(fn, allow_pickle=True)
    Z, taus, G = o['Z'], o['taus'], o['G']
    s = Z <= a.zmax
    g = np.abs(G[s]) / np.abs(G[s][:, :1])
    D = float(o['Dch']) if 'Dch' in o.files else 2000.0
    vm = float(o['vmax']) if 'vmax' in o.files else 5000.0
    sk = float(o['skew']) if 'skew' in o.files else 0.0
    bot = str(o['bottom']) if 'bottom' in o.files else 'matched'
    return dict(Z=Z[s], r=rate(g, taus), P=np.real(G[s][:, 0]), D=D, vmax=vm, skew=sk, bottom=bot)


B = load(a.base)
rows = [c for c in a.cases if os.path.exists(os.path.join(a.dir, f'mcC_GX_{c}.npz'))]
if not rows:
    raise SystemExit('no case files in ' + a.dir)
fig, ax = plt.subplots(len(rows), 3, figsize=(15, 3.6 * len(rows)), squeeze=False)
ZT = [z for z in (100, 300, 500, 700, 900, 1000, 1300, 1600, 1900, 2200, 2500, 2800) if z <= a.zmax]
L = ['# Gated MC, new blood cases against the baseline\n',
     f'Baseline {a.base} (D = 2 mm, Poiseuille v_max 5 mm/s, matched backdrop). Ratios case / baseline.\n']
zz = np.linspace(0, a.zmax, 1201)
for r, c in enumerate(rows):
    C = load(os.path.join(a.dir, f'mcC_GX_{c}.npz'))
    x0, x1, x2 = ax[r]
    lab = (f'D {C["D"] / 1000:g} mm, v_max {C["vmax"] / 1000:g} mm/s' + (f', skew {C["skew"]:g}' if C['skew'] else '')
           + f', backdrop {C["bottom"]}')
    x0.plot(zz, vprof(zz, 2000.0, 5000.0) / 1000, color=REF, lw=1.4, label='baseline')
    x0.plot(zz, vprof(zz, C['D'], C['vmax'], C['skew']) / 1000, color=BLUE, lw=1.8, label='case')
    x1.plot(B['Z'], B['r'], color=REF, lw=1.4, label='baseline')
    x1.plot(C['Z'], C['r'], color=BLUE, lw=1.8, label='case')
    x2.semilogy(B['Z'], B['P'], color=REF, lw=1.4, label='baseline')
    x2.semilogy(C['Z'], C['P'], color=BLUE, lw=1.8, label='case')
    x0.set_ylabel('v (mm/s)'); x1.set_ylabel('1/e rate (1/s)'); x2.set_ylabel('G(Z_g, 0) (MC units)')
    for x, ttl in ((x0, 'velocity'), (x1, 'decorrelation rate'), (x2, 'OCT power')):
        x.set_title(f'{lab}: {ttl}', loc='left', fontsize=9)
        x.set_xlim(0, a.zmax); x.set_xlabel('depth z, Z_g (um)'); x.grid(alpha=0.25, lw=0.6)
        for sp in ('top', 'right'):
            x.spines[sp].set_visible(False)
    if r == 0:
        x1.legend(fontsize=8, frameon=False)
    L.append(f'\n## {c}\n\n{lab}\n\n| Z_g (um) | rate case (1/s) | rate baseline (1/s) | rate ratio | power ratio |\n|---|---|---|---|---|')
    for z in ZT:
        i, j = int(np.argmin(np.abs(C['Z'] - z))), int(np.argmin(np.abs(B['Z'] - z)))
        L.append(f'| {z} | {C["r"][i]:.0f} | {B["r"][j]:.0f} | {C["r"][i] / B["r"][j]:.3f} | {C["P"][i] / B["P"][j]:.3f} |')
fig.tight_layout()
fig.savefig(a.out + '.png', dpi=130)
open(a.out + '.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('wrote', a.out + '.png', a.out + '.md')
