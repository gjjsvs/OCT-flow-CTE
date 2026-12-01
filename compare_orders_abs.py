"""Absolute signal per number of wide events, model C against the gated MC (CPU; Claude, 1 Dec 2026).

The MC tallies the signal (tau = 0) of each detected path by its number of events scattering by more than 30 / 60 / 90
deg (Hwide, coarse Z_g bins). Model C at theta_c = threshold splits its signal the same way: G1 (one wide event, the
backscatter), G2, G3, G4p (>= 4). Here both are put on the absolute scale (MC: share of the order in a 100 um window
times the MC power P0 at the gate; model C: |G_n(Z, 0)| times the single-scattering normalisation, as
compare_legdiff.py), and the ratio C / MC per order is given as band sums. This shows which order is off, and whether
an option (leg diffusion) fixes one order and breaks another. The MC has no lower threshold than 30 deg yet.
Usage: python compare_orders_abs.py --thr 30 --runs th30_n26:"straight legs" th30_n25lde:"leg diffusion + end delay"
       [--src results_modelC/deep6_blood] [--out results_modelC/deep6_blood/orders_abs_th30]
"""
import os, math, argparse
import numpy as np
from ehf_core import NIDX, LAM0
from model_b import p_per_sr
from run_model_c import _medium

p = argparse.ArgumentParser()
p.add_argument('--src', default='results_modelC/deep6_blood')
p.add_argument('--ref', default='results_mcG12')
p.add_argument('--suffix', default='_zg6000_cap15')
p.add_argument('--medium', default='blood')
p.add_argument('--thr', type=float, default=30.0)
p.add_argument('--runs', nargs='+', required=True)
p.add_argument('--out', default='results_modelC/deep6_blood/orders_abs_th30')
a = p.parse_args()
BANDS = [(300, 1000), (1000, 2000), (2000, 3000), (3000, 4500), (4500, 6000)]
o = np.load(os.path.join(a.ref, f'mcC_GX_{a.medium}{a.suffix}.npz'), allow_pickle=True)
Hw = o['Hwide'][list(np.asarray(o['wide'], float)).index(a.thr)]          # (nc, nw), counts 0 .. nw-1
coarse = float(o['coarse']); Zm, P0 = o['Z'], np.real(o['P0'])
pdf, med = _medium(a.medium, 0.49, 2000.0)
sig_c = float(o['fwhm_gate']) / (2 * math.sqrt(2 * math.log(2)))
scale = med.mus * 1e-3 * p_per_sr(pdf)[-1] * (LAM0 / NIDX) ** 2 * sig_c * math.sqrt(2 * math.pi)


def mc_orders(z):
    """MC signal per order 0, 1, 2, 3, >= 4 at gate z (absolute), from the share in a 100 um window."""
    jc = int(z // coarse)
    h = Hw[max(jc - 2, 0):jc + 3].sum(axis=0)
    sh = np.array([h[0], h[1], h[2], h[3], h[4:].sum()]) / h.sum()
    return sh * np.interp(z, Zm, P0)


runs = []
for r in a.runs:
    tag, title = r.split(':', 1) if ':' in r else (r, r)
    C = np.load(os.path.join(a.src, f'modelC_{a.medium}_{tag}.npz'))
    assert abs(float(C['thc']) - a.thr) < 1e-9, f'{tag}: theta_c {float(C["thc"])} differs from the MC threshold'
    runs.append((title, C))
Z = runs[0][1]['Zg']
MC = np.array([mc_orders(z) for z in Z])                                    # (nZ, 5): 0, 1, 2, 3, >= 4
L = [f'# Signal per number of events above {a.thr:g} deg: model C (theta_c {a.thr:g}) / gated MC, absolute scale\n',
     f'MC {a.ref}/mcC_GX_{a.medium}{a.suffix}.npz (Hwide at {a.thr:g} deg); model C {a.src}/modelC_{a.medium}_<tag>.npz. '
     'Band sums over the 50 um gates. The MC also has paths without any event above the threshold (n = 0), which model C '
     'does not have; their share of the MC signal is listed.\n',
     '| band | MC share n = 0 / 1 / 2 / 3 / >=4 | ' + ' | '.join(f'{t}: C / MC n = 1 / 2 / 3 / >=4 / total' for t, _ in runs) + ' |',
     '|---|---|' + '---|' * len(runs)]
for b0, b1 in BANDS:
    m = (Z >= b0) & (Z < b1)
    mc = MC[m].sum(axis=0); sh = mc / mc.sum()
    cells = []
    for _, C in runs:
        c = np.array([np.abs(C[k][m, 0]).sum() for k in ('G1', 'G2', 'G3', 'G4p')]) * scale
        cells.append(' / '.join(f'{x / y:.2f}' if y > 0 else '-' for x, y in zip(c, mc[1:])) + f' / {c.sum() / mc.sum():.2f}')
    L.append(f'| {b0 / 1e3:g}-{b1 / 1e3:g} mm | ' + ' / '.join(f'{x:.3f}' for x in sh) + ' | ' + ' | '.join(cells) + ' |')
open(a.out + '.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('\n'.join(L))
