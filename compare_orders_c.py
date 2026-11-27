"""Signal fractions by number of wide (> 60 deg) events: model C vs the gated MC tally Hwide (Claude, 27 Nov 2026).
MC: Hwide[1] (60 deg) per coarse Z_g bin (20 um), counts 0 .. nwmax. The models have no n = 0 term (paths that turn
around without any event above 60 deg); the MC n = 0 share is listed separately.
Usage: python compare_orders_c.py [--ref results_mcG12 --suffix _zg6000_cap15] -> results_modelC/orders_C_vs_MC.md
"""
import os, argparse
import numpy as np

p = argparse.ArgumentParser()
p.add_argument('--ref', default='results_mcG12')
p.add_argument('--suffix', default='_zg6000_cap15')
p.add_argument('--media', nargs='+', default=['ps5', 'ps10', 'blood'])
p.add_argument('--out', default='results_modelC/orders_C_vs_MC.md')
a = p.parse_args()
L = ['# Signal fractions by number of wide (> 60 deg) events, model C vs gated MC\n',
     f'Reference {a.ref} ({a.suffix}). Model fractions are of the model total G1 + G2 + G3 + G4p at tau = 0; MC fractions '
     'are of the MC signal with n >= 1 (the MC n = 0 share, paths without a wide event, is given separately). '
     'Model B is truncated at n = 3.\n']
for m in a.media:
    o = np.load(os.path.join(a.ref, f'mcC_GX_{m}{a.suffix}.npz'), allow_pickle=True)
    Hw = o['Hwide'][list(np.asarray(o['wide'])).index(60.0)]            # (nc, nw)
    coarse = float(o['coarse'])
    C = np.load(f'results_modelC/modelC_{m}.npz')
    L.append(f'\n## {m}\n\n| Z_g (um) | MC n=0 share | MC 1 / 2 / 3 / >=4 | C 1 / 2 / 3 / >=4 | B 1 / 2 / 3 |\n|---|---|---|---|---|')
    for z in (300, 700, 1000, 1300, 1700, 1900):
        jc = int(z // coarse)
        h = Hw[max(jc - 2, 0):jc + 3].sum(axis=0)                         # 100 um window
        h0 = h[0] / h.sum(); hh = h[1:] / h[1:].sum()
        mc = [hh[0], hh[1], hh[2], hh[3:].sum()]
        i = int(np.argmin(np.abs(C['Zg'] - z)))
        g = np.array([C['G1'][i, 0], C['G2'][i, 0], C['G3'][i, 0], C['G4p'][i, 0]]); gc = g / g.sum()
        gb = np.array([C['G1'][i, 0], C['G2B'][i, 0], C['G3B'][i, 0]]); gb = gb / gb.sum()
        f = lambda v: ' / '.join(f'{x:.3f}' for x in v)
        L.append(f'| {z} | {h0:.3f} | {f(mc)} | {f(gc)} | {f(gb)} |')
os.makedirs(os.path.dirname(a.out), exist_ok=True)
open(a.out, 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('\n'.join(L))
