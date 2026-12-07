"""Checks for fitting in other geometries (existing MC and kernels only; CPU, a minute) -> results_cte/width/backdrop_gates.log:
(a) <Omega^2> of the gated MC, Poiseuille 2 mm: backdrop matched / static 35 /mm / static 17.5 /mm, per gate
(b) the 900 um slab kernel against the MC of the 1 mm channel (10 mm/s) at the gates above 0.8 mm
(c) decay of G(0) below the channel (Lambert-Beer rate) for the two static backdrops
(d) the part of the signal that visited the backdrop: G0_static = G0_matched + G0_b and G0 q likewise (the paths of the
    matched run are those that never enter the backdrop), so f_b = 1 - G0_m / G0_s and q_b = (q_s G0_s - q_m G0_m) / (G0_s - G0_m)

    python check_backdrop_gates.py"""
import os, sys, math
import numpy as np
from cte_kernel import shear_coef, quad
from invert_cte import mc_moments

R = ''
F = {'matched': R + 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz',
     'static35': R + 'results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz',
     'static17.5': R + 'results_mcG12_cases/mcC_GX_blood_static_musb17.5_zg6000_cap15.npz',
     'D1000': R + 'results_mcG12_cases/mcC_GX_blood_D1000_v10_zg6000_cap15.npz'}
gs = np.load('results_cte/kernel/gates_shallow_N48_w31.5.npz'); gd = np.load('results_cte/kernel/gates_deep_N32_w31.5.npz')
d = {k: np.load(f if os.path.exists(f) else '../../../' + f, allow_pickle=True) for k, f in F.items()}   # newer runs: main checkout

print('\n(a) q = <Omega^2> per gate, Poiseuille 2 mm: ratio to the matched backdrop (MC error in % of each)')
for g in (gs, gd):
    qq = {k: mc_moments(d[k], g['Z'], float(g['half']), float(g['T']), float(g['S'])) for k in ('matched', 'static35', 'static17.5')}
    for i, z in enumerate(g['Z']):
        qm, em = qq['matched'][0][i], qq['matched'][1][i]
        print(f'  {z:6.0f}  st35/m {qq["static35"][0][i] / qm:.4f} ({100 * qq["static35"][1][i] / qq["static35"][0][i]:.2f})'
              f'  st17.5/m {qq["static17.5"][0][i] / qm:.4f} ({100 * qq["static17.5"][1][i] / qq["static17.5"][0][i]:.2f})'
              f'  st17.5/st35 {qq["static17.5"][0][i] / qq["static35"][0][i]:.4f}   matched err {100 * em / qm:.2f}')

print('\n(b) 900 um slab kernel (N = 48) at the 1 mm channel, Poiseuille 10 mm/s: model / MC (MC error %); and the 2 mm channel for reference')
D1, V1 = 1000.0, 10000.0
s1, e1 = shear_coef(lambda z: 4 * V1 / D1 * (1 - 2 * z / D1)); print('   projection error', e1)
s2, e2 = shear_coef(lambda z: 4 * 5000.0 / 2000.0 * (1 - 2 * z / 2000.0))
q1, eq1 = mc_moments(d['D1000'], gs['Z'], float(gs['half']), float(gs['T']), float(gs['S']))
q2, eq2 = mc_moments(d['matched'], gs['Z'], float(gs['half']), float(gs['T']), float(gs['S']))
m1 = quad(gs['matched900/K'], s1) / gs['matched900/G0']; m2 = quad(gs['matched900/K'], s2) / gs['matched900/G0']
for i, z in enumerate(gs['Z']):
    print(f'  {z:6.0f}  D1000 {m1[i] / q1[i]:.4f} ({100 * eq1[i] / q1[i]:.2f})   D2000 {m2[i] / q2[i]:.4f} ({100 * eq2[i] / q2[i]:.2f})')

print('\n(c) G(0) below the channel: rate of ln G(0) against Z (per mm, divided by 2), raw and with the confocal factor removed')
zR = math.pi * 30.0 ** 2 * 1.326 / 1.31
for k in ('matched', 'static35', 'static17.5'):
    Z = d[k]['Z']; G0 = np.abs(d[k]['G'][:, 0])
    for lo, hi in ((2200, 3000), (3000, 4000), (4000, 5500)):
        m = (Z >= lo) & (Z <= hi); conf = 1 / (1 + ((Z[m] - 1000.0) / zR) ** 2)
        r = -0.5 * np.polyfit(Z[m] / 1000, np.log(G0[m]), 1)[0]; rc = -0.5 * np.polyfit(Z[m] / 1000, np.log(G0[m] / conf), 1)[0]
        print(f'  {k:10s} {lo}-{hi} um: mu_OCT = {r:.2f} /mm raw, {rc:.2f} /mm confocal-corrected')
for k in ('static35', 'static17.5'):
    Z = d[k]['Z']; G0 = np.abs(d[k]['G'][:, 0]); Gm = np.abs(d['matched']['G'][:, 0])
    print(f'  G0 {k} / matched at', ' '.join(f'{z:.0f}: {np.interp(z, Z, G0) / np.interp(z, Z, Gm):.3f}' for z in (1500, 1900, 2100, 2500, 3000, 4000, 5000)))

print('\n(d) part of the signal that visited the backdrop (gates of the deep set): f_b, and q_b / q_matched')
qq = {k: mc_moments(d[k], gd['Z'], float(gd['half']), float(gd['T']), float(gd['S'])) for k in ('matched', 'static35', 'static17.5')}
def g0(k): Z = d[k]['Z']; G = np.abs(d[k]['G'][:, 0]); return np.array([G[np.abs(Z - z) <= float(gd['half'])].mean() for z in gd['Z']])
gm = g0('matched')
for i, z in enumerate(gd['Z']):
    if z < 2400: continue
    out = f'  {z:6.0f}'
    for k in ('static35', 'static17.5'):
        gk = g0(k)[i]; fb = 1 - gm[i] / gk; qb = (qq[k][0][i] * gk - qq['matched'][0][i] * gm[i]) / (gk - gm[i])
        out += f'   {k}: f_b {fb:.3f}, q_b / q_m {qb / qq["matched"][0][i]:.3f}'
    print(out)
