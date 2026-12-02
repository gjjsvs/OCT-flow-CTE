"""How much does the far-half error of the exact-model test change the decorrelation rates? (CPU; Claude, 2 Dec 2026)

Evaluates a frozen-path library (split by chain id into two halves, as lib_noise_check.py) at the true profile and at
a fit's estimate; correlated sampling makes the variation much less noisy than either level. Per gate: the rate of g
at the estimate over the rate at the true profile, rate(B + D_h(est)) / rate(B + D_h(true)) with B the separate
run's wide part at the true profile, for each half and both halves together, smoothed as the fit. If the step changes
the rates by about as much as the chain noise between two runs (rate_seeds: 1-5 %), the gates cannot fix the far half
at this chain count.
Usage: python results_modelC/fits/checks/rate_step.py <invc npz> --lib <paths npz> --ctrue <modelC npz> [--threads 4] [--out <npz>] [--lib-chunk 20000000]
"""
import os, sys, argparse, time
sys.path.insert(0, os.getcwd())
import numpy as np
import invert_model_c as IMC
from invert_model_c import load_data, smooth_matrix, smooth_wide, ModelC
from ehf_core import rate

p = argparse.ArgumentParser()
p.add_argument('res'); p.add_argument('--lib', required=True); p.add_argument('--ctrue', required=True)
p.add_argument('--threads', type=int, default=4)
p.add_argument('--lib-chunk', type=int, default=0, help='library blocks of this many vertices (2^24-chain libraries)')
p.add_argument('--out', default='', help='save the per-half steps of |g| and the rate ratios to this .npz')
a = p.parse_args()
from concurrent.futures import ThreadPoolExecutor
IMC.POOL = ThreadPoolExecutor(a.threads)
t0 = time.time()
R = dict(np.load(a.res, allow_pickle=True))
Zp, taus, gd, sig, meta = load_data(str(R['data']), float(R['zfit']), 50.0)
D = float(R['D']); P = dict(np.load(a.lib))
zmod = float(P['zmed']) if 'zmed' in P else max(float(R['zfit']), D)
M = ModelC(str(R['medium']), 'C', Zp, taus, D, zmod, thc=float(R['thc']), lib=a.lib, gpu=False, lib_chunk=a.lib_chunk or None)
W = M.W; del M.PE
gid = P['gid']; G = {}
for par in (0, 1):
    m = (gid % 2) == par
    Ph = {k: P[k][m] for k in ('gid', 'n', 'z', 'ell', 'sxo', 'W', 'Zg')}; Ph['nchain'] = int(P['nchain']) // 2
    PE = W.evaluator(Ph, taus, float(P['edges0']), float(P['dZ']), int(P['nb']), chunk=a.lib_chunk or None)
    for lab, v in (('true', R['v_true']), ('est', R['v_est'])):
        G[par, lab] = PE(M.vfun_of(v)).sum(axis=0)[:, M.bins].T
        print(f'  half {par}, {lab}: {time.time() - t0:.0f} s', flush=True)
T = np.load(a.ctrue); ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp])
G1, Wsep = T['G1'][ix], T['G'][ix] - T['G1'][ix]
S = smooth_matrix(Zp, float(R.get('smooth_from', 1000.0)), float(R.get('smooth_wide', 200.0)) or 200.0)
nr = lambda X: np.abs(X) / np.abs(X[:, :1])
rr = {}
for lab, Dt, De in (('half 0', G[0, 'true'], G[0, 'est']), ('half 1', G[1, 'true'], G[1, 'est']),
                    ('both', 0.5 * (G[0, 'true'] + G[1, 'true']), 0.5 * (G[0, 'est'] + G[1, 'est']))):
    B = Wsep - Dt                                             # level at the true profile from the separate run
    rr[lab] = rate(nr(G1 + smooth_wide(B + De, S)), taus) / rate(nr(G1 + smooth_wide(B + Dt, S)), taus)
zs = [500, 750, 900, 1000, 1100, 1200, 1300, 1400, 1500, 1600, 1750, 1900, 2000, 2250, 2500, 2750, 3000]
zs = [z for z in zs if z <= Zp.max()]
print(f'{a.res}\nlibrary {a.lib} ({int(P["nchain"])} chains)\nrate at the estimate / rate at the true profile, per gate')
print(f'{"Z_g (um)":10s}' + ''.join(f'{z:7d}' for z in zs))
for lab, r in rr.items():
    print(f'{lab:10s}' + ''.join(f'{r[int(np.argmin(np.abs(Zp - z)))]:7.3f}' for z in zs))
ve, vt = R['v_est'], R['v_true']; zc = R['zc']; vm = vt.max()
print(f'{"v_est-v_true":10s}' + ''.join(f'{np.interp(z, zc, (ve - vt) / vm * 100):+7.1f}' for z in zs) + '  (% of v_max at the same depth)')
# Size of the step in the fit's own units: chi2 with the fit's weights 1 / sig, per half, and the halves' difference
w = 1 / sig[:, None]
LO = np.arange(0, Zp.max(), 500)
bands = lambda r: ' '.join(f'{r[(Zp > lo) & (Zp <= lo + 500), 1:].sum():8.0f}' for lo in LO) + f' | {r[:, 1:].sum():8.0f}'
dh = []
for h in (0, 1):
    B = Wsep - G[h, 'true']
    dh.append(nr(G1 + smooth_wide(B + G[h, 'est'], S)) - nr(G1 + smooth_wide(Wsep, S)))
print('chi2 of the step in |g| (weights 1 / sig) per band ' + ' '.join(f'{lo / 1e3:g}-{(lo + 500) / 1e3:g}' for lo in LO) + ' mm | all')
for h in (0, 1):
    print(f'  half {h}                                   {bands((dh[h] * w) ** 2)}')
print(f'  mean of the halves (signal + noise / 4)  {bands((0.5 * (dh[0] + dh[1]) * w) ** 2)}')
print(f'  (half 0 - half 1) / 2 (full-library noise) {bands((0.5 * (dh[0] - dh[1]) * w) ** 2)}')
if a.out:
    np.savez(a.out, Zp=Zp, taus=taus, sig=sig, d0=dh[0], d1=dh[1], **{'rr_' + k.replace(' ', ''): v for k, v in rr.items()})
print(f'done in {time.time() - t0:.0f} s')
