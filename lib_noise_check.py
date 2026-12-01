"""Noise of the frozen-path library in the v-dependence of G_wide, by splitting the library into two halves (Claude, 1 Dec 2026).

In a model-C fit the wide part is G_big(v_k) + [G_lib(v) - G_lib(v_k)]: the level comes from the control-variate run,
the variation with v from the library (2^22 chains). This script splits the library by chain id (even / odd) into two
independent half libraries, evaluates both at the estimate v_k of a finished fit and at the true profile, and
compares the two variations D_h = G_h(v_true) - G_h(v_k). With B = G_sep(v_true) - (D_a + D_b) / 2 (separate forward
run at the true profile, minus the mean variation: the level at v_k), g_h = |B + D_h| / |B(0) + D_h(0)|; the chi2 per
point of g_a - g_b against the data noise sigma(Z) measures the variation noise of a half library. Since D_a - D_b has
4 times the variance of the full library's variation noise, the full library's chi2 is about 1/4 of it, a library of
2^24 chains 1/16 and one of 2^25 chains 1/32. Also with the smoothing of invert_model_c.smooth_wide (--smooth-wide).
Runs on the CPU (the GPU stays free). Usage:
  python lib_noise_check.py <invc npz> --ctrue <modelC npz at the true profile> [--w1 200] [--threads 1]
"""
import argparse, time
import numpy as np
from invert_model_c import load_data, smooth_matrix, smooth_wide, ModelC

p = argparse.ArgumentParser()
p.add_argument('res')
p.add_argument('--ctrue', required=True)
p.add_argument('--w1', type=float, default=200.0)
p.add_argument('--smooth-from', type=float, default=1000.0)
a = p.parse_args()
t0 = time.time()
R = dict(np.load(a.res, allow_pickle=True))
Zp, taus, gd, sig, meta = load_data(str(R['data']), float(R['zfit']), 50.0)
D = float(R['D'])
lib = str(R['lib'])
P = dict(np.load(lib))
zmod = float(P['zmed']) if 'zmed' in P else max(float(R['zfit']), D)
M = ModelC(str(R['medium']), 'C', Zp, taus, D, zmod, thc=float(R['thc']), lib=lib, gpu=False)
W = M.W
print(f'{a.res}: library {lib}, {M.lib_nchain} chains, {M.lib_nvert} vertices; model built in {time.time() - t0:.0f} s',
      flush=True)
del M.PE
gid = P['gid']
halves = []
for par in (0, 1):
    m = (gid % 2) == par
    Ph = {k: P[k][m] for k in ('gid', 'n', 'z', 'ell', 'sxo', 'W', 'Zg')}
    Ph['nchain'] = int(P['nchain']) // 2
    halves.append(W.evaluator(Ph, taus, float(P['edges0']), float(P['dZ']), int(P['nb'])))
vt = R['v_true']; ve = R['v_est']
G = {}
for h, PE in enumerate(halves):
    for lab, v in (('true', vt), ('est', ve)):
        G[h, lab] = PE(M.vfun_of(v)).sum(axis=0)[:, M.bins].T
        print(f'  half {h}, {lab}: {time.time() - t0:.0f} s', flush=True)
Da = G[0, 'true'] - G[0, 'est']
Db = G[1, 'true'] - G[1, 'est']
T = np.load(a.ctrue)
ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp])
G1, Wsep = T['G1'][ix], T['G'][ix] - T['G1'][ix]
Bw = Wsep - 0.5 * (Da + Db)
nr = lambda X: np.abs(X) / np.abs(X[:, :1])
LO = np.arange(0, Zp.max(), 500)
band = lambda r: ' | '.join(f'{r[(Zp > lo) & (Zp <= lo + 500)].mean():7.2f}' for lo in LO)
print('chi2 per point of g_a - g_b (half libraries), bands ' + ' | '.join(f'{lo / 1e3:g}-{(lo + 500) / 1e3:g}' for lo in LO) + ' mm')
for w1 in (0.0, a.w1):
    S = smooth_matrix(Zp, a.smooth_from, w1) if w1 > 0 else None
    f = (lambda X: smooth_wide(X, S)) if S is not None else (lambda X: X)
    ga, gb = nr(G1 + f(Bw + Da)), nr(G1 + f(Bw + Db))
    r = ((ga[:, 1:] - gb[:, 1:]) / sig[:, None]) ** 2
    lab = f'smoothed w1 {w1:g}' if w1 > 0 else 'unsmoothed'
    print(f'{lab:18s} halves      | {band(r)}')
    print(f'{lab:18s} full (/4)   | {band(r / 4)}')
    print(f'{lab:18s} 2^24 (/16)  | {band(r / 16)}')
    i = np.argsort(-r.sum(axis=1))[:4]
    print(f'{"":18s} largest planes: ' + ', '.join(f'{Zp[k]:.0f} um {r[k].sum():.0f}' for k in sorted(i)))
print(f'done in {time.time() - t0:.0f} s', flush=True)
