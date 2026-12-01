import os, sys; sys.path.insert(0, os.getcwd())
import numpy as np
from ehf_core import rate
A = np.load('results_modelC/deep_blood/modelC_blood_th20_n26.npz', allow_pickle=True)
B = np.load('results_modelC/case_static/modelC_blood_th20_n26.npz', allow_pickle=True)
for k in ('seed', 'nchain', 'zmed', 'thc'):
    print(k, A[k] if k in A.files else '-', B[k] if k in B.files else '-')
Z, t = A['Zg'], A['taus']
assert np.allclose(Z, B['Zg'][:len(Z)]) if len(B['Zg']) >= len(Z) else True
def gg(G): G = np.abs(G); return G / G[:, :1]
ra, rb = rate(gg(A['G']), t), rate(gg(B['G'][:len(Z)]), t)
wa, wb = np.abs(A['G4p'][:, 0]), np.abs(B['G4p'][:len(Z), 0])
for z in (500, 1000, 1500, 1750, 1950, 2100, 2250, 2500, 2750, 2950):
    i = np.argmin(abs(Z - z))
    print(f'Z_g {Z[i]:5.0f}: model C static / matched: rate {rb[i] / ra[i]:.3f}, G(0) {abs(B["G"][i, 0]) / abs(A["G"][i, 0]):.3f}, G4p(0) {wb[i] / wa[i]:.3f}')
print('identical G at Z_g <= 1500:', np.array_equal(A['G'][Z <= 1500], B['G'][:len(Z)][Z <= 1500]))
