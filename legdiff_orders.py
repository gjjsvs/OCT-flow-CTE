"""Signal per wide-event order (G1, G2, G3, G4p at tau = 0), leg diffusion / straight legs, per depth band (Claude, 1 Dec 2026)."""
import numpy as np
S = 'results_modelC/deep6_blood/'
A = np.load(S + 'modelC_blood_th20_n26.npz'); B = np.load(S + 'modelC_blood_th20_n25ld.npz'); C = np.load(S + 'modelC_blood_th20_n25lde.npz')
Z = A['Zg']
bands = [(300, 1000), (1000, 2000), (2000, 3000), (3000, 4500), (4500, 6000)]
print('tau = 0 signal per order, leg diffusion only / straight legs (and leg diffusion + end delay / straight); share of each order in the straight run')
for k in ('G1', 'G2', 'G3', 'G4p'):
    row = []
    for b0, b1 in bands:
        m = (Z >= b0) & (Z < b1)
        a = np.abs(A[k][m, 0]).sum(); b = np.abs(B[k][m, 0]).sum(); c = np.abs(C[k][m, 0]).sum(); t = np.abs(A['G'][m, 0]).sum()
        row.append(f'{b / a:.3f} ({c / a:.3f}; share {a / t:.2f})')
    print(f'{k:4s}: ' + ' | '.join(f'{b0/1e3:g}-{b1/1e3:g} mm {r}' for (b0, b1), r in zip(bands, row)))
print('mean order', float(A['mean_order']), float(B['mean_order']), float(C['mean_order']))
