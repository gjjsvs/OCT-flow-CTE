"""Chain noise of model C in the decorrelation rate: seed-2 runs (and seeds 4-7 of the seed ensemble, 3 Dec) at the true profile against the noise-free seed-3
synthetic truth (both smoothed, w1 = 200 um from 1 mm), and the 2^24 exact-model fit at its estimate (CPU; Claude, 2 Dec 2026).
The noise-free truth: python make_synth.py --mc results_mcG12/mcC_GX_blood_zg6000_cap15.npz --model
results_modelC/deep6_blood/modelC_blood_th20_n26s3.npz --out <nf.npz> --seed 1 --smooth-wide 200 --smooth-from 1000 --no-noise
Usage: python results_modelC/fits/checks/rate_seeds.py <nf.npz>
"""
import os, sys
sys.path.insert(0, os.getcwd())
import numpy as np
from invert_model_c import load_data, smooth_matrix, smooth_wide
from ehf_core import rate
NF = sys.argv[1]
Zp, taus, gt, _, _ = load_data(NF, 3000, 50.0)
S = smooth_matrix(Zp, 1000.0, 200.0)
rt = rate(gt, taus)
R = np.load('results_modelC/fits/invc_blood_synthC20s3w200_zg6000_cap15_C_th20_z3000_n26w200L24.npz', allow_pickle=True)
rf = rate(R['g_fit'], taus)
rows = {}
for lab, f in (('s2 2^26 3mm', 'results_modelC/deep_blood/modelC_blood_th20_n26.npz'), ('s2 2^26 6mm', 'results_modelC/deep6_blood/modelC_blood_th20_n26.npz'),
               ('s2 2^24 L', 'results_modelC/deep_blood/modelC_blood_th20_n24L.npz')) + tuple((f's{s} 2^26 3mm', f'results_modelC/deep_blood/modelC_blood_th20_n26s{s}.npz') for s in (4, 5, 6, 7)):
    T = np.load(f); ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp])
    G, G1 = T['G'][ix], T['G1'][ix]; G = G1 + smooth_wide(G - G1, S)
    rows[lab] = rate(np.abs(G) / np.abs(G[:, :1]), taus) / rt
rows['fit at v_est'] = rf / rt
zs = [800, 900, 1000, 1100, 1200, 1300, 1400, 1500, 1600, 1700, 1800, 1900, 2000, 2250, 2500, 2750, 3000]
print('rate of g / rate of the seed-3 truth (both smoothed), at v_true unless stated')
print(f'{"Z_g (um)":14s}' + ''.join(f'{z:7d}' for z in zs))
for lab, r in rows.items():
    print(f'{lab:14s}' + ''.join(f'{r[int(np.argmin(np.abs(Zp - z)))]:7.3f}' for z in zs))
