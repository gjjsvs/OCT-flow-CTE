"""Check of the record on model C's chain noise with a static backdrop, from saved runs (CPU, seconds; Claude, 17 Dec 2026).
1. Static backdrop: rate of the MC data over the rate of model C at the true profile, per gate and per band, for the
   separate 2^26-chain run (seed 2) and the six 2^22-chain library runs (seed 2 and 8-12, results_modelC/libd_static).
2. Matched backdrop: the same for seven 2^26-chain runs (seeds 2, 4-7 with the medium to 3 mm; seeds 2, 3 to 6 mm).
3. Whether the seed-3 run (the truth of the exact-model test) is an outlier among those seven.
4. The mu_2 scans of the kernel model with one static library (pool6) and six (pool11).
5. Moments of the seed-2 static library against seeds 8-12.
Most inputs are git-ignored or on master only (libraries' wide_*.npz, kc_n22s*_moments, fitpmu_scan_*_pool11):
usage: python results_kernel/mus/verify_static_seeds.py <root of the checkout that holds them> > verify_static_seeds.out
"""
import os, sys
sys.path.insert(0, os.getcwd())
import numpy as np
from ehf_core import rate
from invert_model_c import smooth_matrix, smooth_wide
R = sys.argv[1].rstrip("/\\") + "/"
ld = lambda f: np.load(R + f, allow_pickle=True)
nr = lambda G: np.abs(G) / np.abs(G[:, :1])
Zp = np.arange(50.0, 3000.0 + 1e-6, 50.0)


def data(fn):
    o = ld(fn); ix = np.array([int(np.argmin(np.abs(o['Z'] - z))) for z in Zp]); assert np.allclose(o['Z'][ix], Zp)
    return nr(o['G'][ix]), o['taus']


def model(fn):
    T = ld(fn); ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp]); assert np.allclose(T['Zg'][ix], Zp)
    return T['G'][ix], T['G1'][ix]


gs, taus = data('results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz')
gm, _ = data('results_mcG12/mcC_GX_blood_zg6000_cap15.npz')
rs, rm = rate(gs, taus), rate(gm, taus)
ZS = [1950, 2250, 2500, 2750, 2950]
iz = lambda z: int(np.argmin(np.abs(Zp - z)))
row = lambda lab, r, zs=ZS: print(f'  {lab:34s}' + ''.join(f'{r[iz(z)]:7.3f}' for z in zs))
BD = [(1000, 1500), (1500, 2000), (2000, 2250), (2250, 2500), (2500, 2750), (2750, 3000)]
bm = lambda x: [float(np.mean(x[(Zp > lo) & (Zp <= hi)])) for lo, hi in BD]
brow = lambda lab, r: print(f'  {lab:34s}' + ''.join(f'{x:7.3f}' for x in bm(r)))

print('== 1. Static backdrop, model C at the true profile: rate of the MC data / rate of the model, single gates (unsmoothed)')
print('  ' + ' ' * 34 + ''.join(f'{z:7d}' for z in ZS))
G26, G1 = model('results_modelC/case_static/modelC_blood_th20_n26.npz')
row('separate run, seed 2, 2^26', rs / rate(nr(G26), taus))
N1 = ld('results_modelC/case_static/n1_blood_th20.npz'); ix1 = np.array([int(np.argmin(np.abs(N1['Zg'] - z))) for z in Zp])
assert np.allclose(N1['G1'][ix1], G1)
W = {}
for s, f in [(2, 'wide_blood_th20_n26.npz')] + [(s, f'wide_blood_th20_n22s{s}.npz') for s in (8, 9, 10, 11, 12)]:
    o = ld('results_modelC/libd_static/' + f); ix = np.array([int(np.argmin(np.abs(o['Zc'] - z))) for z in Zp]); assert np.allclose(o['Zc'][ix], Zp)
    assert int(o['nchain']) == 2 ** 22
    W[s] = o['H'][:, :, ix].sum(0).T
for s in W:
    row(f'library run, seed {s}, 2^22', rs / rate(nr(G1 + W[s]), taus))
A = np.array([rs / rate(nr(G1 + W[s]), taus) for s in (8, 9, 10, 11, 12)])
row('  sd over seeds 8-12', A.std(0, ddof=1))
P5 = G1 + np.mean([W[s] for s in (8, 9, 10, 11, 12)], 0); P6 = G1 + np.mean([W[s] for s in W], 0)
row('pooled seeds 8-12 (5 x 2^22)', rs / rate(nr(P5), taus)); row('pooled six (6 x 2^22)', rs / rate(nr(P6), taus))
print('  wide power G_wide(0), seed-2 library run / separate 2^26 run:' + ''.join(f'{np.real(W[2][iz(z), 0] / (G26 - G1)[iz(z), 0]):7.3f}' for z in ZS))
print('  every gate from 1.9 mm, data / model:')
zs = list(range(1900, 3001, 50)); print('  ' + ' ' * 34 + ''.join(f'{z:6d}' for z in zs))
for lab, G in (('separate run, seed 2, 2^26', G26), ('pooled seeds 8-12', P5), ('pooled six', P6)):
    r = rs / rate(nr(G), taus); print(f'  {lab:34s}' + ''.join(f'{r[iz(z)]:6.3f}' for z in zs))
print('  band means (mm):                  ' + ''.join(f' {lo/1000:.2f}-{hi/1000:.2f}'[:7].rjust(7) for lo, hi in BD))
for lab, G in (('separate run, seed 2, 2^26', G26), ('pooled seeds 8-12', P5), ('pooled six', P6)):
    brow(lab, rs / rate(nr(G), taus))
for s in W:
    brow(f'library run, seed {s}', rs / rate(nr(G1 + W[s]), taus))
A = np.array([bm(rs / rate(nr(G1 + W[s]), taus)) for s in (8, 9, 10, 11, 12)])
print(f'  {"  sd over seeds 8-12":34s}' + ''.join(f'{x:7.3f}' for x in A.std(0, ddof=1)))
print(f'  {"  sd of the five pooled":34s}' + ''.join(f'{x:7.3f}' for x in A.std(0, ddof=1) / np.sqrt(5)))

print('\n== 2. Matched backdrop, model C at the true profile: rate of the MC data / rate of the model, single gates (unsmoothed)')
print('  ' + ' ' * 34 + ''.join(f'{z:7d}' for z in ZS))
M = {'seed 2 (3 mm medium)': 'results_modelC/deep_blood/modelC_blood_th20_n26.npz'}
M.update({f'seed {s} (3 mm medium)': f'results_modelC/deep_blood/modelC_blood_th20_n26s{s}.npz' for s in (4, 5, 6, 7)})
M.update({'seed 2 (6 mm medium)': 'results_modelC/deep6_blood/modelC_blood_th20_n26.npz', 'seed 3 (6 mm medium)': 'results_modelC/deep6_blood/modelC_blood_th20_n26s3.npz'})
GM = {k: model(f) for k, f in M.items()}
for k, (G, _) in GM.items():
    row(k + ', 2^26', rm / rate(nr(G), taus))
A = np.array([rm / rate(nr(G), taus) for G, _ in GM.values()])
row('  mean of the seven ratios', A.mean(0)); row('  sd over the seven runs', A.std(0, ddof=1))
Gall = np.mean([G for G, _ in GM.values()], 0)
row('pooled seven (7 x 2^26)', rm / rate(nr(Gall), taus))
print('  band means (mm):                  ' + ''.join(f' {lo/1000:.2f}-{hi/1000:.2f}'[:7].rjust(7) for lo, hi in BD))
for k, (G, _) in GM.items():
    brow(k, rm / rate(nr(G), taus))
brow('pooled seven', rm / rate(nr(Gall), taus))
B = np.array([bm(rm / rate(nr(G), taus)) for G, _ in GM.values()])
print(f'  {"  sd over the seven runs":34s}' + ''.join(f'{x:7.3f}' for x in B.std(0, ddof=1)))

print('\n== 3. Is the seed-3 run (truth of the exact-model test) an outlier? Rate of each run / mean rate of the six other runs')
S = smooth_matrix(Zp, 1000.0, 200.0)
zs = [800, 900, 1000, 1100, 1200, 1300, 1400, 1500, 1600, 1800, 2000]
for sm in (True, False):
    print(f'  {"smoothed as in the fits (200 um x Z / 1 mm from 1 mm)" if sm else "unsmoothed"}')
    print('  ' + ' ' * 34 + ''.join(f'{z:7d}' for z in zs) + '   mean 1.1-1.4')
    Rt = {k: rate(nr(G1_ + smooth_wide(G - G1_, S)) if sm else nr(G), taus) for k, (G, G1_) in GM.items()}
    ks = list(Rt); band = (Zp >= 1100) & (Zp <= 1400)
    for k in ks:
        o = np.array([Rt[j] for j in ks if j != k]); m, sd = o.mean(0), o.std(0, ddof=1)
        r = Rt[k] / m; z = (Rt[k] - m) / (sd * np.sqrt(1 + 1 / len(o)))
        ob = np.array([Rt[j][band].mean() for j in ks if j != k]); zb = (Rt[k][band].mean() - ob.mean()) / (ob.std(ddof=1) * np.sqrt(1 + 1 / len(ob)))
        print(f'  {k:34s}' + ''.join(f'{r[iz(q)]:7.3f}' for q in zs) + f'   {Rt[k][band].mean() / ob.mean():.4f} (z {zb:+.1f})')
    k = 'seed 3 (6 mm medium)'; o = np.array([Rt[j] for j in ks if j != k]); m, sd = o.mean(0), o.std(0, ddof=1)
    print(f'  {"z of seed 3 per gate":34s}' + ''.join(f'{((Rt[k] - m) / (sd * np.sqrt(1 + 1 / len(o))))[iz(q)]:+7.1f}' for q in zs))
    print(f'  {"MC data / mean of the seven":34s}' + ''.join(f'{(rm / np.array(list(Rt.values())).mean(0))[iz(q)]:7.3f}' for q in zs))

print('\n== 4. Kernel fits of the static MC data, N_a = 2, gates to 3 mm: one static library pooled below 2 mm (pool6) against six static libraries (pool11)')
for tag in ('pool6', 'pool11'):
    o = ld(f'results_kernel/param/fitpmu_scan_static_z3000_K2_{tag}.npz')
    for i, m2 in enumerate(o['m2']):
        if float(m2) in (0.0, 35.0):
            print(f'  {tag:7s} mu_2 = {float(m2):5.2f}: chi2/n {o["chi2"][i] / int(o["n"]):.3f}, a = {o["a"][i][0]:.0f} {o["a"][i][1]:+.0f}, band medians ' + ' / '.join(f'{x:+.1f}' for x in o['bands'][i][:, 0]))
for dt in ('matched', 'musb17.5'):
    for tag in ('pool6', 'pool11'):
        f = f'results_kernel/param/fitpmu_scan_{dt}_z3000_K2_{tag}.npz'
        if os.path.exists(R + f):
            o = ld(f); print(f'  {dt} {tag}: chi2/n ' + ' '.join(f'{float(m):g}: {c / int(o["n"]):.3f}' for m, c in zip(o['m2'], o['chi2'])))

def model(fn):
    T = ld(fn); ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp]); return T['G'][ix], T['G1'][ix]
M = {'s2 3mm': 'results_modelC/deep_blood/modelC_blood_th20_n26.npz'}
M.update({f's{s} 3mm': f'results_modelC/deep_blood/modelC_blood_th20_n26s{s}.npz' for s in (4, 5, 6, 7)})
M.update({'s2 6mm': 'results_modelC/deep6_blood/modelC_blood_th20_n26.npz', 's3 6mm': 'results_modelC/deep6_blood/modelC_blood_th20_n26s3.npz'})
GM = {k: model(f) for k, f in M.items()}; taus = ld(M['s2 3mm'])['taus']
S = smooth_matrix(Zp, 1000.0, 200.0)
Rt = {k: rate(nr(G1 + smooth_wide(G - G1, S)), taus) for k, (G, G1) in GM.items()}
mean = np.array(list(Rt.values())).mean(0)
a = (Zp >= 750) & (Zp <= 1050); b = (Zp >= 1150) & (Zp <= 1400); c = (Zp >= 1900) & (Zp <= 2100)
print('contrast: mean rate ratio (run / mean of all seven) at 0.75-1.05 mm minus that at 1.15-1.4 mm; and the ratio at 1.9-2.1 mm')
C = {k: (r / mean)[a].mean() - (r / mean)[b].mean() for k, r in Rt.items()}
E = {k: (r / mean)[c].mean() for k, r in Rt.items()}
for k in Rt:
    o = np.array([C[j] for j in Rt if j != k]); z = (C[k] - o.mean()) / (o.std(ddof=1) * np.sqrt(1 + 1 / len(o)))
    o2 = np.array([E[j] for j in Rt if j != k]); z2 = (E[k] - o2.mean()) / (o2.std(ddof=1) * np.sqrt(1 + 1 / len(o2)))
    print(f'  {k:8s} contrast {C[k]:+.4f} (z {z:+.1f});  1.9-2.1 mm {E[k]:.4f} (z {z2:+.1f})')
print('pairwise, fit seed / seed-3 truth, smoothed rates, band means 0.75-1.05 | 1.15-1.4 mm')
for k in Rt:
    if k != 's3 6mm':
        q = Rt[k] / Rt['s3 6mm']; print(f'  {k:8s} {q[a].mean():.4f} | {q[b].mean():.4f}')

print('\nstatic library moments at (35, 35): seed 2 against seeds 8-12, bands 0-0.5 ... 2.5-3 mm')
BANDS = [(0, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000)]
fs = ['results_kernel/kc_n26_static_mu35_35_moments.npz'] + [f'results_kernel/mus/kc_n22s{s}_static_mu35_35_moments.npz' for s in (8, 9, 10, 11, 12)]
Ms = [dict(ld(f)) for f in fs]
nb = int(Ms[0]['nb']); Zc = float(Ms[0]['edges0']) + float(Ms[0]['dZ']) * (np.arange(nb) + 0.5)
W, Q = [], []
for Mo in Ms:
    s0 = Mo['S0'].sum(axis=0); q = Mo['SQ_true'].sum(axis=0)
    w = np.array([s0[(Zc > lo) & (Zc <= hi)].sum() for lo, hi in BANDS]); W.append(w / int(Mo['nchain'])); Q.append(np.array([q[(Zc > lo) & (Zc <= hi)].sum() for lo, hi in BANDS]) / w)
for nm, A in (('W0 per chain', np.array(W)), ('<Q> true   ', np.array(Q))):
    o = A[1:]; m, sd = o.mean(0), o.std(0, ddof=1)
    print(f'  {nm}: seed 2 / mean(8-12) ' + ' '.join(f'{x:.3f}' for x in A[0] / m) + '   z ' + ' '.join(f'{x:+.1f}' for x in (A[0] - m) / (sd * np.sqrt(1.2))) + '   rel sd ' + ' '.join(f'{x:.3f}' for x in sd / m))
