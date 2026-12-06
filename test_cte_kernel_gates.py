"""The kernel per gate (cte_kernel.py --stage gates) against the direct runs of run_cte_beam.py (set shallow or lean /
full) on the same Bromwich line, wavenumbers and lateral weight: <Omega^2> per gate of the profiles the direct runs
hold (CPU, seconds; Claude, 6 Dec 2026). The two differ by the quadrature of the adjoint pairing, the projection of
the shear rate on the basis and the profile used for the noise floor.
Usage: python test_cte_kernel_gates.py --set shallow --N 32 [--kmax 0.01 --w 480]
"""
import sys, os, glob, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
from cte_slab import pgrid
from cte_beam import lateral_weight
from cte_kernel import shear_coef, quad, WBEAM
from run_cte_beam import vprime

ap = argparse.ArgumentParser()
ap.add_argument('--set', default='shallow'); ap.add_argument('--N', type=int, default=32); ap.add_argument('--w', type=float, default=WBEAM)
ap.add_argument('--kmax', type=float, default=0.0); ap.add_argument('--out', default='results_cte')
a = ap.parse_args()
g = np.load(f'{a.out}/kernel/gates_{a.set}_N{a.N}_w{a.w:g}.npz'); ZZ = g['Z']; HALF = float(g['half']); T = float(g['T']); S = float(g['S']); kmax = a.kmax or float(g['kmax'])
p, win = pgrid(T, S); NF = 16384 if T <= 8000 else 65536; LL = np.arange(NF) * T / NF; FLOOR = 1e-4
pats = {'shallow': [f'm_shallow_N{a.N}_dz10_k*_i0-{len(p)}_p*of*.npz'], 'deep': [f'm_full_N{a.N}_dz10_k*_i0-174_p*of*.npz', f'm_lean_N{a.N}_dz10_k*_i*_p*of*.npz']}[a.set]
fs = [x for pt in pats for x in sorted(glob.glob(f'{a.out}/beam/{pt}'))]; assert fs, pats
print(f'gates file: w {a.w:g} um, N {a.N}, wavenumbers to {kmax:.4f} /um, smoothing {S:g} um; direct runs: {len(fs)} files')
for gn in g['groups']:
    gn = str(gn); X = {}; have = {}
    KK = np.unique(np.concatenate([np.load(f)['KK'] for f in fs])); KK = KK[KK <= kmax * 1.001]; profs = []
    for f in fs:
        d = np.load(f); grp = {str(x).split(':')[0]: str(x).split(':')[1].split(',') for x in d['groups']}
        if gn not in grp: continue
        ip = d['ip']; m = ip < len(p); kk = d['KK']; mk = kk <= kmax * 1.001; ik = np.array([int(np.argmin(abs(KK - x))) for x in kk[mk]])
        for pr in grp[gn]:
            j = grp[gn].index(pr)
            if pr not in X: X[pr] = [np.zeros((len(p), len(KK)), complex), np.zeros((len(p), len(KK)), complex)]; have[pr] = np.zeros((len(p), len(KK)), bool)
            X[pr][0][np.ix_(ip[m], ik)] = d[f'{gn}/G0d'][m][:, mk, 0]
            X[pr][1][np.ix_(ip[m], ik)] = 0.5 * (d[f'{gn}/M2dpar'][m][:, mk, 0, j] + d[f'{gn}/M2dperp'][m][:, mk, 0, j]); have[pr][np.ix_(ip[m], ik)] = True
    def path(Xk):
        Y = np.zeros((NF // 2 + 1, Xk.shape[1]), complex); Y[:len(Xk)] = Xk * win[:, None]
        return NF / T * np.fft.irfft(Y, n=NF, axis=0) * np.exp(12.0 / T * LL)[:, None]
    print(f'{gn}: kernel / direct - 1 per gate')
    print('| Z_g (um) | ' + ' | '.join(f'{z:g}' for z in ZZ[::max(1, len(ZZ) // 14)]) + ' |')
    for pr in X:
        if not have[pr].all(): print(f'   {pr}: direct runs incomplete on this line / range ({have[pr].sum()} of {have[pr].size}), skipped'); continue
        G0 = path(X[pr][0]); M2 = path(X[pr][1])
        big = (np.abs(G0) > FLOOR * np.abs(G0[:, :1])) | (np.abs(M2) > FLOOR * np.abs(M2[:, :1])); low = ~big; low2 = low & np.c_[low[:, 1:], np.ones(NF, bool)]
        first = np.where(low2.any(1), np.argmax(low2, axis=1), len(KK)); mask = np.arange(len(KK))[None, :] < first[:, None]
        A = lateral_weight(KK, (M2 * mask).T, a.w)[0]; Bq = lateral_weight(KK, (G0 * mask).T, a.w)[0]
        qd = np.array([A[(LL > 2 * (zc - HALF)) & (LL <= 2 * (zc + HALF))].mean() / Bq[(LL > 2 * (zc - HALF)) & (LL <= 2 * (zc + HALF))].mean() for zc in ZZ])
        s, _ = shear_coef(lambda z: vprime(z, pr)); qk = quad(g[f'{gn}/K'], s) / g[f'{gn}/G0']
        print(f'| {pr} | ' + ' | '.join(f'{x:+.1e}' for x in (qk / qd - 1)[::max(1, len(ZZ) // 14)]) + f' |   largest {abs(qk / qd - 1).max():.1e}')
