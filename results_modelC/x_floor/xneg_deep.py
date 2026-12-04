"""The negative weight at Z_g 1.5-3 mm that the fine b_f table does not remove: which scores, and is it in X itself
(brute-force kappa quadrature on a uniform grid) or in the table?"""
import sys, os, math, time
sys.path.insert(0, os.getcwd())
import numpy as np
from scipy.special import j0
from model_b import Dressed, kernel_cut
from model_c_path import WidePaths
from run_model_c import _medium

sp = os.path.dirname(os.path.abspath(__file__))
pdf, med = _medium('blood', 0.49, 3000.0)
vf = lambda z: np.where((z >= 0) & (z <= 2000), 5000 * 4 * z * (2000 - z) / 2000 ** 2, 0.0)
C = WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=3000.0, gpu=False)
cache = os.path.join(sp, 'xneg_scores.npz')
t0 = time.time()
if not os.path.exists(cache):
    r = C.run(np.array([0.0]), nchain=2 ** 15, batch=4096, Lmax=6100, dZ=50, seed=21, nstore=2 ** 15)
    P = r['paths']
    gid, z, d, W, Zg = P['gid'], P['z'].astype(float), P['d'].astype(float), P['W'], P['Zg'].astype(float)
    start = np.r_[True, gid[1:] != gid[:-1]]; ch = np.cumsum(start) - 1
    sc = W != 0
    np.savez(cache, z1=z[start][ch][sc], zn=z[sc], d=d[sc], W=W[sc], Zg=Zg[sc], ch=ch[sc], n=P['n'][sc])
S = np.load(cache)
z1, zn, dd, Ws, Zs, n = S['z1'], S['zn'], S['d'], S['W'], S['Zg'], S['n']
print(f'scores {len(Ws)} ({time.time() - t0:.0f} s)', flush=True)


def Xq(D, z1, zn, d, chunk=500):
    kk = D.kap; wk = np.gradient(kk) * kk / (2 * math.pi); out = np.empty(len(z1))
    def I(zz):
        i = np.clip(zz / D.dz, 0, len(D.z) - 1.000001); i0 = i.astype(int); f = (i - i0)[:, None]
        return D.I[i0] * (1 - f) + D.I[i0 + 1] * f
    for i0 in range(0, len(z1), chunk):
        s = slice(i0, i0 + chunk)
        out[s] = (I(z1[s]) * I(zn[s]) * j0(kk[None, :] * d[s, None]) * wk[None, :]).sum(axis=1)
    return out


rho1, b1 = kernel_cut(pdf, 20.0, nr=40001)
Df = Dressed(med.mus, rho1, b1, 3000.0, dz=5.0, w0=30.0)
m = (Zs >= 1500)
Xp = Xq(C.WE.D, z1[m], zn[m], dd[m]); Xf = Xq(Df, z1[m], zn[m], dd[m])
X0 = Xq(Df, z1[m], zn[m], np.zeros(m.sum()))
Wf = Ws[m] * Xf / Xp
negf = Wf < 0
print(f'Z_g >= 1.5 mm: {m.sum()} scores, {negf.sum()} negative with the fine table; their weight '
      f'{-Wf[negf].sum() / Wf.sum():.1e} of the total', flush=True)
o = np.argsort(Wf)[:15]
print(' Z_g    n    z1    zn     d   W/mean|W|   X_prod/X0   X_fine/X0')
mw = np.abs(Wf).mean()
for i in o:
    print(f'{Zs[m][i]:5.0f} {n[m][i]:4d} {z1[m][i]:5.0f} {zn[m][i]:5.0f} {dd[m][i]:5.0f} {Wf[i] / mw:+10.2e} '
          f'{Xp[i] / X0[i]:+10.2e} {Xf[i] / X0[i]:+10.2e}')

# brute force for the 15: uniform kappa grid, I(kappa, z) rebuilt on it by the Dressed recipe (fine b_f)
kmax = 0.4; nk = 200001
kk = np.linspace(0, kmax, nk)
zz_need = np.unique(np.r_[z1[m][o], zn[m][o]])


def I_exact(z, kk):
    """Dressed intensity at depth z (um) on the kappa grid kk, z' integral with 0.25 um steps, fine b_f."""
    wz = 30.0 * math.sqrt(1 + ((z - 1000.0) / (math.pi * 30.0 ** 2 * 1.326 / 1.31)) ** 2)
    zp = np.linspace(0, z, max(2, int(z / 0.25) + 1)); dzp = zp[1] - zp[0] if len(zp) > 1 else 0.0
    S = np.zeros_like(kk)
    for c in range(0, len(zp), 200):
        arg = kk[:, None] * (z - zp[None, c:c + 200]) / 6.3601
        integ = 1 - np.interp(arg, rho1, b1, right=0.0)
        wgt = np.full(integ.shape[1], dzp);
        if c == 0: wgt[0] *= 0.5
        if c + 200 >= len(zp): wgt[-1] *= 0.5
        S += integ @ wgt
    return np.exp(-kk ** 2 * wz ** 2 / 8 - C.mus * S)


from ehf_core import NIDX, LAM0
assert abs(2 * math.pi * NIDX / LAM0 - 6.3601) < 1e-3, 2 * math.pi * NIDX / LAM0
t1 = time.time()
print('brute force (uniform kappa grid 2e-6/um, z\' steps 0.25 um, fine b_f):', flush=True)
for i in o[:8]:
    I1 = I_exact(z1[m][i], kk); I2 = I_exact(zn[m][i], kk)
    w = np.full(nk, kk[1] - kk[0]) * kk / (2 * math.pi); w[-1] *= 0.5
    xb = (I1 * I2 * j0(kk * dd[m][i]) * w).sum(); x0 = (I1 * I2 * w).sum()
    print(f'  z1 {z1[m][i]:5.0f} zn {zn[m][i]:5.0f} d {dd[m][i]:5.0f}: X_brute/X0 {xb / x0:+.2e}  (table fine {Xf[i] / X0[i]:+.2e})',
          flush=True)
print(f'done {time.time() - t0:.0f} s')
