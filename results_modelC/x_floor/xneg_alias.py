"""kappa aliasing of X at large d: production table (b_f 0.05 um, sinh grid nk 900) against b_f 0.005 um with nk 7200,
for all scores at Z_g >= 1.5 mm of xneg_scores.npz (2^15 straight chains). Band totals, negative share, and the share
of the chain-sum variance carried by the scores that change; brute-force check of the worst ones."""
import sys, os, math, time
sys.path.insert(0, os.getcwd())
import numpy as np
from scipy.special import j0
from model_b import Dressed, kernel_cut
from run_model_c import _medium
from model_c_path import WidePaths

sp = os.path.dirname(os.path.abspath(__file__))
S = np.load(os.path.join(sp, 'xneg_scores.npz'))
z1, zn, dd, Ws, Zs, cs = S['z1'], S['zn'], S['d'], S['W'], S['Zg'], S['ch']
pdf, med = _medium('blood', 0.49, 3000.0)
vf = lambda z: np.zeros_like(z)
C = WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=3000.0, gpu=False)
t0 = time.time()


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
Df = Dressed(med.mus, rho1, b1, 3000.0, dz=5.0, w0=30.0, nk=7200)
print(f'table {time.time() - t0:.0f} s', flush=True)
m = Zs >= 1500
Xp = Xq(C.WE.D, z1[m], zn[m], dd[m]); Xf = Xq(Df, z1[m], zn[m], dd[m])
X0 = Xq(Df, z1[m], zn[m], np.zeros(m.sum()))
print(f'X {time.time() - t0:.0f} s', flush=True)
Wp = Ws[m]; Wf = Wp * Xf / Xp; Z = Zs[m]; c = cs[m]
ch_ = np.abs(Wf - Wp) > 0.1 * np.abs(Wp)
print(f'Z_g >= 1.5 mm: {m.sum()} scores; negative prod {np.mean(Wp < 0)*100:.2f} % -> fine {np.mean(Wf < 0)*100:.2f} %; '
      f'changed by > 10 %: {ch_.mean()*100:.2f} %')
print('band       sum W fine/prod - 1   W<0 share prod -> fine   variance fine/prod   variance share of changed (prod)')
for a, b in ((1500, 2000), (2000, 2500), (2500, 3000)):
    k = (Z >= a) & (Z < b)
    vp = (np.bincount(c[k], weights=Wp[k]) ** 2).sum(); vf_ = (np.bincount(c[k], weights=Wf[k]) ** 2).sum()
    vb = (np.bincount(c[k & ch_], weights=Wp[k & ch_]) ** 2).sum()
    print(f'{a/1e3:.1f}-{b/1e3:.1f} mm   {Wf[k].sum() / Wp[k].sum() - 1:+.2e}            '
          f'{-Wp[k & (Wp < 0)].sum() / Wp[k].sum():.1e} -> {-Wf[k & (Wf < 0)].sum() / Wf[k].sum():.1e}        '
          f'{vf_ / vp:.4f}               {vb / vp:.1e}')
o = np.argsort(Wp)[:5]
print('worst production negatives: X/X0 production -> fine table (nk 7200, b_f 0.005)')
for i in o:
    print(f'  z1 {z1[m][i]:4.0f} zn {zn[m][i]:4.0f} d {dd[m][i]:5.0f}: {Xp[i] / X0[i]:+.2e} -> {Xf[i] / X0[i]:+.2e}')
print(f'done {time.time() - t0:.0f} s')
