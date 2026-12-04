"""Impact of the dressed-beam floor (b_f linear interpolation on 0.05 um) on model-C scores: X with the production
table against X with b_f on 0.005 um, for all scores of 2^15 straight-leg chains (blood, theta_c 20, 3 mm medium)."""
import sys, os, math, time
sys.path.insert(0, os.getcwd())
import numpy as np
from scipy.special import j0
from model_b import Dressed, kernel_cut
from model_c_path import WidePaths
from run_model_c import _medium

pdf, med = _medium('blood', 0.49, 3000.0)
vf = lambda z: np.where((z >= 0) & (z <= 2000), 5000 * 4 * z * (2000 - z) / 2000 ** 2, 0.0)
C = WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=3000.0, gpu=False)
t0 = time.time()
r = C.run(np.array([0.0]), nchain=2 ** 15, batch=4096, Lmax=6100, dZ=50, seed=21, nstore=2 ** 15)
P = r['paths']
gid, z, d, W, Zg = P['gid'], P['z'].astype(float), P['d'].astype(float), P['W'], P['Zg'].astype(float)
start = np.r_[True, gid[1:] != gid[:-1]]; ch = np.cumsum(start) - 1
sc = W != 0
z1, zn, dd, Ws, Zs, cs = z[start][ch][sc], z[sc], d[sc], W[sc], Zg[sc], ch[sc]
print(f'chains {time.time() - t0:.0f} s, {sc.sum()} scores', flush=True)


def Xq(D, z1, zn, d, chunk=4000):
    kk = D.kap; wk = np.gradient(kk) * kk / (2 * math.pi); out = np.empty(len(z1))
    def I(zz):
        i = np.clip(zz / D.dz, 0, len(D.z) - 1.000001); i0 = i.astype(int); f = (i - i0)[:, None]
        return D.I[i0] * (1 - f) + D.I[i0 + 1] * f
    for i0 in range(0, len(z1), chunk):
        s = slice(i0, i0 + chunk)
        out[s] = (I(z1[s]) * I(zn[s]) * j0(kk[None, :] * d[s, None]) * wk[None, :]).sum(axis=1)
    return out


Xp = Xq(C.WE.D, z1, zn, dd)
rho1, b1 = kernel_cut(pdf, 20.0, nr=40001)
Df = Dressed(med.mus, rho1, b1, 3000.0, dz=5.0, w0=30.0)
Xf = Xq(Df, z1, zn, dd)
Wf = Ws * Xf / Xp
print(f'tables {time.time() - t0:.0f} s', flush=True)
print(f'negative scores: production {np.mean(Ws < 0)*100:.2f} %, fine b_f {np.mean(Wf < 0)*100:.2f} %')
big = np.abs(Wf - Ws) > 0.1 * np.abs(Ws)
print(f'scores whose W changes by > 10 %: {big.sum()} ({big.mean()*100:.2f} %)')
print('Z_g band      sum W fine/prod - 1   W<0 share prod -> fine     chain-sum variance fine/prod   '
      'share of prod variance from changed scores')
for a, b in ((0, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000)):
    m = (Zs >= a) & (Zs < b)
    # variance of the band total over chains: sum over chains of (chain's band sum)^2 (chains independent)
    vp = (np.bincount(cs[m], weights=Ws[m]) ** 2).sum(); vf_ = (np.bincount(cs[m], weights=Wf[m]) ** 2).sum()
    vb = (np.bincount(cs[m & big], weights=Ws[m & big]) ** 2).sum()
    print(f'{a/1e3:.1f}-{b/1e3:.1f} mm   {Wf[m].sum() / Ws[m].sum() - 1:+.2e}            '
          f'{-Ws[m & (Ws < 0)].sum() / Ws[m].sum():.1e} -> {-Wf[m & (Wf < 0)].sum() / Wf[m].sum():.1e}          '
          f'{vf_ / vp:.4f}                        {vb / vp:.1e}')
print(f'done {time.time() - t0:.0f} s')
