"""Why are some model-C score weights negative? X(z1, zn, d) = Int d^2rho I(rho, z1) I(rho + d, zn) >= 0 exactly.
CPU diagnostic (straight legs, blood, theta_c 20, 3 mm medium): which scores, how much weight, and whether a finer
kappa quadrature removes them."""
import sys, os, math, time
sys.path.insert(0, os.getcwd())
import numpy as np
from scipy.special import j0
from model_c_path import WidePaths
from model_b import Dressed
from run_model_c import _medium

N = int(sys.argv[1]) if len(sys.argv) > 1 else 2 ** 15
pdf, med = _medium('blood', 0.49, 3000.0)
vf = lambda z: np.where((z >= 0) & (z <= 2000), 5000 * 4 * z * (2000 - z) / 2000 ** 2, 0.0)
C = WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=3000.0, gpu=False)
t0 = time.time()
r = C.run(np.array([0.0]), nchain=N, batch=4096, Lmax=6100, dZ=50, seed=21, nstore=N)
P = r['paths']
print(f'run {N} chains: {time.time() - t0:.0f} s; mu_s {C.mus*1e3:.1f}/mm, mu_w {C.muw*1e3:.2f}/mm, '
      f'kappa grid nk {len(C.WE.D.kap)}, kmax {C.WE.D.kap[-1]:.3f}/um', flush=True)
gid, z, d, W, Zg = P['gid'], P['z'].astype(float), P['d'].astype(float), P['W'], P['Zg'].astype(float)
start = np.r_[True, gid[1:] != gid[:-1]]
ch = np.cumsum(start) - 1
z1c = z[start][ch]
sc = W != 0
z1, zn, dd, Ws, Zs = z1c[sc], z[sc], d[sc], W[sc], Zg[sc]
neg = Ws < 0
print(f'scores {sc.sum()}, negative {neg.sum()} ({neg.mean()*100:.2f} %); '
      f'sum W<0 / sum W>0 = {-Ws[neg].sum() / Ws[~neg].sum():.2e}', flush=True)

# production X recomputed from the stored (float32) z, d
Xp = C._X(z1, zn, dd)
X0 = C._X(z1, zn, np.zeros_like(dd))
print(f'sign(X recomputed) = sign(W) for {np.mean(np.sign(Xp) == np.sign(Ws))*100:.3f} % of scores')

# per Z_g band
for a, b in ((0, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000)):
    m = (Zs >= a) & (Zs < b)
    if m.sum():
        print(f'  Z_g {a/1e3:.1f}-{b/1e3:.1f} mm: {m.sum():6d} scores, {neg[m].mean()*100:5.2f} % negative, '
              f'sum W<0 / sum W = {Ws[m & neg].sum() / Ws[m].sum():+.2e}')

def pct(x, q=(5, 50, 95)):
    return ' / '.join(f'{v:.0f}' for v in np.percentile(x, q))
print('percentiles 5/50/95 (um):        negative scores        positive scores')
for name, x in (('z1', z1), ('zn', zn), ('d', dd), ('min(z1, zn)', np.minimum(z1, zn))):
    print(f'  {name:12s} {pct(x[neg]):>24s} {pct(x[~neg]):>24s}')
rel = Xp / X0
print(f'X / X(d = 0): negative scores median {np.median(rel[neg]):.1e}, min {rel[neg].min():.1e}; '
      f'positive scores median {np.median(rel[~neg]):.1e}')
print(f'|X| of negatives / median X of positives: median {np.median(-Xp[neg]) / np.median(Xp[~neg]):.1e}, '
      f'max {(-Xp[neg]).max() / np.median(Xp[~neg]):.1e}')

# finer kappa quadrature: 8x the points, same range; and twice the range
def Xq(D, z1, zn, d, chunk=2000):
    kk = D.kap; wk = np.gradient(kk) * kk / (2 * math.pi); out = np.empty(len(z1))
    def I(zz):
        i = np.clip(zz / D.dz, 0, len(D.z) - 1.000001); i0 = i.astype(int); f = (i - i0)[:, None]
        return D.I[i0] * (1 - f) + D.I[i0 + 1] * f
    for i0 in range(0, len(z1), chunk):
        s = slice(i0, i0 + chunk)
        out[s] = (I(z1[s]) * I(zn[s]) * j0(kk[None, :] * d[s, None]) * wk[None, :]).sum(axis=1)
    return out

rng = np.random.default_rng(0)
sub = np.r_[np.nonzero(neg)[0], rng.choice(np.nonzero(~neg)[0], min(3000, (~neg).sum()), replace=False)]
D0 = C.WE.D
for lab, kw in (('8x points', dict(nk=8 * 900)), ('8x points, 2x kmax', dict(nk=16 * 900, kmax=24.0 / 30.0))):
    t1 = time.time()
    Df = Dressed(med.mus, C.WE.rho, C.WE.bf, 3000.0, dz=D0.dz, w0=30.0, **kw)
    Xf = Xq(Df, z1[sub], zn[sub], dd[sub])
    nn = neg[sub]
    print(f'{lab} ({time.time() - t1:.0f} s): of the {nn.sum()} negative scores, {np.mean(Xf[nn] < 0)*100:.1f} % stay '
          f'negative; median X_fine / |X_prod| {np.median(Xf[nn] / np.abs(Xp[sub][nn])):+.2e}; positives: '
          f'max |X_fine / X_prod - 1| = {np.abs(Xf[~nn] / Xp[sub][~nn] - 1).max():.1e}', flush=True)

# real-space intensity of the dressed beam on the fine grid: any negative lobes?
Df = Dressed(med.mus, C.WE.rho, C.WE.bf, 3000.0, dz=D0.dz, w0=30.0, nk=8 * 900)
kk = Df.kap; wk = np.gradient(kk) * kk / (2 * math.pi)
rho = np.linspace(0, 3000, 3001)
print('real-space dressed intensity I(rho, z), fine grid: min / max over rho <= 3 mm')
for zz in (0, 25, 100, 300, 1000, 2000, 3000):
    iz = int(round(zz / Df.dz))
    Ir = np.array([(Df.I[iz] * j0(kk * r_) * wk).sum() for r_ in rho])
    print(f'  z = {zz:4d} um: min/max {Ir.min() / Ir.max():+.1e}; I(1 mm)/I(0) {Ir[1000] / Ir[0]:.1e}')
print(f'done {time.time() - t0:.0f} s')
