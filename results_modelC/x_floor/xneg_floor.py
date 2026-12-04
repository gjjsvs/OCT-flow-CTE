"""Source of the floor of the dressed-beam intensity (model_b.Dressed) at large rho: the linear interpolation of
b_f(rho) on its 0.05 um grid (kinks in kappa at spacing 0.05 K0 / (z - z'), images at rho ~ 20 (z - z')), or the
z' trapezoid (dz 5 um)? Real-space I(rho, z) for variants; then X of the negative scores of xneg_diag with the best."""
import sys, os, math, time
sys.path.insert(0, os.getcwd())
import numpy as np
from scipy.special import j0
from model_b import Dressed, kernel_cut
from model_c_path import WidePaths
from run_model_c import _medium

pdf, med = _medium('blood', 0.49, 3000.0)
t0 = time.time()
rho0, b0 = kernel_cut(pdf, 20.0)                       # production: 0.05 um grid
rho1, b1 = kernel_cut(pdf, 20.0, nr=40001)             # 0.005 um
print(f'kernel_cut fine: {time.time() - t0:.0f} s; max |b1 - b0| on the coarse nodes {np.abs(b1[::10] - b0).max():.1e}',
      flush=True)
rr = np.linspace(0, 3000, 1501)
zs = (25, 50, 100, 300, 1000)


def floor(D, lab):
    kk = D.kap; wk = np.gradient(kk) * kk / (2 * math.pi)
    out = []
    for zz in zs:
        iz = int(round(zz / D.dz))
        Ir = (D.I[iz][None, :] * j0(kk[None, :] * rr[:, None]) * wk[None, :]).sum(axis=1)
        far = rr >= 500
        out.append(f'{np.abs(Ir[far]).max() / Ir[0]:.0e}/{Ir[far].min() / Ir[0]:+.0e}')
    print(f'{lab:34s} ' + '  '.join(f'z{zz}: {o}' for zz, o in zip(zs, out)), flush=True)


print('max |I(rho >= 0.5 mm)| / I(0) and min I(rho >= 0.5 mm) / I(0), real space, kappa grid nk 3600')
for lab, (rho, b, dz) in (('production (drho 0.05, dz 5)', (rho0, b0, 5.0)),
                          ('drho 0.005, dz 5', (rho1, b1, 5.0)),
                          ('drho 0.05, dz 1', (rho0, b0, 1.0)),
                          ('drho 0.005, dz 1', (rho1, b1, 1.0))):
    t1 = time.time()
    D = Dressed(med.mus, rho, b, 1000.0, dz=dz, w0=30.0, nk=3600)
    floor(D, lab + f' ({time.time() - t1:.0f} s)')
