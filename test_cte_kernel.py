"""Checks of BeamCTE.kernel_basis and of the amplitude refactor of the closing step (CPU, a few minutes; Claude,
6 Dec 2026).
 1  `moments` after the refactor (SlabCTE._hom / amps_grid) against the stored run of 5 Dec (same p, k): rounding
 2  projection of the test profiles' shear rate on the basis (cte_kernel.shear_coef)
 3  s^T K s against `moments` (exit along z) at points of the Bromwich line and wavenumbers: thin slab (matched),
    Poiseuille and skewexp; flow along and across k
 4  the same on the 2 mm slab, matched and static backdrop (Poiseuille, blunt3)
 5  grid: dz = 10 against 5 um for the kernel and for `moments`
Usage: python test_cte_kernel.py [--N 32]
"""
import sys, os, glob, time, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
from phasefn import GK, _TH
from cte_slab import SlabCTE, legendre_moments, pgrid
from cte_beam import BeamCTE
from run_cte_beam import vprime, MUS, Mk
from cte_kernel import shear_basis, shear_coef, quad

ap = argparse.ArgumentParser(); ap.add_argument('--N', type=int, default=32); a = ap.parse_args(); N = a.N
pdf = GK.matched(0.49, 0.96).pdf(_TH); gl = legendre_moments(pdf, 2 * N + 2); one = np.array([1.0])
p8, _ = pgrid(8000.0, 50.0); p32, _ = pgrid(32000.0, 200.0)

print('1  moments() against the stored shallow run (N = 32, Poiseuille, exit along z)')
fs = sorted(glob.glob('results_cte/beam/m_shallow_N32_dz10_k0.16_i0-174_p0of9.npz'))
if fs and N == 32:
    d = np.load(fs[0]); ip = d['ip'][:3]; KKf = d['KK']; S = SlabCTE(MUS, gl, N=N, D=900.0, dz=10.0, bottom='matched'); vp = [vprime(S.z, 'pois'), vprime(S.z, 'skewexp')]
    for ik in (0, 13, 19):
        kq = float(KKf[ik]); o = BeamCTE(S, Mk(kq)).moments(p8[ip], kq, vp, order=[4, 2], muo=one, pdf=pdf)
        e = [abs(o['G0d'][:, 0] / d['matched900/G0d'][:3, ik, 0] - 1).max(), abs(o['M2dpar'][:, :, 0].T / d['matched900/M2dpar'][:3, ik, 0] - 1).max(),
             abs(o['M2dperp'][:, :, 0].T / d['matched900/M2dperp'][:3, ik, 0] - 1).max(), abs(o['M4d'][0, :, 0] / d['matched900/M4d'][:3, ik, 0, 0] - 1).max()]
        print(f'   k {kq:.4f}: largest relative difference G0 {e[0]:.1e}, M2par {e[1]:.1e}, M2perp {e[2]:.1e}, M4 {e[3]:.1e}', flush=True)
        assert max(e) < (1e-9 if os.environ.get('MKL_NUM_THREADS') == '1' else 1e-5)   # the stored run was made with one thread; rounding of the eigenmodes grows with k
else: print('   skipped (no stored run, or N != 32)')

print('2  projection of the shear rate on the basis (largest error / max |v\'|)')
SC = {}
for pr in ('pois', 'skew0.8', 'skewexp', 'blunt3'):
    SC[pr], err = shear_coef(lambda z, pr=pr: vprime(z, pr)); print(f'   {pr:8s} {err:.1e}')
    assert err < (1e-10 if pr in ('pois', 'skew0.8') else 2e-3)

def compare(S, profs, pts, tag):
    HB = shear_basis(S.z); worst = 0.0
    for kq, ips, pp in pts:
        B = BeamCTE(S, Mk(kq)); t0 = time.time(); md = (B.modes(pp[ips], kq, 'e'), B.modes(pp[ips], kq, 'o')); t1 = time.time()
        o = B.moments(pp[ips], kq, [vprime(S.z, pr) for pr in profs], order=2, muo=one, pdf=pdf, modes=md); t2 = time.time()
        K = B.kernel_basis(pp[ips], kq, HB, pdf=pdf, modes=md); t3 = time.time()
        asym = max(abs(K[k] - K[k].transpose(0, 2, 1)).max() / abs(K[k]).max() for k in ('Kpar', 'Kperp'))
        for i, pr in enumerate(profs):
            e0 = abs(K['G0d'] / o['G0d'][:, 0] - 1).max()
            ea = abs(quad(K['Kpar'], SC[pr]) / o['M2dpar'][i, :, 0] - 1); eb = abs(quad(K['Kperp'], SC[pr]) / o['M2dperp'][i, :, 0] - 1)
            worst = max(worst, ea.max(), eb.max())
            print(f'   {tag} k {kq:.4f} points {list(ips)} {pr:8s}: G0 {e0:.1e}; along k ' + ' '.join(f'{x:.1e}' for x in ea) + '; across k ' + ' '.join(f'{x:.1e}' for x in eb)
                  + (f'; asymmetry {asym:.1e}; modes {t1 - t0:.1f} s, moments {t2 - t1:.1f} s, kernel {t3 - t2:.1f} s' if i == 0 else ''), flush=True)
    return worst

print('3  kernel against moments(), thin slab (relative difference of M2 per point of the Bromwich line)')
S9 = SlabCTE(MUS, gl, N=N, D=900.0, dz=10.0, bottom='matched')
w3 = compare(S9, ('pois', 'skewexp'), [(0.0, [0, 20, 60], p8), (0.0, [100, 140, 173], p8), (0.0101, [0, 40, 100], p8), (0.0403, [0, 40, 100], p8)], 'D 900')
print('4  2 mm slab, matched and static backdrop')
w4 = 0.0
for bot in ('matched', 'static'):
    S2 = SlabCTE(MUS, gl, N=N, D=2000.0, dz=10.0, bottom=bot)
    w4 = max(w4, compare(S2, ('pois', 'blunt3', 'skewexp'), [(0.0, [0, 40, 120], p32), (0.0101, [0, 40, 120], p32)], bot))
print('5  grid: dz = 10 against 5 um, thin slab, Poiseuille, k = 0.0101 /um')
kq = 0.0101; ips = [0, 40, 100, 140]; r = {}
for dz in (10.0, 5.0):
    S = SlabCTE(MUS, gl, N=N, D=900.0, dz=dz, bottom='matched'); B = BeamCTE(S, Mk(kq)); md = (B.modes(p8[ips], kq, 'e'), B.modes(p8[ips], kq, 'o'))
    o = B.moments(p8[ips], kq, vprime(S.z, 'pois'), order=2, muo=one, pdf=pdf, modes=md); K = B.kernel_basis(p8[ips], kq, shear_basis(S.z), pdf=pdf, modes=md)
    r[dz] = (o['M2dpar'][:, 0], quad(K['Kpar'], SC['pois']))
print('   moments, dz 10 / 5 - 1: ' + ' '.join(f'{abs(x):.1e}' for x in r[10.0][0] / r[5.0][0] - 1))
print('   kernel,  dz 10 / 5 - 1: ' + ' '.join(f'{abs(x):.1e}' for x in r[10.0][1] / r[5.0][1] - 1))
print('   kernel / moments - 1 at dz 5: ' + ' '.join(f'{abs(x):.1e}' for x in r[5.0][1] / r[5.0][0] - 1))
print(f'worst kernel / moments - 1: thin slab {w3:.1e}, 2 mm slab {w4:.1e}')
