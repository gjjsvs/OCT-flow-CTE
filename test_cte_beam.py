"""Checks of cte_beam.py (correlation transfer at a transverse wavenumber; CPU). Numbering continues test_cte_dir.py.
12  k = 0: the stacked system reproduces SlabCTE (light, second moment, all exit directions and single directions),
    for flow along and across k
13  unscattered flights at k > 0 against Bessel functions: a source in one azimuthal order, flight with the lateral
    phase exp(-i k t sin(theta) cos(phi')), projected on the orders (both sectors); convergence with the highest order M
14  blood slab: convergence of the detected light and second moment with M at wavenumbers up to --kmax
15  blood slab: the same at the orders used by compare_cte_beam.py (M = 4 + 700 k), against the number of ordinates N
    and the grid
Usage: python test_cte_beam.py [--quick] [--kmax 0.02]
"""
import sys, os, math, argparse, time
sys.path.insert(0, os.getcwd())
import numpy as np
from scipy.special import jv
from phasefn import HG, GK, _TH
from cte_slab import SlabCTE, legendre_moments
from cte_beam import BeamCTE, couplings

ap = argparse.ArgumentParser()
ap.add_argument('--quick', action='store_true')
ap.add_argument('--kmax', type=float, default=0.02)
ap.add_argument('--N', type=int, default=32, help='ordinates per hemisphere of test 14')
a = ap.parse_args()
t0 = time.time()
MUS, D = 0.03, 300.0
pdfh = HG(0.8).pdf(_TH)
vp = lambda z, d=D: -4 * 5000.0 * (2 * z / d - 1) / d
rel = lambda x, y: float(np.max(np.abs(np.asarray(x) / np.asarray(y) - 1)))

print('12. k = 0 against SlabCTE (slab 300 um, mu_s 0.03 /um, HG 0.8, Poiseuille)')
p = np.array([1e-3, 1e-3 + 0.02j, 4e-3 + 0.1j]); muo = np.array([1.0, 0.95, 0.6])
for N, M in ((16, 2), (16, 5), (32, 3)):
    S = SlabCTE(MUS, legendre_moments(pdfh, 2 * N + 2), N=N, D=D, dz=4.0); B = BeamCTE(S, M)
    r = S.moments(p, vp(S.z), order=2, muo=muo, pdf=pdfh); o = B.moments(p, 0.0, vp(S.z), muo=muo, pdf=pdfh)
    print(f'   N {N} M {M}: |beam / slab - 1|: G0x {rel(o["G0x"], r["G0x"]):.1e}, M2 along {rel(o["M2par"], r["M2x"]):.1e}, across {rel(o["M2perp"], r["M2x"]):.1e}; '
          f'single directions: G0d {rel(o["G0d"], r["G0d"]):.1e}, M2d along {rel(o["M2dpar"], r["M2d"]):.1e}, across {rel(o["M2dperp"], r["M2d"]):.1e}')

print('13. unscattered flights at k > 0 against Bessel functions (slab 300 um, c = mu_s + p, source exp(-c z) in one order)')
N = 8; S = SlabCTE(MUS, legendre_moments(pdfh, 2 * N + 2), N=N, D=D, dz=10.0, scatter=False)
pp = np.array([2e-3 + 0.01j]); c = S.mus + pp[0]
xg, wg = np.polynomial.legendre.leggauss(600)


def flight(kq, bess):
    """Int dt exp(-c z') exp(-c t) bess(kq sin(theta) t) over the flight to the node z from z' = z -+ mu t inside the
    slab, for all ordinates and nodes: (2N, nz + 1)."""
    out = np.zeros((2 * N, len(S.z)), complex)
    for j, mu in enumerate(S.mu):
        for n, z in enumerate(S.z):
            tmax = (z if mu > 0 else D - z) / abs(mu)
            if tmax <= 0: continue
            t = 0.5 * tmax * (xg + 1); zs = z - mu * t
            out[j, n] = 0.5 * tmax * np.sum(wg * np.exp(-c * zs - c * t) * bess(kq * math.sqrt(1 - mu * mu) * t))
    return out


CASES = (('even: source in order 0 -> order 0, J0', 'e', 0, 0, lambda x: jv(0, x)),
         ('even: source in order 0 -> order 1, -2i J1', 'e', 0, 1, lambda x: -2j * jv(1, x)),
         ('even: source in order 1 -> order 1, J0 - J2', 'e', 1, 1, lambda x: jv(0, x) - jv(2, x)),
         ('odd: source in order 1 -> order 1, J0 + J2', 'o', 1, 1, lambda x: jv(0, x) + jv(2, x)),
         ('odd: source in order 1 -> order 2, -i (J1 + J3)', 'o', 1, 2, lambda x: -1j * (jv(1, x) + jv(3, x))))
for kq in ((0.01,) if a.quick else (0.003, 0.01, 0.03)):
    print(f'   k = {kq} /um (k D = {kq * D:g}); largest deviation over ordinates and nodes, relative to the largest value')
    for name, par, m_in, m_out, bess in CASES:
        ref = flight(kq, bess); line = []
        for M in ((4, 8, 16) if a.quick else (4, 8, 16, 24)):
            B = BeamCTE(S, M); big, ms = B.sec[par]; nm = len(ms)
            sy = B.modes(pp, kq, par); q = np.zeros((1, 2 * big.N, 1), complex); q[0, B.ix(ms.index(m_in), nm), 0] = 1.0
            F, _ = big.solve_exp(sy, q, np.array([[c]]))
            f = F[0, B.ix(ms.index(m_out), nm)]
            line.append(f'M {M}: {np.max(np.abs(f - ref)) / np.max(np.abs(ref)):.1e}')
        print(f'      {name}: ' + ', '.join(line))

print(f'14. blood slab (GK alpha 0.49, g 0.96, mu_s 35/mm, 2 mm Poiseuille, 5 mm/s, matched), N = {a.N}, grid 10 um: orders M')
pf = GK.matched(0.49, 0.96); pdf = pf.pdf(_TH); N = a.N
S = SlabCTE(35e-3, legendre_moments(pdf, 2 * N + 2), N=N, D=2000.0, dz=10.0)
pb = np.array([3.75e-4, 3.75e-4 + 20 * 1.96e-4j, 3.75e-4 + 60 * 1.96e-4j]); vpb = vp(S.z, 2000.0); one = np.array([1.0])
r0 = S.moments(pb, vpb, order=2, muo=one, pdf=pdf)
print(f'   p = 3.75e-4 + i w, w = 0, 3.9e-3, 1.2e-2 /um; exit along z: G0d and M2 / G0 (mean of flow along and across k); k = 0: '
      f'G0d {np.array2string(np.abs(r0["G0d"][:, 0]), precision=5)}, M2d / G0d {np.array2string(np.abs(r0["M2d"][:, 0] / r0["G0d"][:, 0]), precision=4)}')
Ms = (2, 4, 6) if a.quick else (4, 8, 12, 16, 24, 32)
for kq in ((a.kmax,) if a.quick else (a.kmax / 8, a.kmax / 2, a.kmax)):
    prev = None; print(f'   k = {kq:g} /um (k / mu_s = {kq / 35e-3:.2f})')
    for M in Ms:
        t1 = time.time(); o = BeamCTE(S, M).moments(pb, kq, vpb, muo=one, pdf=pdf)
        g = o['G0d'][:, 0]; q = 0.5 * (o['M2dpar'] + o['M2dperp'])[:, 0] / g; x = o['G0x']; qx = 0.5 * (o['M2par'] + o['M2perp']) / x
        an = (o['M2dpar'] / o['M2dperp'])[:, 0]
        s = (f'      M {M:2d}: G0d / G0d(k = 0) {np.array2string(np.abs(g / r0["G0d"][:, 0]), precision=5)}, <Omega^2> / k = 0 '
             f'{np.array2string(np.abs(q / (r0["M2d"][:, 0] / r0["G0d"][:, 0])), precision=5)}, along / across {np.array2string(np.abs(an), precision=4)}')
        if prev is not None:
            s += (f'; change from the previous M: G0d {np.max(np.abs(g / prev[0] - 1)):.1e}, <Omega^2> normal {np.max(np.abs(q / prev[1] - 1)):.1e}, '
                  f'all directions G0x {np.max(np.abs(x / prev[2] - 1)):.1e}, <Omega^2> {np.max(np.abs(qx / prev[3] - 1)):.1e}')
        print(s + f'  ({time.time() - t1:.0f} s)', flush=True); prev = (g, q, x, qx)
print('15. blood slab: ordinates N and grid at M = 4 + 700 k (rounded up to even); quantities at k relative to k = 0, exit along z and all directions')
for kq in ((0.01,) if a.quick else (0.005, 0.02)):
    M = 2 * int(math.ceil((4 + 700 * kq) / 2)); print(f'   k = {kq:g} /um, M = {M}'); prev = None
    for N, dz in (((16, 10.0), (32, 10.0)) if a.quick else ((32, 10.0), (32, 5.0), (48, 10.0), (64, 10.0))):
        t1 = time.time(); S = SlabCTE(35e-3, legendre_moments(pdf, 2 * N + 2), N=N, D=2000.0, dz=dz); vpb = vp(S.z, 2000.0)
        r = S.moments(pb, vpb, order=2, muo=one, pdf=pdf); o = BeamCTE(S, M).moments(pb, kq, vpb, muo=one, pdf=pdf)
        v = np.array([o['G0d'][:, 0] / r['G0d'][:, 0], 0.5 * (o['M2dpar'] + o['M2dperp'])[:, 0] / r['M2d'][:, 0],
                      o['G0x'] / r['G0x'], 0.5 * (o['M2par'] + o['M2perp']) / r['M2x']])
        s = (f'      N {N}, grid {dz:g} um: along z: light {np.array2string(np.abs(v[0]), precision=5)}, second moment {np.array2string(np.abs(v[1]), precision=5)}; '
             f'all directions: light {np.array2string(np.abs(v[2]), precision=5)}, second moment {np.array2string(np.abs(v[3]), precision=5)}')
        if prev is not None: s += '; largest change from the line above, relative to the k = 0 value: ' + ', '.join(f'{x:.1e}' for x in np.max(np.abs(v - prev), axis=1))
        print(s + f'  ({time.time() - t1:.0f} s)', flush=True); prev = v
print(f'done in {time.time() - t0:.0f} s')
