"""Thin slab with a short Bromwich period for the shallow gates (run_cte_beam.py --set shallow; CPU, about a minute
with 6 threads; Claude, 5 Dec 2026): D = 900 um with T = 8000 and 6000 um against the committed run (D = 2000 um,
T = 32000 um), N = 32, smoothing 50 um, k = 0, light and <Omega^2> along z per path length (Poiseuille)."""
import sys, os, glob, time
sys.path.insert(0, os.getcwd())
import numpy as np
from phasefn import GK, _TH
from cte_slab import SlabCTE, legendre_moments, pgrid, to_path
from cte_beam import BeamCTE
from run_cte_beam import vprime, MUS
N = 32; pdf = GK.matched(0.49, 0.96).pdf(_TH); gl = legendre_moments(pdf, 2 * N + 2); one = np.array([1.0])
S = SlabCTE(MUS, gl, N=N, D=900.0, dz=10.0, bottom='matched'); vp = vprime(S.z, 'pois'); B = BeamCTE(S, 4)
res = {}
for T in (8000.0, 6000.0):
    p, win = pgrid(T, 50.0); t0 = time.time(); G = []; M = []
    for b0 in range(0, len(p), 8):
        o = B.moments(p[b0:b0 + 8], 0.0, vp, order=2, muo=one, pdf=pdf); G.append(o['G0d'][:, 0]); M.append(o['M2d'][:, 0])
    l, g = to_path(np.concatenate(G), win, T, 16384); _, m = to_path(np.concatenate(M), win, T, 16384)
    res[T] = (l, g, m); print(f'T {T:g}: {len(p)} points, {time.time() - t0:.0f} s', flush=True)
# reference: the committed runs at T = 32000, s = 50 (k = 0 column, Poiseuille)
T0 = 32000.0; p0, win0 = pgrid(T0, 50.0); X = np.zeros(len(p0), complex); Y = np.zeros(len(p0), complex); have = np.zeros(len(p0), bool)
for f in sorted(glob.glob('results_cte/beam/m_full_N32_dz10_k0.04_i0-174_p*of12.npz')) + sorted(glob.glob('results_cte/beam/m_lean_N32_dz10_k0.04_i174-693_p*of18.npz')):
    d = np.load(f); ip = d['ip']; X[ip] = d['matched2000/G0d'][:, 0, 0]
    Y[ip] = 0.5 * (d['matched2000/M2dpar'][:, 0, 0, 0] + d['matched2000/M2dperp'][:, 0, 0, 0]); have[ip] = True
assert have.all()
l0, g0 = to_path(X, win0, T0, 65536); _, m0 = to_path(Y, win0, T0, 65536)
print(' Z_g    G0 ratio (T 8000 / ref)   <Omega^2> ratio    | the same for T 6000')
for zc in (50, 100, 200, 300, 400, 500, 600, 700, 750, 800, 850):
    row = []
    for T in (8000.0, 6000.0):
        # the inversion smooths F(l) exp(-sigma l), sigma = 12 / T: a Gaussian centred at l - sigma s^2 times
        # exp(sigma^2 s^2 / 2); compare at the same centre
        l, g, m = res[T]; sh = 12.0 / T * 2500.0; sh0 = 12.0 / T0 * 2500.0; c = np.exp(0.5 * 2500.0 * ((12.0 / T) ** 2 - (12.0 / T0) ** 2))
        gi = np.interp(2.0 * zc + sh, l, g.real); mi = np.interp(2.0 * zc + sh, l, m.real)
        gr = np.interp(2.0 * zc + sh0, l0, g0.real); mr = np.interp(2.0 * zc + sh0, l0, m0.real)
        row.append(f'{gi / gr / c - 1:+.2e}   {(mi / gi) / (mr / gr) - 1:+.2e}')
    print(f'{zc:5d}   ' + '    |   '.join(row))
