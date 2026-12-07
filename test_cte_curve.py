"""Checks of cte_curve.py (CPU, minutes):
1. detected parts of A^n F0 against BeamCTE.moments: 2 m_2 = M2dpar (flow along k), M2dperp (across), 24 (m_4(0) / 4 +
   m_4(90) / 4 + m_4(45) / 2) = M4d; the odd orders vanish at k = 0 (at k > 0 they do not at a single direction; they
   cancel between phi_k and pi - phi_k, which `curve` uses by taking the mean of the lags tau and -tau)
2. the Krylov solution (mean of tau and -tau) at one direction against the even terms of the series Sum (i tau)^n m_n
   at small lags (k <= 0.004 /um; lags 20 and 60 us)
3. convergence with the number of Krylov vectors at the lags of the gated MC to 0.24 ms (residual, change of G)
4. the quadrature over the direction of k

    python test_cte_curve.py [--N 16] [--dz 20] [--bottom matched] [--profile pois]"""
import argparse, math, time
import numpy as np
from phasefn import GK, _TH
from cte_slab import SlabCTE, legendre_moments, pgrid
from cte_beam import BeamCTE
from cte_curve import CurveCTE
from run_cte_beam import Mk, MUS, vprime

ap = argparse.ArgumentParser()
ap.add_argument('--N', type=int, default=16); ap.add_argument('--dz', type=float, default=20.0)
ap.add_argument('--bottom', default='matched'); ap.add_argument('--profile', default='pois'); ap.add_argument('--D', type=float, default=2000.0)
ap.add_argument('--T', type=float, default=32000.0); ap.add_argument('--s', type=float, default=200.0)
a = ap.parse_args()
pdf = GK.matched(0.49, 0.96).pdf(_TH); gl = legendre_moments(pdf, 2 * a.N + 2)
S = SlabCTE(MUS, gl, N=a.N, D=a.D, dz=a.dz, bottom=a.bottom); vp = vprime(S.z, a.profile)
pb, win = pgrid(a.T, a.s); P = np.r_[pb[[0, 10, 40]], 1e-3, 3e-4]
TAUS = 2e-6 * (1e4 ** (np.arange(26) / 25))                         # the lags of the gated MC (2 us .. 20 ms)
print(f'N {a.N}, {S.nz} cells, {a.bottom}, {a.profile}; p = ' + ' '.join(f'{x:.2e}' for x in P), flush=True)
worst = {}
for kq in (0.0, 0.004, 0.0403):
    M = Mk(kq); bm = BeamCTE(S, M); cv = CurveCTE(bm); t0 = time.time()
    md = (bm.modes(P, kq, 'e'), bm.modes(P, kq, 'o'))
    mo = bm.moments(P, kq, vp, order=4, muo=1.0, pdf=pdf, modes=md)
    s0 = cv.series(P, kq, vp, 8, 0.0, pdf=pdf, modes=md); s9 = cv.series(P, kq, vp, 4, 0.5 * math.pi, pdf=pdf, modes=md)
    s4 = cv.series(P, kq, vp, 4, 0.25 * math.pi, pdf=pdf, modes=md)
    e = [abs(2 * s0[2] / mo['M2dpar'][:, 0] - 1).max(), abs(2 * s9[2] / mo['M2dperp'][:, 0] - 1).max(),
         abs(24 * (0.25 * s0[4] + 0.25 * s9[4] + 0.5 * s4[4]) / mo['M4d'][:, 0] - 1).max(),
         abs(s0[1] / s0[0]).max() * math.sqrt(abs(s0[0] / s0[2]).max())]
    print(f'k = {kq:g} /um (M = {M}): 1. M2 along {e[0]:.1e}, across {e[1]:.1e}, M4 {e[2]:.1e}; m_1 / sqrt(m_0 m_2) {e[3]:.1e}', flush=True)
    if kq > 0.01: print(f'   {time.time() - t0:.0f} s', flush=True); continue
    # 2. small lags: tau with tau^2 m_2 / m_0 = 0.01 and 0.1 (per p: use the first p for the scale)
    ts = np.array([2e-5, 6e-5]); s3 = cv.series(P, kq, vp, 8, 0.3, pdf=pdf, modes=md)
    c0 = cv.curve(P, kq, vp, ts, alphas=[0.3], nmax=16, tol=1e-12, pdf=pdf, modes=md)
    ser = (mo['G0d'][:, 0] - s3[0])[:, None] + sum((1j * ts[None, :]) ** n * s3[n][:, None] for n in range(0, 9, 2))
    e2 = abs(c0['G'][:, 0] / ser - 1).max(0)
    print(f'   2. Krylov / series - 1 at 20, 60 us: {e2[0]:.1e}, {e2[1]:.1e} (even terms to order 8; tau^2 m_2 / m_0 = {abs(ts[1] ** 2 * s3[2] / s3[0]).max():.2f} at 60 us; {c0["nvec"][0]} vectors, residual {c0["res"].max():.1e})', flush=True)
    # 3. convergence at the MC lags to 1.1 ms
    tm = TAUS[TAUS < 2.5e-4]; ref = None; line = []
    for nm in (6, 10, 16, 24, 36):
        t1 = time.time(); o = cv.curve(P, kq, vp, tm, alphas=[0.3], nmax=nm, tol=0.0, pdf=pdf, modes=md); G = o['G'][:, 0]
        line.append((nm, o['res'].max(), G, time.time() - t1))
    ref = line[-1][2]
    print('   3. vectors: residual, largest |G - G(36)| / G0 over the lags to 0.24 ms: ' +
          '; '.join(f'{nm}: {r:.1e}, {abs(G - ref).max() / abs(ref[:, :1]).max():.1e} ({t:.0f} s)' for nm, r, G, t in line[:-1]), flush=True)
    print('      |G / G0| at tau = 0.055, 0.12, 0.24 ms (p = 1e-3 /um): ' + ' '.join(f'{abs(ref[3, i] / mo["G0d"][3, 0]):.4f}' for i in (np.argmin(abs(tm - 5.5e-5)), np.argmin(abs(tm - 1.2e-4)), np.argmin(abs(tm - 2.4e-4)))), flush=True)
    # 4. quadrature over the direction of k
    o2 = cv.curve(P, kq, vp, tm[:3], nalpha=2, nmax=6, tol=1e-3, pdf=pdf, modes=md); m2r = mo['M2dpar'][:, 0] if kq == 0 else 0.5 * (mo['M2dpar'][:, 0] + mo['M2dperp'][:, 0])
    print(f'   second moment from the Krylov matrix (two directions) / BeamCTE.moments - 1: {abs(o2["M2"] / m2r - 1).max():.1e}', flush=True)
    if kq > 0:
        gs = [cv.curve(P, kq, vp, tm, nalpha=na, nmax=36, tol=1e-9, pdf=pdf, modes=md)['G'] for na in (1, 2, 3, 4, 6)]
        print('   4. mean over the direction, |G(n) - G(6)| / G0: ' + ', '.join(f'n = {na}: {abs(g - gs[-1]).max() / abs(gs[-1][:, :1]).max():.1e}' for na, g in zip((1, 2, 3, 4), gs)), flush=True)
    print(f'   {time.time() - t0:.0f} s', flush=True)
