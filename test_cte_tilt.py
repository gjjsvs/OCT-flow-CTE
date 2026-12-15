"""Checks of cte_tilt.py (CPU, minutes):
1. theta = 0 against cte_curve.CurveCTE at single directions of k: the even part in the lag equals CurveCTE's mean of
   tau and -tau; G0; the odd part (which CurveCTE discards) is reported
2. single plus double scattering at a tilted beam against a direct integral over the two collisions (flights without
   scattering in the operator, band-limited phase function, same ordinates; the integral uses the phases of the
   scatterers K0 (s_out - s_in).v, not the gauge of cte_tilt.py): checks source, detection, lateral phases, the gauge
   and the exit-leg phase at finite lags
3. symmetries in the direction of k with scattering (blood): alpha, -alpha, pi - alpha, pi + alpha
4. residual against the number of Krylov vectors at 20 degrees, lags to 0.24 ms
5. the report's path-length inversion with carrier demodulation on a synthetic signal G(l, tau) = a(l) exp(i W(l) tau)
   g_int(tau), W the single-scattering Doppler frequency at 20 degrees (independent of k and its direction): the
   demodulated |g| should return g_int, the plain smoothing the gradient term of the 200 um gate; 0 degrees: no change

    python test_cte_tilt.py [--tests 1 2 3 4]"""
import argparse, math, time
import numpy as np
from phasefn import GK, _TH
from cte_slab import SlabCTE, legendre_moments, pgrid, K0
from cte_beam import BeamCTE
from cte_curve import CurveCTE
from cte_tilt import TiltCTE
from run_cte_beam import Mk, MUS, vprime
from run_cte_tilt import vprof, SEXT

ap = argparse.ArgumentParser(); ap.add_argument('--tests', nargs='*', type=int, default=[1, 2, 3, 4]); a = ap.parse_args()
TAUS = 2e-6 * (1e4 ** (np.arange(26) / 25))

if 1 in a.tests or 3 in a.tests or 4 in a.tests:
    N = 16; pdf = GK.matched(0.49, 0.96).pdf(_TH); gl = legendre_moments(pdf, 2 * N + 2)
    S = SlabCTE(MUS, gl, N=N, D=2000.0, dz=20.0); vp = vprime(S.z, 'pois'); v = vprof(S.z, 'pois')
    pb, win = pgrid(8000.0, 200.0); P = np.r_[pb[[0, 10]], 1e-3]
    print(f'blood, N {N}, {S.nz} cells; v from vprof against the integral of vprime: {abs(np.cumsum(np.r_[0, 0.5 * (vp[1:] + vp[:-1]) * np.diff(S.z)]) - v).max():.2e} um/s', flush=True)

if 1 in a.tests:
    tm = TAUS[TAUS < 2.5e-4]
    for kq in (0.0, 0.004, 0.0403):
        t0 = time.time(); M = Mk(kq); bm = BeamCTE(S, M); md = (bm.modes(P, kq, 'e'), bm.modes(P, kq, 'o'))
        o0 = CurveCTE(bm).curve(P, kq, vp, tm, alphas=[0.3, 1.1], nmax=24, tol=1e-9, pdf=pdf, modes=md)
        o1 = TiltCTE(bm, 0.0).curve(P, kq, vp, v, tm, alphas=[0.3, 1.1], nmax=24, tol=1e-9, pdf=pdf, modes=md)
        nt = len(tm); ev = 0.5 * (o1['G'][:, :, :nt] + o1['G'][:, :, nt:]); od = 0.5 * (o1['G'][:, :, :nt] - o1['G'][:, :, nt:])
        sc = abs(o0['G0']).max()
        print(f'1. k = {kq:g} (M = {M}): |even - CurveCTE| / G0 {abs(ev - o0["G"]).max() / sc:.1e}, G0 {abs(o1["G0"] / o0["G0"][:, None] - 1).max():.1e}, '
              f'odd part / G0 {abs(od).max() / sc:.1e}; vectors {o0["nvec"]} / {o1["nvec"]}, residual {o1["res"].max():.1e}  ({time.time() - t0:.0f} s)', flush=True)

if 2 in a.tests:
    N = 6; D = 200.0; mus = 0.01; g6 = np.r_[0.6 ** np.arange(7), np.zeros(8)]; th = 15.0; alpha = 0.4; kq = 0.01; vmax = 5000.0
    S2 = SlabCTE(mus, g6, N=N, D=D, dz=2.0, scatter=False, deltam=False)
    z = S2.z; vq = lambda zz: vmax * 4 * (zz / D) * (1 - zz / D); vpq = vmax * 4 / D * (1 - 2 * z / D)
    P2 = np.array([0.002 + 0.003j, 0.01 + 0j]); ts = np.array([5e-5, 1e-4])
    Pf = lambda x: np.polynomial.legendre.legval(x, g6[:7] * (2 * np.arange(7) + 1) / 2)       # 2 pi p per steradian
    for psi in (0.0, 0.7):
        for M in (12, 18):
            bm = BeamCTE(S2, M); tl = TiltCTE(bm, th, psi)
            o = tl.curve(P2, kq, vpq, vq(z), ts, alphas=[alpha], nmax=30, tol=1e-11)
            G = np.c_[o['G0'][:, 0], o['G'][:, 0]]                                             # tau = 0, +ts, -ts
            if M == 12: Gm = G
        t2 = np.r_[0.0, ts, -ts]; mu0, s0 = math.cos(math.radians(th)), math.sin(math.radians(th)); phib = alpha + psi; s0x = s0 * math.cos(psi)
        xg, wg = np.polynomial.legendre.leggauss(160); nph = 128; ph = 2 * math.pi * np.arange(nph) / nph
        ref = np.zeros((len(P2), len(t2)), complex); ssr = np.zeros_like(ref)
        for ip, pp in enumerate(P2):
            c = mus + pp; lat = 1j * kq * s0 * math.cos(phib); kb = (c + lat) / mu0; ku = (c - lat) / mu0
            zs = 0.5 * D * (xg + 1); ws = 0.5 * D * wg
            ssr[ip] = mus * Pf(-1.0) * (ws[None, :] * np.exp(-(kb + ku) * zs)[None, :] * np.exp(-2j * K0 * s0x * t2[:, None] * vq(zs)[None, :])).sum(1)
            for i, mu in enumerate(S2.mu):
                sn = math.sqrt(1 - mu * mu)
                tmax = np.minimum(np.where(mu > 0, zs / mu, (D - zs) / -mu), 45.0 / c.real)   # (nz2,)
                t = 0.5 * tmax[:, None] * (xg[None, :] + 1); wt_ = 0.5 * tmax[:, None] * wg[None, :]   # (nz2, nt)
                z1 = zs[:, None] - mu * t
                cosS = mu * mu0 + sn * s0 * np.cos(ph - phib)                                   # (nph,)
                sx = sn * np.cos(ph - alpha)
                ang = Pf(cosS) * Pf(-cosS)                                                       # (nph,)
                for it, tau in enumerate(t2):
                    phase = np.exp(1j * tau * K0 * ((sx[:, None, None] - s0x) * vq(z1)[None] + (-s0x - sx[:, None, None]) * vq(zs)[None, :, None]))
                    inner = (wt_[None] * np.exp(-(c + 1j * kq * sn * np.cos(ph)[:, None, None]) * t[None]) * np.exp(-kb * z1)[None] * phase).sum(2)    # (nph, nz2)
                    ref[ip, it] += mus ** 2 * S2.wt[i] * (ang[:, None] * (ws * np.exp(-ku * zs))[None, :] * inner).sum() / nph
        tot = ref + ssr
        print(f'2. psi = {psi:g}: model / (single + double integral) - 1, largest over p and tau = 0, +-50, +-100 us: {abs(Gm / tot - 1).max():.1e}; '
              f'double scattering alone: {abs((Gm - ssr) / ref - 1).max():.1e}; M = 12 against 18: {abs(Gm / G - 1).max():.1e}; '
              f'|g| at 100 us {abs(tot[0, 2] / tot[0, 0]):.3f}, phase {np.angle(tot[0, 2] / tot[0, 0]):+.3f} rad, double / single {abs(ref[0, 0] / ssr[0, 0]):.3f}', flush=True)

if 3 in a.tests:
    tm = TAUS[TAUS < 2.5e-4][::3]; kq = 0.004; M = Mk(kq); bm = BeamCTE(S, M); md = (bm.modes(P, kq, 'e'), bm.modes(P, kq, 'o'))
    for pdf_ in (None, pdf):
        o = TiltCTE(bm, 10.0).curve(P, kq, vp, v, tm, alphas=[0.4, -0.4, math.pi - 0.4, math.pi + 0.4, 1.2], nmax=30, tol=1e-9, pdf=pdf_, modes=md)
        G = o['G']; sc = abs(o['G0']).max()
        print(f'3. 10 deg, k = {kq:g}, {"exact backward phase function" if pdf_ is not None else "series"}: |G(a) - G(-a)| / G0 {abs(G[:, 0] - G[:, 1]).max() / sc:.1e}, '
              f'pi - a: {abs(G[:, 0] - G[:, 2]).max() / sc:.1e}, pi + a: {abs(G[:, 0] - G[:, 3]).max() / sc:.1e}; '
              f'a = 0.4 against 1.2 (not a symmetry): {abs(G[:, 0] - G[:, 4]).max() / sc:.1e}', flush=True)

if 4 in a.tests:
    tm = TAUS[TAUS < 2.5e-4]; nt = len(tm)
    for kq in (0.0, 0.004, 0.0403):
        M = Mk(kq); bm = BeamCTE(S, M); md = (bm.modes(P, kq, 'e'), bm.modes(P, kq, 'o')); line = []
        for nm in (8, 12, 16, 24, 36):
            t1 = time.time(); o = TiltCTE(bm, 20.0).curve(P, kq, vp, v, tm, alphas=[0.4], nmax=nm, tol=0.0, pdf=pdf, modes=md)
            line.append((nm, o['res'].max(), o['G'][:, 0], time.time() - t1))
        ref = line[-1][2]; g = ref[2] / o['G0'][2, 0]
        print(f'4. 20 deg, k = {kq:g}: vectors: residual, |G - G(36)| / G0: ' + '; '.join(f'{nm}: {r:.1e}, {abs(G - ref).max() / abs(o["G0"]).max():.1e} ({t:.0f} s)' for nm, r, G, t in line[:-1]), flush=True)
        print(f'      p = 1e-3: |g| at 0.055, 0.12, 0.24 ms: ' + ' '.join(f'{abs(g[i]):.4f}' for i in (np.argmin(abs(tm - 5.5e-5)), np.argmin(abs(tm - 1.2e-4)), nt - 1))
              + '; phase (rad): ' + ' '.join(f'{np.angle(g[i]):+.3f}' for i in (np.argmin(abs(tm - 5.5e-5)), np.argmin(abs(tm - 1.2e-4)), nt - 1)), flush=True)

if 5 in a.tests:
    import os, sys, subprocess, tempfile
    from run_cte_curve import SETS, TAUS as TQ
    from run_cte_beam import kgrid
    st = SETS['mid']; T, S_ = st['T'], st['S']; p5, _ = pgrid(T, SEXT * S_); KK = kgrid(st['kmax']); tq = TQ[TQ <= 2.5e-4]; nt = len(tq); AL = np.array([0.4, 1.2, math.pi - 0.4, math.pi - 1.2])
    ll = np.arange(0.0, 60000.0, 0.5); amp = (ll / 300.0) ** 2 / (1 + (ll / 300.0) ** 2) * np.exp(-ll / 1500.0); gint = np.exp(-(tq / 3e-4) ** 2)
    row = {}
    for thd in (0.0, 20.0):
        th = math.radians(thd); W = -2 * K0 * math.sin(th) * vprof(np.minimum(0.5 * ll * math.cos(th), 2000.0), 'pois')
        Gh = np.empty((len(p5), 2 * nt), complex)
        for it, tau in enumerate(np.r_[tq, -tq]):
            Gh[:, it] = np.trapezoid(amp[None, :] * np.exp(1j * W[None, :] * tau - p5[:, None] * ll[None, :]), ll, axis=1) * gint[it % nt]
        G0h = np.trapezoid(amp[None, :] * np.exp(-p5[:, None] * ll[None, :]), ll, axis=1)
        row[f'pois_{thd:g}/G'] = np.broadcast_to(Gh[:, None, None, :], (len(p5), len(KK), 4, 2 * nt)).copy()
        row[f'pois_{thd:g}/G0'] = np.broadcast_to(G0h[:, None, None], (len(p5), len(KK), 4)).copy()
        row[f'pois_{thd:g}/res'] = np.zeros((len(p5), len(KK))); row[f'pois_{thd:g}/nvec'] = np.zeros((len(p5), len(KK)))
    tmp = tempfile.mkdtemp(); os.makedirs(tmp + '/tilt')
    np.savez(tmp + '/tilt/t_mid_N32_syn.npz', ip=np.arange(len(p5)), T=T, KK=KK, taus=tq, alphas=AL, N=32, dz=10.0, nalpha=2, nmax=0, tol=0.0, **row)
    for extra in ([], ['--nodemod']):
        r = subprocess.run([sys.executable, 'run_cte_tilt.py', '--stage', 'report', '--set', 'mid', '--N', '32', '--out', tmp, '--tag', 'syn'] + extra, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr[-2000:]
    d1 = np.load(tmp + '/tilt/tilt_mid_N32_syn.npz'); d2 = np.load(tmp + '/tilt/tilt_mid_N32_syn_nodemod.npz'); Z = d1['Z']; sel = Z <= 1900
    print(f'5. synthetic signal, gates {Z[sel][0]:.0f}-{Z[sel][-1]:.0f} um; 0 deg: |g / g_int - 1| demodulated {abs(d1["pois_0/g"][sel] / gint - 1).max():.1e}, plain {abs(d2["pois_0/g"][sel] / gint - 1).max():.1e}')
    th = math.radians(20.0); wt = -2 * K0 * math.sin(th) * vprof(Z * math.cos(th), 'pois')
    for nm, d in (('demodulated', d1), ('plain', d2)):
        g = d['pois_20/g'][sel]; ph = np.unwrap(np.angle(g), axis=1)
        print(f'   20 deg, {nm}: |g| / g_int at the last lag per gate: ' + ' '.join(f'{x:.3f}' for x in abs(g[:, -1]) / gint[-1]) + '; phase error at the last lag (rad): ' + ' '.join(f'{x:+.3f}' for x in ph[:, -1] - wt[sel] * tq[-1]))
