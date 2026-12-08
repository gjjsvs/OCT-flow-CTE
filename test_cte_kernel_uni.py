"""Check of the width-independent kernel basis (cte_kernel.py, basis 'uni'; CPU; Claude, 8 Dec 2026).

The kernel of the 3.5 mm blood slab is computed on clamped cubic B-splines with uniform knots that do not know the
channel width D. A channel is a profile with v' = 0 beyond D; its jump at the wall is projected on the splines by least
squares. This script measures what that costs, per gate: the quadratic form s^T K s of G0 <Omega^2> on the whole
Bromwich line at single transverse wavenumbers (k = 0 is the laterally integrated problem), inverted to path length and
binned in gates as cte_kernel.py --stage gates does, with knots every 100, 50 and 25 um, for walls on a knot and
between knots, relative to the finest. (Single points of the line are misleading: at high frequency the transform of a
thin channel nearly cancels, and the low-frequency end is dominated by the deep gates.)

    python test_cte_kernel_uni.py --stage solve --h 50 --part i/n      (one process per part; results_cte/kernel/unitest_*.npz)
    python test_cte_kernel_uni.py --stage gates [--h 100 50 25]
"""
import os, sys, glob, time, argparse
sys.path.insert(0, os.getcwd())
import numpy as np

HI = 3500.0


def profiles():
    """name: shear rate as a function of z (um/s per um), v_max = 5 mm/s; zero beyond the wall at D."""
    from run_cte_beam import vprime
    P = {}
    for D in (500.0, 530.0, 1000.0, 1012.0, 1975.0, 2000.0, 3000.0):
        P[f'pois D={D:g}'] = (lambda z, D=D: -5000.0 * 4.0 * (2 * z / D - 1) / D * (z <= D))
    P['skewexp D=2000'] = lambda z: vprime(z, 'skewexp') * (z <= 2000.0)
    P['blunt3 D=2000'] = lambda z: vprime(z, 'blunt3') * (z <= 2000.0)
    return P


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', default='solve'); ap.add_argument('--N', type=int, default=32); ap.add_argument('--dz', type=float, default=10.0)
    ap.add_argument('--h', type=float, nargs='+', default=[100.0, 50.0, 25.0]); ap.add_argument('--part', default='0/1'); ap.add_argument('--batch', type=int, default=8)
    ap.add_argument('--k', type=float, nargs='+', default=[0.0, 0.0101]); ap.add_argument('--T', type=float, default=16000.0); ap.add_argument('--s', type=float, default=50.0)
    ap.add_argument('--out', default='results_cte/kernel')
    a = ap.parse_args()
    from cte_slab import pgrid
    from run_cte_beam import kgrid, Mk, MUS
    p, win = pgrid(a.T, a.s); KKg = kgrid(0.08); KK = [float(KKg[np.argmin(abs(KKg - k))]) for k in a.k]; P = profiles()

    if a.stage == 'solve':
        from phasefn import GK, _TH
        from cte_slab import SlabCTE, legendre_moments
        from cte_beam import BeamCTE
        from cte_kernel import bspl
        i0, npart = (int(x) for x in a.part.split('/')); sel = np.arange(len(p))[i0::npart]
        pdf = GK.matched(0.49, 0.96).pdf(_TH); gl = legendre_moments(pdf, 2 * a.N + 2)
        SL = SlabCTE(MUS, gl, N=a.N, D=HI, dz=a.dz, bottom='matched'); zf = np.linspace(0.0, HI, 35001)
        for h in a.h:
            kn = np.arange(h, HI - h / 2, h); HB = bspl(SL.z, kn, 0.0, HI); Hf = bspl(zf, kn, 0.0, HI).T
            S = {n: np.linalg.lstsq(Hf, f(zf), rcond=None)[0] for n, f in P.items()}; t0 = time.time(); out = {}
            for ik, kq in enumerate(KK):
                B = BeamCTE(SL, Mk(kq)); Q = {n: [] for n in P}; G0 = []
                for b0 in range(0, len(sel), a.batch):
                    o = B.kernel_basis(p[sel[b0:b0 + a.batch]], kq, HB, pdf=pdf); K = 0.5 * (o['Kpar'] + o['Kperp']); K = 0.5 * (K + K.transpose(0, 2, 1)); G0.append(o['G0d'])
                    for n, s in S.items(): Q[n].append(np.einsum('bkl,k,l->b', K, s, s))
                out[f'k{ik}/G0'] = np.concatenate(G0)
                for n in P: out[f'k{ik}/{n}'] = np.concatenate(Q[n])
            np.savez(f'{a.out}/unitest_h{h:g}_p{i0}of{npart}.npz', ip=sel, T=a.T, KK=np.array(KK), **out)
            print(f'knots {h:g} um ({len(HB)} functions): {len(sel)} points, {time.time() - t0:.0f} s', flush=True)

    if a.stage == 'gates':
        NF = 65536; LL = np.arange(NF) * a.T / NF; ZZ = np.arange(100.0, 3301.0, 50.0); HALF = 25.0
        KEEP = LL <= 2 * (ZZ[-1] + HALF) + 1.0; l = LL[KEEP]; bins = [(l > 2 * (zc - HALF)) & (l <= 2 * (zc + HALF)) for zc in ZZ]

        def gate(Xp):
            Y = np.zeros(NF // 2 + 1, complex); Y[:len(Xp)] = Xp * win
            F = (NF / a.T * np.fft.irfft(Y, n=NF) * np.exp(12.0 / a.T * LL))[KEEP]
            return np.array([F[b].mean() for b in bins])

        R = {}
        for h in a.h:
            fs = sorted(glob.glob(f'{a.out}/unitest_h{h:g}_p*of*.npz')); assert fs, h; X = {}; have = np.zeros(len(p), bool)
            for f in fs:
                d = np.load(f); ip = d['ip']; have[ip] = True
                for k in (x for x in d.files if '/' in x):
                    X.setdefault(k, np.zeros(len(p), complex))[ip] = d[k]
            assert have.all(), (h, have.sum())
            R[h] = {k: gate(v) for k, v in X.items()}
        href = min(a.h); show = [100.0, 200.0, 300.0, 400.0, 450.0, 500.0, 550.0, 600.0, 700.0, 900.0, 1000.0, 1050.0, 1100.0, 1300.0, 1900.0, 2000.0, 2050.0, 2100.0, 2500.0, 3000.0, 3300.0]
        ig = [int(np.argmin(abs(ZZ - z))) for z in show]
        print(f'# Knot spacing of the width-independent basis: G0 <Omega^2> per gate, knots h against knots {href:g} um (test_cte_kernel_uni.py)\n')
        print(f'3.5 mm blood slab, N = {a.N}, single transverse wavenumbers, T = {a.T:g} um, s = {a.s:g} um, bins +-{HALF:g} um. Entries: Q_h / Q_{href:g} - 1 in %.\n')
        for ik, kq in enumerate(KK):
            for h in (x for x in a.h if x != href):
                print(f'## k = {kq:.4f} /um, h = {h:g} um\n'); print('| profile | ' + ' | '.join(f'{z:g}' for z in show) + ' | largest, all gates |'); print('|---' * (len(show) + 2) + '|')
                for n in P:
                    e = 100 * (R[h][f'k{ik}/{n}'] / R[href][f'k{ik}/{n}'] - 1)
                    print(f'| {n} | ' + ' | '.join(f'{x:+.2f}' for x in e[ig]) + f' | {np.abs(e).max():.2f} at {ZZ[np.argmax(np.abs(e))]:g} |')
                print()
        print('## <Omega^2> per gate at k = 0, finest basis (1/s^2), for orientation\n'); print('| profile | ' + ' | '.join(f'{z:g}' for z in show) + ' |'); print('|---' * (len(show) + 1) + '|')
        for n in P: print(f'| {n} | ' + ' | '.join(f'{x:.3e}' for x in (R[href][f'k0/{n}'] / R[href]['k0/G0'])[ig]) + ' |')
