"""Correlation transfer with the lateral selection (cte_beam.py): flow profiles, backdrops, fourth moment and
convergence on the blood slab (CPU; Claude, 5 Dec 2026). Models doc section 12b. Follows compare_cte_beam.py (the
first attempt, kept as it was run).

Blood (GK alpha 0.49, g 0.96, mu_s 35/mm). The eigenmodes depend on the medium, p and k only, so one pass over the
points (p, k) serves all cases:
  set full   matched backdrop, 2 mm channel, 5 mm/s: Poiseuille (moments 2 and 4), skew0.8, skewexp, blunt3 (moment 2);
             static backdrop: Poiseuille (2 and 4), skewexp, blunt3; matched, 1 mm channel, 10 mm/s: Poiseuille
  set lean   matched: Poiseuille, skewexp; static: Poiseuille (moment 2; for the runs with more ordinates)
Wavenumbers k = 0 and 2.5e-4 * 2^(i/3) /um up to --kmax; azimuthal orders M(k) = 4 + 700 k (rounded up to even) to
0.02 /um, 20 + 8 log2(k / 0.02) above (see Mk).
Points on the Bromwich line: pgrid(T, s); a smaller s extends the line, the points of a coarser run are reused
(--pmin: first index to solve). --kfrom: only the wavenumbers above it (extension of a run to a larger kmax).

Stages
  solve   -> results_cte/beam/m_<set>_N<N>_dz<dz>_k<kmax>_i<pmin>-<pmax>[_p<i>of<n>].npz (.partial restart)
  report  -> see report_cte_beam.py
Usage: python run_cte_beam.py --set full --N 32 --kmax 0.04 --s 200 --part 0/6
       python run_cte_beam.py --set lean --N 32 --kmax 0.04 --s 50 --pmin 174 --part 0/6
       python run_cte_beam.py --set lean --N 32 --kmax 0.08 --kfrom 0.041 --s 200 --part 0/6
"""
import os, sys, math, argparse, time
sys.path.insert(0, os.getcwd())
import numpy as np
from phasefn import GK, _TH
from cte_slab import SlabCTE, legendre_moments, pgrid
from cte_beam import BeamCTE, fresh

MUS, DCH, VMAX = 35e-3, 2000.0, 5000.0
SETS = {'full': (('matched', 2000.0, (('pois', 4), ('skew0.8', 2), ('skewexp', 2), ('blunt3', 2))),
                 ('static', 2000.0, (('pois', 4), ('skewexp', 2), ('blunt3', 2))),
                 ('matched', 1000.0, (('D1000v10', 2),))),
        'lean': (('matched', 2000.0, (('pois', 2), ('skewexp', 2))),
                 ('static', 2000.0, (('pois', 2),))),
        # gates above 0.8 mm depth only: a path of length l goes no deeper than l / 2, so the first 900 um of the 2 mm
        # channel (profiles of the 2 mm channel, light lost below) give those gates exactly, for either backdrop; run
        # with --T 8000 (four times fewer points on the Bromwich line). test_cte_shallow.py: equal to the 2 mm slab
        # with T = 32000 to 1e-5 at 100 um and 1e-6 from 200 um at k = 0, once the comparison is made at the centre
        # l - sigma s^2 of the smoothing kernel (sigma = 12 / T differs between the runs)
        'shallow': (('matched', 900.0, (('pois', 4), ('skewexp', 2))),)}
KEYS = ('G0x', 'G0d', 'M2par', 'M2perp', 'M2dpar', 'M2dperp', 'M4x', 'M4d')
NG = 6; xg, wg = np.polynomial.legendre.leggauss(NG)
MUO = np.r_[1.0, 0.9 + 0.05 * (xg + 1)]; WMU = 0.05 * wg               # exit along z; Gauss nodes of the cone 0.9


def kgrid(kmax):
    return np.r_[0.0, 2.5e-4 * 2 ** (np.arange(int(round(3 * math.log2(kmax / 2.5e-4))) + 1) / 3)]


def Mk(k, madd=0, rule=2):
    """Highest azimuthal order at the wavenumber k: 4 + 700 k up to 0.02 /um; above it the need grows with log k only
    (20 + 8 log2(k / 0.02): 28 at 0.04, 36 at 0.08, 44 at 0.16 /um; test_cte_beam.py, test 17). rule=1: 4 + 700 k
    throughout, as the first runs to 0.04 /um were made (orders to 34 there, more than needed)."""
    M = 4 + 700 * k
    if rule == 2 and k > 0.02: M = min(M, 20 + 8 * math.log2(k / 0.02))
    return 2 * int(math.ceil(M / 2 - 1e-9)) + madd


def vprime(z, prof):
    """dv/dz (1/s) of the profiles of the gated MC runs (as compare_cte_gate.vprime): pois (1 - u^2), skew<s>
    (1 - u^2)(1 - s u), blunt3 1 - |u|^3, u = 2 z / D - 1; skewexp (1 - x)(1 - exp(-x / 0.1)), x = z / D; maximum 5 mm/s
    in the 2 mm channel; D<d>v<v>: Poiseuille in a channel of d um with maximum v mm/s."""
    z = np.asarray(z, float); x = z / DCH; u = 2 * x - 1
    if prof == 'pois': return -4 * VMAX * u / DCH
    if prof[0] == 'D': d, v = prof[1:].split('v'); d = float(d); v = 1e3 * float(v); return -4 * v * (2 * z / d - 1) / d
    if prof == 'blunt3': return VMAX * (2 / DCH) * (-3 * u * np.abs(u))
    if prof == 'skewexp':
        xx = np.linspace(0.0, 1.0, 20001); nrm = float(((1 - xx) * (1 - np.exp(-xx / 0.1))).max())
        return VMAX / DCH * (-(1 - np.exp(-x / 0.1)) + (1 - x) * np.exp(-x / 0.1) / 0.1) / nrm
    sk = float(prof[4:]); uu = np.linspace(-1, 1, 200001); nrm = float(((1 - uu * uu) * (1 - sk * uu)).max())
    return VMAX * (2 / DCH) * (-2 * u * (1 - sk * u) - sk * (1 - u * u)) / nrm


def gname(g):
    return f'{g[0]}{g[1]:g}'


def fbase(out, st, N, dz, kmax, madd=0):
    return f'{out}/beam/m_{st}_N{N}_dz{dz:g}_k{kmax:g}' + (f'_m{madd}' if madd else '')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--set', default='full')
    ap.add_argument('--N', type=int, default=32)
    ap.add_argument('--dz', type=float, default=10.0)
    ap.add_argument('--T', type=float, default=32000.0)
    ap.add_argument('--s', type=float, default=200.0)
    ap.add_argument('--pmin', type=int, default=0)
    ap.add_argument('--kmax', type=float, default=0.04)
    ap.add_argument('--madd', type=int, default=0, help='orders added to M(k) (convergence runs)')
    ap.add_argument('--kfrom', type=float, default=0.0, help='solve only the wavenumbers above this one (extension of a run to a larger kmax)')
    ap.add_argument('--batch', type=int, default=3)
    ap.add_argument('--part', default='0/1')
    ap.add_argument('--out', default='results_cte')
    ap.add_argument('--npts', type=int, default=0, help='stop after this many points (timing)')
    a = ap.parse_args()
    os.makedirs(f'{a.out}/beam', exist_ok=True)
    i0, npart = (int(x) for x in a.part.split('/'))
    pdf = GK.matched(0.49, 0.96).pdf(_TH); gl = legendre_moments(pdf, 2 * a.N + 2); KK = kgrid(a.kmax)
    if a.kfrom: KK = KK[KK > a.kfrom]
    groups = SETS[a.set]; SL = [SlabCTE(MUS, gl, N=a.N, D=g[1], dz=a.dz, bottom=g[0]) for g in groups]
    VP = [[vprime(S.z, pr) for pr, _ in g[2]] for S, g in zip(SL, groups)]; OD = [[o for _, o in g[2]] for g in groups]
    p, win = pgrid(a.T, a.s); sel = np.arange(a.pmin, len(p))[i0::npart]; t0 = time.time(); done = 0; acc = {}; BM = {}
    f = (fbase(a.out, a.set, a.N, a.dz, a.kmax, a.madd) + (f'_kf{a.kfrom:g}' if a.kfrom else '') + f'_i{a.pmin}-{len(p)}'
         + (f'_p{i0}of{npart}' if npart > 1 else '') + '.npz')
    fpart = f[:-4] + '.partial'
    print(f'set {a.set}, N {a.N}, {SL[0].nz} cells, delta-M fraction {SL[0].fdm:.2e}, {len(sel)} of {len(p)} points (from {a.pmin}), '
          f'{len(KK)} wavenumbers {KK[0]:.4f} to {KK[-1]:.4f} /um, orders {Mk(KK[0], a.madd)}..{Mk(KK[-1], a.madd)}', flush=True)
    if os.path.exists(fpart):
        with open(fpart, 'rb') as fh:
            d = np.load(fh); ok = float(d['T']) == a.T and np.array_equal(d['sel'], sel) and len(d['KK']) == len(KK)
            if ok: acc = {k: [d[k]] for k in d.files if '/' in k}; done = int(d['done'])
        print(f'   continuing after {done} points' if ok else '   partial file of another grid: ignored', flush=True)
    for b0 in range(done, len(sel), a.batch):
        pb = p[sel[b0:b0 + a.batch]]; row = {}; tk = []
        for kq in KK:
            t1 = time.time(); M = Mk(kq, a.madd)
            if M not in BM: BM[M] = [BeamCTE(S, M) for S in SL]
            sE, sO = BM[M][0].modes(pb, kq, 'e'), BM[M][0].modes(pb, kq, 'o')
            for ig, g in enumerate(groups):
                o = BM[M][ig].moments(pb, kq, VP[ig], order=OD[ig], muo=MUO, pdf=pdf, modes=(sE, sO) if ig == 0 else (fresh(sE), fresh(sO)))
                for k in KEYS:
                    if k not in o: continue
                    x = o[k] if k in ('G0x', 'G0d') else np.moveaxis(o[k], 0, -1)       # profiles on the last axis
                    row.setdefault(f'{gname(g)}/{k}', []).append(x)
            tk.append(time.time() - t1)
        for k, v in row.items(): acc.setdefault(k, []).append(np.stack(v, 1))          # (B, nk, ..)
        nd = min(b0 + a.batch, len(sel))
        with open(fpart, 'wb') as fh:
            np.savez(fh, T=a.T, sel=sel, KK=KK, done=nd, **{k: np.concatenate(v) for k, v in acc.items()})
        print(f'   {nd} / {len(sel)}  {time.time() - t0:.0f} s' + ('  per k: ' + ' '.join(f'{x:.1f}' for x in tk) if b0 == done else ''), flush=True)
        if a.npts and nd >= a.npts: sys.exit()
    np.savez(f, ip=sel, T=a.T, KK=KK, muo=MUO, N=a.N, dz=a.dz,
             groups=np.array([gname(g) + ':' + ','.join(pr for pr, _ in g[2]) for g in groups]), **{k: np.concatenate(v) for k, v in acc.items()})
    if os.path.exists(fpart): os.remove(fpart)
    print('saved', f, flush=True)
