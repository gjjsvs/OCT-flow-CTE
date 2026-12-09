"""Kernel of the second moment of the correlation transfer in a basis of the shear rate (CPU; Claude, 6 Dec 2026).
Models doc section 12b; follows cte_beam.py (BeamCTE.kernel_basis) and run_cte_beam.py.

<Omega^2> of a gate is a quadratic form in the shear rate v'(z) = dv/dz (a uniform velocity gives no Doppler frequency
with a plane wave in and exit along z). With v'(z) = Sum_l s_l H_l(z),
    G0(Z_g) <Omega^2>(Z_g) = s^T K(Z_g) s,
K independent of the profile: one set of transport solves serves every profile, and the inversion needs no solves.

Basis H_l: clamped cubic B-splines on 0..D = 2 mm with the interior knots KNOTS (50 um apart at the walls, 100 um in
between; 25 functions). Smooth functions keep the cubic rules of the z grid accurate (hat functions would put kinks
inside the cells). Polynomial profiles to degree 4 in z are in the span exactly; `shear_coef` projects any other.
The thin slab of the shallow gates (run_cte_beam's set shallow, 900 um) uses the same functions on its nodes; those
that vanish above 900 um get zero rows.

Stages
  solve   BeamCTE.kernel_basis on the Bromwich line and the wavenumbers, as run_cte_beam.py
          -> results_cte/kernel/k_<set>_N<N>_dz<dz>_k<kmax>_i<pmin>-<pmax>[_p<i>of<n>].npz (.partial restart)
  gates   path-length inversion, lateral weight, gate bins -> results_cte/kernel/gates_<set>_N<N>_w<w>.npz
          (Z, G0 (ng,), K (ng, nh, nh) symmetric, per backdrop)
Usage: python cte_kernel.py --stage solve --set shallow --N 48 --kmax 0.16 --T 8000 --s 50 --part 0/9
       python cte_kernel.py --stage gates --set shallow --N 48

Sets for any channel width (8 Dec 2026): a blood slab of 3.5 mm on a basis that does not know the width, clamped cubic
B-splines on 0..3500 um with knots every 25 um to 1 mm and every 50 um below (93 functions, basis 'uni'). A channel of
width D is a profile with v' = 0 beyond D (its jump at the wall is projected on the splines by
`shear_coef(.., basis='uni')`); the gates above D do not see what lies below D, the gates below it are those of blood at
rest below the channel. Knot spacing: test_cte_kernel_uni.py (laterally integrated problem, per gate: uniform knots of
50 um against 25 um differ by at most 0.11 % for D = 0.5 mm, 0.02 % for 1 mm, nothing from 2 mm; 100 um: 1.6 % and 0.1 %).
  wshallow  900 um slab, T = 8000, s = 50, k to 0.16 /um, gates 100..850 um every 50 (use N = 48)
  wide      3500 um slab, T = 16000, s = 50, k to 0.08 /um, gates 800..3300 um every 50 (N = 32)

Other media (8 Dec 2026): --pf gk:<alpha> (Gegenbauer kernel with g = 0.96) or mie:<d> (PS spheres of d um, as
run_mc_gated.py --ps-d) and --mus (1/mm); file names carry _<pf>_mu<mus> when not the blood of the runs (gk:0.49, 35).
Forward checks at low cost: the basis 'prof' holds the shear rates of two profiles of the 2 mm channel (Poiseuille and
skewexp, 5 mm/s) instead of splines, so K is 2 x 2 and K[0, 0] / G0 is Poiseuille's <Omega^2>:
  pshallow  as wshallow (900 um slab, gates 100..850 um)
  pdeep     2 mm slab, matched and static backdrop, T = 16000, s = 50, k to 0.08 /um, gates 800..2300 um every 50
"""
import os, sys, glob, math, argparse, time
sys.path.insert(0, os.getcwd())
import numpy as np

DCH = 2000.0
KNOTS = np.r_[50.0, 100.0, np.arange(200.0, 1801.0, 100.0), 1900.0, 1950.0]      # interior knots of the shear-rate basis (um)
WBEAM = 31.5        # the beam's own lateral weight (um): w^2 = (w_1^2 + w_2^2) / 2 of the mode radius at entry and last collision
SETS = {'shallow': (('matched', 900.0),), 'deep': (('matched', 2000.0), ('static', 2000.0)),
        'wshallow': (('matched', 900.0),), 'wide': (('matched', 3500.0),),
        'pshallow': (('matched', 900.0),), 'pdeep': (('matched', 2000.0), ('static', 2000.0))}
PROFS = ('pois', 'skewexp')                                           # the functions of the basis 'prof'

BASES = {'ch2': (DCH, KNOTS), 'uni': (3500.0, np.r_[np.arange(25.0, 1000.1, 25.0), np.arange(1050.0, 3451.0, 50.0)]),      # name: (upper end of the basis, interior knots), um
         'prof': (DCH, np.zeros(0))}
CFG = {'shallow': dict(T=8000.0, S=50.0, kmax=0.16, gates=(100.0, 750.0, 50.0, 25.0), basis='ch2'),      # gates: first, last, step, half bin (um)
       'deep': dict(T=32000.0, S=200.0, kmax=0.08, gates=(900.0, 5900.0, 200.0, 100.0), basis='ch2'),
       'wshallow': dict(T=8000.0, S=50.0, kmax=0.16, gates=(100.0, 850.0, 50.0, 25.0), basis='uni'),      # 800, 850: overlap with wide (check of its k range)
       'wide': dict(T=16000.0, S=50.0, kmax=0.08, gates=(800.0, 3300.0, 50.0, 25.0), basis='uni'),
       'pshallow': dict(T=8000.0, S=50.0, kmax=0.16, gates=(100.0, 850.0, 50.0, 25.0), basis='prof'),
       'pdeep': dict(T=16000.0, S=50.0, kmax=0.08, gates=(800.0, 2300.0, 50.0, 25.0), basis='prof')}


def bspl(x, knots_inner, lo, hi, deriv=0):
    """Clamped cubic B-spline basis on [lo, hi] at x, its derivative (deriv=1) or its integral from lo (deriv=-1):
    (nbasis, len(x))."""
    from scipy.interpolate import BSpline
    t = np.r_[[lo] * 4, knots_inner, [hi] * 4]; n = len(t) - 4; x = np.clip(np.asarray(x, float), lo, hi)
    out = np.empty((n, len(x)))
    for i in range(n):
        c = np.zeros(n); c[i] = 1.0; sp = BSpline(t, c, 3, extrapolate=False)
        out[i] = np.nan_to_num((sp.antiderivative() if deriv < 0 else sp.derivative(deriv) if deriv else sp)(x))
    return out


def shear_basis(z, basis='ch2'):
    """H_l(z), (nh, len(z)); zero outside 0..hi of the basis (BASES; default the 2 mm channel's)."""
    hi, kn = BASES[basis]; z = np.asarray(z, float)
    if basis == 'prof':
        from run_cte_beam import vprime
        H = np.stack([vprime(z, pr) for pr in PROFS])
    else: H = bspl(z, kn, 0.0, hi)
    return H * ((z >= 0) & (z <= hi))[None, :]


def nbasis(basis):
    return len(PROFS) if basis == 'prof' else len(BASES[basis][1]) + 4


def phase_pdf(spec):
    """Phase function per unit solid angle on phasefn._TH: 'gk:<alpha>' (g = 0.96) or 'mie:<d um>' (PS spheres as in
    run_mc_gated.py: n_PS of Ma et al., n_m = 1.326, size spread 2 %)."""
    from phasefn import GK, _TH, mie_table
    kind, x = spec.split(':')
    if kind == 'gk': return GK.matched(float(x), 0.96).pdf(_TH)
    from mc_core import LAM0, NIDX
    n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
    t = mie_table(float(x), n_ps, NIDX, LAM0, cv=0.02); assert np.array_equal(t.theta, _TH)
    return t.p


def shear_coef(vp, nfine=8001, basis='ch2'):
    """Coefficients s of the shear rate vp (a function of z, or values on linspace(0, hi, nfine)) in the basis, by least
    squares; returns s and the largest error of the projection relative to max |v'| (for a profile with a wall inside
    the basis that error is the jump's, of order 1, and says nothing: compare quadratic forms instead)."""
    hi = BASES[basis][0]; z = np.linspace(0.0, hi, nfine); y = vp(z) if callable(vp) else np.asarray(vp, float)
    H = shear_basis(z, basis).T; s = np.linalg.lstsq(H, y, rcond=None)[0]
    return s, float(np.abs(H @ s - y).max() / np.abs(y).max())


def quad(K, s):
    """s^T K s over the last two axes of K."""
    return np.einsum('...kl,k,l->...', K, s, s)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', default='solve')
    ap.add_argument('--set', default='shallow')
    ap.add_argument('--N', type=int, default=32)
    ap.add_argument('--dz', type=float, default=10.0)
    ap.add_argument('--T', type=float, default=0.0, help='Bromwich period (um); default 8000 (shallow), 32000 (deep)')
    ap.add_argument('--s', type=float, default=0.0, help='smoothing in path length (um rms); default 50 (shallow), 200 (deep)')
    ap.add_argument('--pmin', type=int, default=0)
    ap.add_argument('--kmax', type=float, default=0.0, help='default 0.16 (shallow), 0.08 (deep)')
    ap.add_argument('--batch', type=int, default=3)
    ap.add_argument('--part', default='0/1')
    ap.add_argument('--w', type=float, default=WBEAM)
    ap.add_argument('--kcut', type=float, default=0.0, help='gates: use the wavenumbers up to this one only (range check; file name with _kc<kcut>)')
    ap.add_argument('--floor', type=float, default=1e-4, help='gates: noise floor of the wavenumber integral, relative to k = 0 (other values: file name with _f<floor>)')
    ap.add_argument('--out', default='results_cte')
    ap.add_argument('--npts', type=int, default=0, help='stop after this many points (timing)')
    ap.add_argument('--pf', default='gk:0.49', help='phase function: gk:<alpha> (g = 0.96) or mie:<d um> (PS spheres)')
    ap.add_argument('--mus', type=float, default=35.0, help='scattering coefficient (1/mm)')
    ap.add_argument('--kadd', default='', help='solve: extra wavenumbers name:klo:khi:dk (uniform; points within 0.15 dk of the standard grid left out) or name:klo:khi:g<n> (geometric refinement), '
                                               'files with _kx<name>; the standard grid is not solved in that call')
    ap.add_argument('--kuse', nargs='*', default=[], help='gates: names of the extra wavenumber sets to include (file name with _kx<names>)')
    a = ap.parse_args()
    MTAG = '' if (a.pf, a.mus) == ('gk:0.49', 35.0) else f"_{a.pf.replace(':', '')}_mu{a.mus:g}"
    os.makedirs(f'{a.out}/kernel', exist_ok=True)
    cfg = CFG[a.set]; BN = cfg['basis']; BKN = BASES[BN][1]
    T = a.T or cfg['T']; S = a.s or cfg['S']; kmax = a.kmax or cfg['kmax']
    from cte_slab import pgrid
    from run_cte_beam import kgrid, Mk, gname
    MUS = a.mus * 1e-3
    p, win = pgrid(T, S); KK = kgrid(kmax); groups = SETS[a.set]; KXT = ''
    if a.kadd and a.stage == 'solve':                                  # the lateral transform oscillates in k (period about 2 pi / (0.5 l)); the standard grid has a fixed ratio
        nm, klo, khi, dk = a.kadd.split(':'); KXT = f'_kx{nm}'
        if dk[0] == 'g':                                               # g<n>: the new points of the grid with 3 n per octave against the one with 3 n / 2 (g2: midpoints of the standard grid; g4: quarter points)
            n3 = 3 * int(dk[1:]); j = np.arange(1, 2 * n3 * 12, 2); kx = 2.5e-4 * 2.0 ** (j / n3); KK = kx[(kx >= float(klo)) & (kx <= float(khi))]
        else:
            kx = np.arange(float(klo), float(khi) + 1e-12, float(dk)); KK = kx[np.abs(kx[:, None] - KK[None, :]).min(1) > 0.15 * float(dk)]
    base = f'{a.out}/kernel/k_{a.set}{MTAG}_N{a.N}_dz{a.dz:g}_k{kmax:g}'

    if a.stage == 'solve':
        from cte_slab import SlabCTE, legendre_moments
        from cte_beam import BeamCTE, fresh
        i0, npart = (int(x) for x in a.part.split('/'))
        pdf = phase_pdf(a.pf); gl = legendre_moments(pdf, 2 * a.N + 2)
        SL = [SlabCTE(MUS, gl, N=a.N, D=g[1], dz=a.dz, bottom=g[0]) for g in groups]; HB = [shear_basis(S_.z, BN) for S_ in SL]
        HSEL = np.arange(len(HB[0]))
        if BN != 'ch2':                                                # only the functions that reach into the slab (the others are zero rows)
            HSEL = np.where(np.any([np.abs(h).max(1) > 0 for h in HB], axis=0))[0]; HB = [h[HSEL] for h in HB]
        sel = np.arange(a.pmin, len(p))[i0::npart]; t0 = time.time(); done = 0; acc = {}; BM = {}
        f = base + f'_i{a.pmin}-{len(p)}' + KXT + (f'_p{i0}of{npart}' if npart > 1 else '') + '.npz'; fpart = f[:-4] + '.partial'
        print(f'kernel, set {a.set}, {a.pf}, mu_s {a.mus:g} /mm, delta-M fraction {SL[0].fdm:.2e}, N {a.N}, {SL[0].nz} cells, {len(HB[0])} basis functions, {len(sel)} of {len(p)} points (from {a.pmin}), '
              f'{len(KK)} wavenumbers to {KK[-1]:.4f} /um, orders {Mk(KK[0])}..{Mk(KK[-1])}', flush=True)
        if os.path.exists(fpart):
            with open(fpart, 'rb') as fh:
                d = np.load(fh); ok = float(d['T']) == T and np.array_equal(d['sel'], sel) and np.array_equal(d['KK'], KK)
                if ok: acc = {k: [d[k]] for k in d.files if '/' in k}; done = int(d['done'])
            print(f'   continuing after {done} points' if ok else '   partial file of another grid: ignored', flush=True)
        for b0 in range(done, len(sel), a.batch):
            pb = p[sel[b0:b0 + a.batch]]; row = {}; tk = []
            for kq in KK:
                t1 = time.time(); M = Mk(kq)
                if M not in BM: BM[M] = [BeamCTE(S_, M) for S_ in SL]
                sE, sO = BM[M][0].modes(pb, kq, 'e'), BM[M][0].modes(pb, kq, 'o')
                for ig, g in enumerate(groups):
                    o = BM[M][ig].kernel_basis(pb, kq, HB[ig], pdf=pdf, modes=(sE, sO) if ig == 0 else (fresh(sE), fresh(sO)))
                    Kx = 0.5 * (o['Kpar'] + o['Kperp']); Kx = 0.5 * (Kx + Kx.transpose(0, 2, 1))       # mean over the direction of k, symmetrised
                    row.setdefault(f'{gname(g)}/G0d', []).append(o['G0d']); row.setdefault(f'{gname(g)}/K', []).append(Kx)
                tk.append(time.time() - t1)
            for k, v in row.items(): acc.setdefault(k, []).append(np.stack(v, 1))          # (B, nk, ..)
            nd = min(b0 + a.batch, len(sel))
            with open(fpart, 'wb') as fh:
                np.savez(fh, T=T, sel=sel, KK=KK, done=nd, **{k: np.concatenate(v) for k, v in acc.items()})
            print(f'   {nd} / {len(sel)}  {time.time() - t0:.0f} s' + ('  per k: ' + ' '.join(f'{x:.1f}' for x in tk) if b0 == done else ''), flush=True)
            if a.npts and nd >= a.npts: sys.exit()
        np.savez(f, ip=sel, T=T, KK=KK, N=a.N, dz=a.dz, knots=BKN, hsel=HSEL, groups=np.array([gname(g) for g in groups]),
                 **{k: np.concatenate(v) for k, v in acc.items()})
        if os.path.exists(fpart): os.remove(fpart)
        print('saved', f, flush=True)

    if a.stage == 'gates':
        from cte_beam import lateral_weight
        from run_cte_beam import vprime
        NF = 16384 if T <= 8000.0 else 65536; FLOOR = a.floor; LL = np.arange(NF) * T / NF
        z0, z1, dzg, HALF = cfg['gates']; ZZ = np.arange(z0, z1 + 1.0, dzg)
        NH = nbasis(BN)
        lmax = 2 * (ZZ[-1] + HALF) + 1.0; KEEP = LL <= lmax; l = LL[KEEP]
        fs = sorted(f for f in glob.glob(base + '_i*.npz') if '_kx' not in f or any(f'_kx{x}_' in f or f'_kx{x}.' in f for x in a.kuse)); assert fs, base
        KKa = np.unique(np.concatenate([np.load(f)['KK'] for f in fs])); nk = len(KKa); have = np.zeros((len(p), nk), bool); X = {}
        for f in fs:
            d = np.load(f); ip = d['ip']; m = ip < len(p); ik = np.array([int(np.argmin(abs(KKa - x))) for x in d['KK']])
            assert float(d['T']) == T and np.array_equal(d['knots'], BKN)
            hs = d['hsel'] if 'hsel' in d.files else np.arange(NH)
            for k in (x for x in d.files if '/' in x):
                if k.endswith('/K'):                                   # embed the functions computed into the full basis
                    if k not in X: X[k] = np.zeros((len(p), nk, NH, NH), complex)
                    X[k][np.ix_(ip[m], ik, hs, hs)] = d[k][m]
                else:
                    if k not in X: X[k] = np.zeros((len(p), nk) + d[k].shape[2:], complex)
                    X[k][np.ix_(ip[m], ik)] = d[k][m]
            have[np.ix_(ip[m], ik)] = True
        assert have.all(), f'{have.sum()} of {have.size} points (p, k)'
        if a.kcut: mkc = KKa <= a.kcut * 1.001; KKa = KKa[mkc]; nk = len(KKa); X = {k: v[:, mkc] for k, v in X.items()}
        bins = [(l > 2 * (zc - HALF)) & (l <= 2 * (zc + HALF)) for zc in ZZ]

        def path(Xk):
            """F(l) on the kept path lengths from the values on the Bromwich line (first axis), as cte_slab.to_path."""
            Y = np.zeros((NF // 2 + 1,) + Xk.shape[1:], complex); Y[:Xk.shape[0]] = Xk * win.reshape((-1,) + (1,) * (Xk.ndim - 1))
            F = NF / T * np.fft.irfft(Y, n=NF, axis=0)
            return (F * np.exp(12.0 / T * LL).reshape((-1,) + (1,) * (Xk.ndim - 1)))[KEEP]

        sp, _ = shear_coef(lambda z: vprime(z, 'pois') * (z <= DCH), basis=BN); out = {}      # Poiseuille in the 2 mm channel, for the noise floor
        for g in groups:
            gn = gname(g); G0 = path(X[f'{gn}/G0d']); Kx = X[f'{gn}/K']; nh = Kx.shape[-1]
            M2 = path(quad(Kx, sp))                                    # Poiseuille, for the noise floor (as report_cte_beam / compare_cte_shallow)
            big = (np.abs(G0) > FLOOR * np.abs(G0[:, :1])) | (np.abs(M2) > FLOOR * np.abs(M2[:, :1]))
            low = ~big; low2 = low & np.c_[low[:, 1:], np.ones(len(l), bool)]
            first = np.where(low2.any(1), np.argmax(low2, axis=1), nk); mask = (np.arange(nk)[None, :] < first[:, None]).astype(float)
            binned = lambda F: np.stack([(F * mask)[b].mean(0) for b in bins])      # (ng, nk): the weight integral is linear, so the bins can be taken first
            Gb = lateral_weight(KKa, binned(G0).T, a.w)[0]; Kb = np.zeros((len(ZZ), nh, nh))
            for i in range(nh):
                Fi = path(Kx[:, :, i, i:])                             # (L, nk, nh - i)
                for j in range(i, nh):
                    Kb[:, i, j] = Kb[:, j, i] = lateral_weight(KKa, binned(Fi[:, :, j - i]).T, a.w)[0]
            out[f'{gn}/G0'] = Gb; out[f'{gn}/K'] = Kb
            q = quad(Kb, sp) / Gb
            print(f'{gn}: <Omega^2> of Poiseuille per gate (1/s^2): ' + ' '.join(f'{z:g}: {x:.4e}' for z, x in zip(ZZ[::max(1, len(ZZ) // 8)], q[::max(1, len(ZZ) // 8)])), flush=True)
        fo = f'{a.out}/kernel/gates_{a.set}{MTAG}_N{a.N}_w{a.w:g}' + (f'_f{a.floor:g}' if a.floor != 1e-4 else '') + (f'_kc{a.kcut:g}' if a.kcut else '') + ('_kx' + ''.join(a.kuse) if a.kuse else '') + '.npz'
        np.savez(fo, KK=KKa, Z=ZZ, half=HALF, T=T, S=S, w=a.w, N=a.N, kmax=KKa[-1], knots=BKN, basis=BN, pf=a.pf, mus=a.mus, groups=np.array([gname(g) for g in groups]), **out)
        print('saved', fo, flush=True)
