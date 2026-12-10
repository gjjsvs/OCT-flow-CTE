"""Whole curves g(Z_g, tau) from the correlation transfer at finite lag (cte_curve.py), per gate, against the gated MC.

    python run_cte_curve.py --stage solve --set deep --cases pois:matched skewexp:matched --N 32 --part i/n
    python run_cte_curve.py --stage report --set deep --N 32            -> results_cte/curve/curve_<set>_N<N>.md / .npz

Sets as cte_kernel.py: deep = 2 mm slab, Bromwich period 32000 um, smoothing 200 um, k to 0.08 /um, gates 900..5900 um
(bins +-100 um); shallow = 900 um slab (matched; exact for the gates above 0.8 mm), period 8000 um, smoothing 50 um,
k to 0.16 /um, gates 100..750 um (bins +-25 um); mid = the deep set with the period 8000 um, for the gates 900..2300 um
only (a quarter of the Laplace points) and lags to 0.5 ms; slean = the shallow set with the period 3200 um (0.4 of the points) and lags to 0.35 ms. Lags: those of the gated MC up to --taumax. The Krylov space per
(p, k, direction) grows until the residual at every lag is below --tol or --nmax vectors; the largest residual per
point is stored and reported. Profiles: those of run_cte_beam.vprime, or --prof name=fit.npz (the shear-rate
coefficients `s` of a fit of curve_model.py in the kernel's basis), for the outer iteration of the whole-curve fits.
Any channel width (8 Dec 2026; curve_wide.py): a profile file may name its basis (`basis` = 'uni', the depth basis of
cte_kernel.py, where a channel of width D is a profile with v' = 0 beyond D); the set wmid has the gates of the
width-independent kernel, 800..2300 um every 50 um (bins +-25 um, smoothing 50 um), and with --zmax z it stops at the
gate z on a slab of z + 100 um with a Bromwich period of about 3.4 (z + 25) um (file names with _z<z>). Use the static
backdrop with it: the slab then continues as medium at rest, as the kernel's.
CPU; run the parts as separate processes with MKL_NUM_THREADS=1."""
import os, sys, glob, math, time, argparse
import numpy as np

TAUS = 2e-6 * 10.0 ** (4 * np.arange(26) / 25)                      # the lags of the gated MC (s), without tau = 0
SETS = {'shallow': dict(slab=900.0, T=8000.0, S=50.0, kmax=0.16, taumax=7.5e-4, nmax=36, gates=(100.0, 750.0, 50.0, 25.0)),      # gates: first, last, step, half bin
        'deep': dict(slab=2000.0, T=32000.0, S=200.0, kmax=0.08, taumax=2.5e-4, nmax=24, gates=(900.0, 5900.0, 200.0, 100.0)),
        'mid': dict(slab=2000.0, T=8000.0, S=200.0, kmax=0.08, taumax=5.0e-4, nmax=36, gates=(900.0, 2300.0, 200.0, 100.0)),
        'slean': dict(slab=900.0, T=3200.0, S=50.0, kmax=0.16, taumax=3.5e-4, nmax=24, gates=(100.0, 750.0, 50.0, 25.0)),
        'wmid': dict(slab=2400.0, T=8000.0, S=50.0, kmax=0.08, taumax=5.0e-4, nmax=36, gates=(800.0, 2300.0, 50.0, 25.0))}

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', default='solve'); ap.add_argument('--set', default='deep')
    ap.add_argument('--cases', nargs='+', default=['pois:matched'], help='profile:backdrop')
    ap.add_argument('--N', type=int, default=32); ap.add_argument('--dz', type=float, default=10.0)
    ap.add_argument('--taumax', type=float, default=0.0, help='largest lag (s); default 2.5e-4 (deep), 5e-4 (mid), 7.5e-4 (shallow), 3.5e-4 (slean)')
    ap.add_argument('--nmax', type=int, default=0, help='largest Krylov space; default 24 (deep, slean), 36 (shallow, mid)')
    ap.add_argument('--nalpha', type=int, default=3); ap.add_argument('--tol', type=float, default=1e-5)
    ap.add_argument('--kmax', type=float, default=0.0); ap.add_argument('--batch', type=int, default=9); ap.add_argument('--part', default='0/1')
    ap.add_argument('--w', type=float, default=31.5); ap.add_argument('--floor', type=float, default=1e-4)
    ap.add_argument('--out', default='results_cte'); ap.add_argument('--npts', type=int, default=0); ap.add_argument('--tag', default='')
    ap.add_argument('--prof', nargs='*', default=[], help='name=file.npz: profiles from the shear-rate coefficients s of a fit (and its basis, default ch2)')
    ap.add_argument('--pf', default='gk:0.49', help='phase function, as cte_kernel.py: gk:<alpha> (g = 0.96) or mie:<d um> (PS spheres)')
    ap.add_argument('--mus', type=float, default=35.0, help='scattering coefficient (1/mm)'); ap.add_argument('--mc', default='', help='report: gated MC file to compare with (default: curve_shape_mc.MCF)')
    ap.add_argument('--kadd', default='', help='solve: extra wavenumbers only, name:klo:khi:dk or name:klo:khi:g<n> as cte_kernel.py (files with _kx<name>)')
    ap.add_argument('--kuse', nargs='*', default=[], help='report: names of the extra wavenumber sets to merge with the standard grid (output with _kx<names>)')
    ap.add_argument('--zmax', type=float, default=0.0, help='set wmid: deepest gate (um); slab zmax + 100 um, period 800 ceil(3.4 (zmax + 25) / 800) um')
    a = ap.parse_args(); os.makedirs(f'{a.out}/curve', exist_ok=True)
    st = dict(SETS[a.set])
    if a.zmax:
        assert a.set == 'wmid'; g = st['gates']
        st.update(slab=a.zmax + 100.0, T=800.0 * math.ceil(3.4 * (a.zmax + 25.0) / 800.0), gates=(g[0], a.zmax, g[2], g[3]))
    T, S, D = st['T'], st['S'], st['slab']
    kmax = a.kmax or st['kmax']; taumax = a.taumax or st['taumax']; nmax = a.nmax or st['nmax']
    from cte_slab import pgrid
    from run_cte_beam import kgrid, Mk, vprime
    MUS = a.mus * 1e-3; MTAG = '' if (a.pf, a.mus) == ('gk:0.49', 35.0) else f"_{a.pf.replace(':', '')}_mu{a.mus:g}"      # file names as cte_kernel.py
    p, win = pgrid(T, S); KK = kgrid(kmax); taus = TAUS[TAUS <= taumax]; KXT = ''
    if a.kadd and a.stage == 'solve':                                   # weak backscatter: the lateral transform oscillates in k and the standard grid is too coarse (results_cte/pf/SUMMARY_pf.md)
        nm, klo, khi, dk = a.kadd.split(':'); KXT = f'_kx{nm}'
        if dk.startswith('g'):
            n3 = 3 * int(dk[1:]); j = np.arange(1, 2 * n3 * 12, 2); kx = 2.5e-4 * 2.0 ** (j / n3); KK = kx[(kx >= float(klo)) & (kx <= float(khi))]
        else:
            kx = np.arange(float(klo), float(khi) + 1e-12, float(dk)); KK = kx[np.abs(kx[:, None] - KK[None, :]).min(1) > 0.15 * float(dk)]
    PROF = {}
    for x in a.prof:
        d_ = np.load(x.split('=', 1)[1]); PROF[x.split('=', 1)[0]] = (d_['s'], str(d_['basis']) if 'basis' in d_.files else 'ch2')

    def shear(z, pr):
        if pr not in PROF: return vprime(z, pr)
        from cte_kernel import shear_basis
        return shear_basis(z, PROF[pr][1]).T @ PROF[pr][0]
    ZT = f'_z{a.zmax:g}' if a.zmax else ''
    base = f'{a.out}/curve/c_{a.set}{ZT}{MTAG}_N{a.N}' + (f'_{a.tag}' if a.tag else '')

    if a.stage == 'solve':
        from cte_kernel import phase_pdf
        from cte_slab import SlabCTE, legendre_moments
        from cte_beam import BeamCTE, fresh
        from cte_curve import CurveCTE
        i0, npart = (int(x) for x in a.part.split('/'))
        pdf = phase_pdf(a.pf); gl = legendre_moments(pdf, 2 * a.N + 2)
        cases = [tuple(c.split(':')) for c in a.cases]; bds = sorted({c[1] for c in cases})
        SL = {bd: SlabCTE(MUS, gl, N=a.N, D=D, dz=a.dz, bottom=bd) for bd in bds}
        sel = np.arange(len(p))[i0::npart]; t0 = time.time(); done = 0; acc = {}; BM = {}
        f = base + KXT + (f'_p{i0}of{npart}' if npart > 1 else '') + '.npz'; fpart = f[:-4] + '.partial'
        print(f'curve, set {a.set}, {a.pf}, mu_s {a.mus:g} /mm, N {a.N}, {SL[bds[0]].nz} cells, cases {a.cases}, {len(sel)} of {len(p)} points, {len(KK)} wavenumbers to {KK[-1]:.4f} /um, '
              f'{len(taus)} lags to {taus[-1]:.2e} s, {a.nalpha} directions, up to {nmax} vectors, tol {a.tol:g}', flush=True)
        if os.path.exists(fpart):
            with open(fpart, 'rb') as fh:
                d = np.load(fh); ok = np.array_equal(d['sel'], sel) and len(d['KK']) == len(KK) and np.array_equal(d['taus'], taus)
                if ok: acc = {k: [d[k]] for k in d.files if '/' in k}; done = int(d['done'])
            print(f'   continuing after {done} points' if ok else '   partial file of another grid: ignored', flush=True)
        for b0 in range(done, len(sel), a.batch):
            pb = p[sel[b0:b0 + a.batch]]; row = {}; tk = []; nvk = []
            for kq in KK:
                t1 = time.time(); M = Mk(kq)
                if M not in BM: BM[M] = {bd: BeamCTE(SL[bd], M) for bd in bds}
                sE, sO = BM[M][bds[0]].modes(pb, kq, 'e'), BM[M][bds[0]].modes(pb, kq, 'o'); first = True; nv = 0
                for pr, bd in cases:
                    md = (sE, sO) if (first and bd == bds[0]) else (fresh(sE), fresh(sO)); first = False
                    o = CurveCTE(BM[M][bd]).curve(pb, kq, shear(SL[bd].z, pr), taus, nalpha=a.nalpha, nmax=nmax, tol=a.tol, pdf=pdf, modes=md)
                    key = f'{pr}_{bd}'; nv = max(nv, int(o['nvec'].max()))
                    row.setdefault(key + '/G', []).append(o['G']); row.setdefault(key + '/G0', []).append(o['G0']); row.setdefault(key + '/M2', []).append(o['M2'])
                    row.setdefault(key + '/res', []).append(o['res'].max(1)); row.setdefault(key + '/nvec', []).append(np.full(len(pb), o['nvec'].max()))
                tk.append(time.time() - t1); nvk.append(nv)
            for k, v in row.items(): acc.setdefault(k, []).append(np.stack(v, 1))          # (B, nk, ..)
            nd = min(b0 + a.batch, len(sel))
            with open(fpart, 'wb') as fh:
                np.savez(fh, sel=sel, KK=KK, taus=taus, done=nd, **{k: np.concatenate(v) for k, v in acc.items()})
            print(f'   {nd} / {len(sel)}  {time.time() - t0:.0f} s' + ('  per k: ' + ' '.join(f'{x:.0f}' for x in tk) + '  vectors: ' + ' '.join(str(x) for x in nvk) if b0 == done else ''), flush=True)
            if a.npts and nd >= a.npts: sys.exit()
        np.savez(f, ip=sel, T=T, KK=KK, taus=taus, N=a.N, dz=a.dz, nalpha=a.nalpha, nmax=nmax, tol=a.tol, **{k: np.concatenate(v) for k, v in acc.items()})
        if os.path.exists(fpart): os.remove(fpart)
        print('saved', f, flush=True)

    if a.stage == 'report':
        from cte_beam import lateral_weight
        from curve_shape_mc import MCF, LEV, curves, tau_at
        NF = 16384 if T <= 8000.0 else 65536; LL = np.arange(NF) * T / NF
        z0, z1, dzg, HALF = st['gates']; ZZ = np.arange(z0, z1 + 1.0, dzg)
        KEEP = LL <= 2 * (ZZ[-1] + HALF) + 1.0; l = LL[KEEP]
        def group(b):
            """All parts of one wavenumber set: wavenumbers, lags, arrays (Laplace point, wavenumber, ..), header of the first file."""
            fs = sorted(glob.glob(b + '_p*of*.npz')) or sorted(glob.glob(b + '.npz')); assert fs, b
            d0 = np.load(fs[0]); Kg = d0['KK']; tg = d0['taus']; Xg = {}; have = np.zeros(len(p), bool)
            for f in fs:
                d = np.load(f); ip = d['ip']; assert np.array_equal(d['KK'], Kg) and np.array_equal(d['taus'], tg)
                for k in (x for x in d.files if '/' in x):
                    if k not in Xg: Xg[k] = np.zeros((len(p),) + d[k].shape[1:], d[k].dtype)
                    Xg[k][ip] = d[k]
                have[ip] = True
            assert have.all(), f'{b}: {have.sum()} of {len(p)} Laplace points'
            return Kg, tg, Xg, d0
        KKa, taus, X, d0 = group(base)
        for nm in a.kuse:                                                   # merge the extra wavenumbers and sort
            Kg, tg, Xg, _ = group(base + f'_kx{nm}'); assert np.array_equal(tg, taus)
            X = {k: np.concatenate([X[k], Xg[k]], 1) for k in X}; KKa = np.r_[KKa, Kg]
        o_ = np.argsort(KKa); KKa = KKa[o_]; X = {k: v[:, o_] for k, v in X.items()}; nk = len(KKa); assert np.all(np.diff(KKa) > 0)
        bins = [(l > 2 * (zc - HALF)) & (l <= 2 * (zc + HALF)) for zc in ZZ]

        def path(Xk):
            Y = np.zeros((NF // 2 + 1,) + Xk.shape[1:], complex); Y[:Xk.shape[0]] = Xk * win.reshape((-1,) + (1,) * (Xk.ndim - 1))
            F = NF / T * np.fft.irfft(Y, n=NF, axis=0)
            return (F * np.exp(12.0 / T * LL).reshape((-1,) + (1,) * (Xk.ndim - 1)))[KEEP]

        cases = sorted({k.split('/')[0] for k in X}); out = {'Z': ZZ, 'taus': taus}
        Ltx = [f'# Whole curves g(tau) per gate: correlation transfer at finite lag against the gated MC (run_cte_curve.py, set {a.set}, {a.pf}, mu_s {a.mus:g} /mm, N = {a.N})', '',
               f'Slab {D:g} um, w = {a.w:g} um, {nk} wavenumbers to {KKa[-1]:.3f} /um, {len(taus)} lags to {taus[-1]:.2e} s, {int(d0["nalpha"])} directions of k, Krylov spaces to {int(d0["nmax"])} vectors (tol {float(d0["tol"]):g}).', '',
               'Per gate: largest |g_CTE - g_MC| over the lags (and the MC standard error of g at that lag); lag at which g crosses 0.9 / 0.7 / 0.5 / 0.3 / 0.1, CTE / MC - 1 in %', '(nan: level not reached within the lags computed); sd: MC scatter of the crossing at 0.5 in %.', '']
        for cs in cases:
            pr, bd = cs.rsplit('_', 1); G0 = path(X[cs + '/G0']); Gt = path(X[cs + '/G'])                # (L, nk), (L, nk, nt)
            Dm = G0[:, :, None] - Gt; jm = len(taus) // 2
            big = (np.abs(G0) > a.floor * np.abs(G0[:, :1])) | (np.abs(Dm[:, :, jm]) > a.floor * np.abs(Dm[:, :1, jm]))
            low = ~big; low2 = low & np.c_[low[:, 1:], np.ones(len(l), bool)]
            first = np.where(low2.any(1), np.argmax(low2, axis=1), nk); mask = (np.arange(nk)[None, :] < first[:, None]).astype(float)
            binned = lambda F: np.stack([(F * mask)[b].mean(0) for b in bins])
            Gb0 = lateral_weight(KKa, binned(G0).T, a.w)[0]
            g = np.stack([lateral_weight(KKa, binned(Gt[:, :, it]).T, a.w)[0] for it in range(len(taus))], 1) / Gb0[:, None]
            out[cs + '/g'] = g; out[cs + '/G0'] = Gb0
            if cs + '/M2' in X: out[cs + '/q'] = lateral_weight(KKa, binned(path(X[cs + '/M2'])).T, a.w)[0] / Gb0      # <Omega^2> of the same solve
            res = X[cs + '/res']; nv = X[cs + '/nvec']
            Ltx += [f'## {pr}, {bd} backdrop', '', f'Residual of the Krylov solution: largest {res.max():.1e}, median {np.median(res):.1e}; vectors: {int(nv.min())}..{int(nv.max())}, '
                    f'{100 * np.mean(res > 10 * float(d0["tol"])):.1f} % of the points (p, k) above 10 tol.', '']
            mk = 'pois_static' if (pr, bd) == ('pois', 'static') else pr
            if not a.mc and (mk not in MCF or (bd == 'static' and mk != 'pois_static')):
                Ltx += ['(no MC run of this case in curve_shape_mc.MCF)', '']; continue
            f = a.mc or MCF[mk]; dm = np.load(f if os.path.exists(f) else '../../../' + f, allow_pickle=True); tmc = dm['taus']
            it = [int(np.argmin(abs(tmc - t))) for t in taus]; assert np.allclose(tmc[it], taus, rtol=1e-6), 'lags differ from the MC'
            C, Cg = curves(dm, ZZ, HALF, T, S); out[cs + '/g_mc'] = C[:, it]
            Ltx += ['| gate (um) | max abs diff of g (MC s.e.) | at tau (s) | crossings 0.9 / 0.7 / 0.5 / 0.3 / 0.1 (%) | sd | g_CTE at the last lag |', '|---|---|---|---|---|---|']
            for i, z in enumerate(ZZ):
                gm = C[i, it]; se = Cg[i][:, it].std(0, ddof=1) / math.sqrt(len(Cg[i])); j = int(np.argmax(abs(g[i] - gm)))
                tc = tau_at(np.r_[0.0, taus], np.r_[1.0, g[i]], LEV); tm_ = tau_at(tmc, C[i], LEV)
                tg = np.array([tau_at(tmc, x, LEV) for x in Cg[i]]); sd = 100 * np.nanstd(tg[:, 2], ddof=1) / math.sqrt(len(tg)) / tm_[2]
                Ltx.append(f'| {z:.0f} | {abs(g[i, j] - gm[j]):.4f} ({se[j]:.4f}) | {taus[j]:.1e} | ' + ' / '.join(f'{100 * (x / y - 1):+.2f}' for x, y in zip(tc, tm_)) + f' | {sd:.2f} | {g[i, -1]:.3f} |')
            Ltx.append('')
        fo = f'{a.out}/curve/curve_{a.set}{ZT}{MTAG}_N{a.N}' + (f'_{a.tag}' if a.tag else '') + ('_kx' + ''.join(a.kuse) if a.kuse else '')
        np.savez(fo + '.npz', **out); open(fo + '.md', 'w', encoding='utf-8', newline='\n').write('\n'.join(Ltx) + '\n'); print('\n'.join(Ltx))
