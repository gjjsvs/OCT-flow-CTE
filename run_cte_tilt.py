"""Whole curves g(Z_g, tau) for a beam tilted against the channel normal (cte_tilt.py), per gate; complex g.
Separate from the perpendicular configuration (run_cte_curve.py), whose sets, lags and file layout it follows.

    python run_cte_tilt.py --stage solve --set mid --cases pois:0 pois:5 pois:10 pois:20 skewexp:0 .. --part i/n
    python run_cte_tilt.py --stage report --set mid            -> results_cte/tilt/tilt_<set>_N<N>[_tag].md / .npz / .png

Cases profile:theta, theta the tilt in degrees inside the medium, along the flow (cte_tilt.py; psi = 0). The eigenmodes
do not depend on the case, so one pass over the points (p, k) serves all cases. Gates: Z_g = l / 2 is the distance
along the beam; the depth in the channel is Z_g cos(theta). Matched backdrop only: gates beyond the far wall
(Z_g cos(theta) > slab) are not meaningful. Per direction of k both signs of the lag are stored; the report inverts the
even part and the odd part / i in path length separately and applies the lateral weight of the tilted beam.
Directions of k: --nalpha midpoints on a quarter turn and their mirror images pi - alpha. The two are equal in the exact
problem; numerically they differ by about 1e-3 G0, because the first collision uses the Legendre series and the last
one the exact phase function (test_cte_tilt.py, test 3). With both, 0 degrees is the perpendicular model exactly.
Path-length resolution. The inversion smooths G(l) over S (50-200 um rms) and the gates are bins of 50-200 um. With a
tilted beam G carries the Doppler phase exp(-2 i K0 sin(theta) v(z) tau) of the depth, which varies across such a gate:
smoothing the complex G would decorrelate it as a gate of that size would (the intra-gate gradient term of
Uribe-Patarroyo and Bouma, PRE 94, 022604, 2016, for a gate far larger than a real one). The report therefore
demodulates: per gate and lag the Gaussian window on the Bromwich line is centred on the local carrier w0 instead of
0, and the bin average is taken of G exp(-i w0 (l - 2 Z_g)). The carrier is the measured one: w0 = -tau d wbar / dl,
wbar(Z_g) the Doppler frequency of the gate (least-squares slope of -arg g against the lag where |g| > 0.8) from a
first pass with plain smoothing (a symmetric kernel keeps the phase at its centre), iterated twice. It
is not the single-scattering value -K0 sin(theta) cos(theta) v' tau: the phase of multiply scattered light changes
more slowly with path length, and demodulating it with the single-scattering carrier would add a gradient instead
of removing one. This removes the linear phase across the gate
(--nodemod: plain smoothing). The Bromwich line is solved to 1 / 0.8 of the window's range for it (SEXT). The
result is g for a gate thin compared with the scale of v'; the term of a real gate (4 um, and the beam width times
sin(theta)) is not included.
CPU; run the parts as separate processes with MKL_NUM_THREADS=1."""
import os, sys, glob, math, time, argparse
import numpy as np
from run_cte_curve import TAUS, SETS
from run_cte_beam import DCH, VMAX

SEXT = 0.8                                                           # the Bromwich line is solved to 1 / SEXT of the window's range (carrier demodulation)


def vprof(z, prof):
    """v(z) (um/s) of the profiles pois and skewexp of run_cte_beam.vprime (2 mm channel, maximum 5 mm/s)."""
    z = np.asarray(z, float); x = z / DCH
    if prof == 'pois': return VMAX * 4 * x * (1 - x)
    if prof == 'skewexp':
        xx = np.linspace(0.0, 1.0, 20001); nrm = float(((1 - xx) * (1 - np.exp(-xx / 0.1))).max())
        return VMAX * (1 - x) * (1 - np.exp(-x / 0.1)) / nrm
    raise ValueError(prof)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', default='solve'); ap.add_argument('--set', default='mid')
    ap.add_argument('--cases', nargs='+', default=['pois:0', 'pois:10'], help='profile:theta (deg)')
    ap.add_argument('--N', type=int, default=32); ap.add_argument('--dz', type=float, default=10.0)
    ap.add_argument('--taumax', type=float, default=0.0); ap.add_argument('--nmax', type=int, default=0)
    ap.add_argument('--nalpha', type=int, default=2); ap.add_argument('--tol', type=float, default=1e-5)
    ap.add_argument('--batch', type=int, default=3); ap.add_argument('--part', default='0/1')
    ap.add_argument('--w', type=float, default=31.5); ap.add_argument('--floor', type=float, default=1e-4)
    ap.add_argument('--out', default='results_cte'); ap.add_argument('--npts', type=int, default=0); ap.add_argument('--tag', default='')
    ap.add_argument('--kmax', type=float, default=0.0); ap.add_argument('--nodemod', action='store_true'); ap.add_argument('--pf', default='gk:0.49'); ap.add_argument('--mus', type=float, default=35.0)
    a = ap.parse_args(); os.makedirs(f'{a.out}/tilt', exist_ok=True)
    st = dict(SETS[a.set]); T, S, D = st['T'], st['S'], st['slab']
    taumax = a.taumax or st['taumax']; nmax = a.nmax or st['nmax']
    from cte_slab import pgrid, K0
    from run_cte_beam import kgrid, Mk, vprime
    MUS = a.mus * 1e-3; MTAG = '' if (a.pf, a.mus) == ('gk:0.49', 35.0) else f"_{a.pf.replace(':', '')}_mu{a.mus:g}"
    p, _ = pgrid(T, SEXT * S); win = np.exp(-0.5 * (p.imag * S) ** 2); KK = kgrid(a.kmax or st['kmax']); taus = TAUS[TAUS <= taumax]
    name = f'{a.set}{MTAG}_N{a.N}' + (f'_{a.tag}' if a.tag else ''); base = f'{a.out}/tilt/t_{name}'

    if a.stage == 'solve':
        from cte_kernel import phase_pdf
        from cte_slab import SlabCTE, legendre_moments
        from cte_beam import BeamCTE, fresh
        from cte_tilt import TiltCTE
        i0, npart = (int(x) for x in a.part.split('/'))
        pdf = phase_pdf(a.pf); gl = legendre_moments(pdf, 2 * a.N + 2)
        cases = [(c.split(':')[0], float(c.split(':')[1])) for c in a.cases]
        SL = SlabCTE(MUS, gl, N=a.N, D=D, dz=a.dz, bottom='matched')
        aq = (np.arange(a.nalpha) + 0.5) * (0.5 * math.pi / a.nalpha); AL = np.r_[aq, math.pi - aq]
        sel = np.arange(len(p))[i0::npart]; t0 = time.time(); done = 0; acc = {}; BM = {}
        f = base + (f'_p{i0}of{npart}' if npart > 1 else '') + '.npz'; fpart = f[:-4] + '.partial'
        print(f'tilt, set {a.set}, {a.pf}, mu_s {a.mus:g} /mm, N {a.N}, {SL.nz} cells, cases {a.cases}, {len(sel)} of {len(p)} points, {len(KK)} wavenumbers to {KK[-1]:.4f} /um, '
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
                if M not in BM: BM[M] = BeamCTE(SL, M)
                sE, sO = BM[M].modes(pb, kq, 'e'), BM[M].modes(pb, kq, 'o'); first = True; nv = 0
                for pr, th in cases:
                    md = (sE, sO) if first else (fresh(sE), fresh(sO)); first = False
                    o = TiltCTE(BM[M], th).curve(pb, kq, vprime(SL.z, pr), vprof(SL.z, pr), taus, alphas=AL if kq else AL[:1], nmax=nmax, tol=a.tol, pdf=pdf, modes=md)
                    key = f'{pr}_{th:g}'; nv = max(nv, int(o['nvec'].max())); rep = len(AL) // o['G'].shape[1]
                    row.setdefault(key + '/G', []).append(np.repeat(o['G'], rep, 1)); row.setdefault(key + '/G0', []).append(np.repeat(o['G0'], rep, 1))
                    row.setdefault(key + '/res', []).append(o['res'].max(1)); row.setdefault(key + '/nvec', []).append(np.full(len(pb), o['nvec'].max()))
                tk.append(time.time() - t1); nvk.append(nv)
            for k, v in row.items(): acc.setdefault(k, []).append(np.stack(v, 1))          # (B, nk, ..)
            nd = min(b0 + a.batch, len(sel))
            with open(fpart, 'wb') as fh:
                np.savez(fh, sel=sel, KK=KK, taus=taus, done=nd, **{k: np.concatenate(v) for k, v in acc.items()})
            print(f'   {nd} / {len(sel)}  {time.time() - t0:.0f} s' + ('  per k: ' + ' '.join(f'{x:.0f}' for x in tk) + '  vectors: ' + ' '.join(str(x) for x in nvk) if b0 == done else ''), flush=True)
            if a.npts and nd >= a.npts: sys.exit()
        np.savez(f, ip=sel, T=T, KK=KK, taus=taus, alphas=AL, N=a.N, dz=a.dz, nalpha=a.nalpha, nmax=nmax, tol=a.tol, **{k: np.concatenate(v) for k, v in acc.items()})
        if os.path.exists(fpart): os.remove(fpart)
        print('saved', f, flush=True)

    if a.stage == 'report':
        from cte_beam import lateral_weight
        from curve_shape_mc import tau_at
        NF = 16384 if T <= 8000.0 else 65536; LL = np.arange(NF) * T / NF
        z0, z1, dzg, HALF = st['gates']; ZZ = np.arange(z0, z1 + 1.0, dzg)
        KEEP = LL <= 2 * (ZZ[-1] + HALF) + 1.0; l = LL[KEEP]
        fs = sorted(glob.glob(base + '_p*of*.npz')) or sorted(glob.glob(base + '.npz')); assert fs, base
        d0 = np.load(fs[0]); KKa = d0['KK']; taus = d0['taus']; nt = len(taus); X = {}; have = np.zeros(len(p), bool)
        for f in fs:
            d = np.load(f); ip = d['ip']; assert np.array_equal(d['KK'], KKa) and np.array_equal(d['taus'], taus)
            for k in (x for x in d.files if '/' in x):
                if k not in X: X[k] = np.zeros((len(p),) + d[k].shape[1:], d[k].dtype)
                X[k][ip] = d[k]
            have[ip] = True
        assert have.all(), f'{base}: {have.sum()} of {len(p)} Laplace points'
        nk = len(KKa); al = d0['alphas']; na = len(al)
        bins = [(l > 2 * (zc - HALF)) & (l <= 2 * (zc + HALF)) for zc in ZZ]

        def path(Xk):
            Y = np.zeros((NF // 2 + 1,) + Xk.shape[1:], complex); Y[:Xk.shape[0]] = Xk * win.reshape((-1,) + (1,) * (Xk.ndim - 1))
            F = NF / T * np.fft.irfft(Y, n=NF, axis=0)
            return (F * np.exp(12.0 / T * LL).reshape((-1,) + (1,) * (Xk.ndim - 1)))[KEEP]

        cases = sorted({k.split('/')[0] for k in X}, key=lambda s: (s.rsplit('_', 1)[0], float(s.rsplit('_', 1)[1])))
        out = {'Z': ZZ, 'taus': taus}; LEV = (0.9, 0.7, 0.5)
        for cs in cases:
            th = math.radians(float(cs.rsplit('_', 1)[1])); G = X[cs + '/G']
            G0 = path(X[cs + '/G0']); Ah = 0.5 * (G[..., :nt] + G[..., nt:]); Bh = -0.5j * (G[..., :nt] - G[..., nt:]); A = path(Ah)   # even part, odd part / i: transforms of real functions
            jm = nt // 2; G0m = G0.mean(2); Dm = (G0 - A[..., jm]).mean(2)
            big = (np.abs(G0m) > a.floor * np.abs(G0m[:, :1])) | (np.abs(Dm) > a.floor * np.abs(Dm[:, :1]))
            low = ~big; low2 = low & np.c_[low[:, 1:], np.ones(len(l), bool)]
            first = np.where(low2.any(1), np.argmax(low2, axis=1), nk); mask = (np.arange(nk)[None, :] < first[:, None]).astype(float)
            wal = a.w * np.sqrt(np.cos(al) ** 2 / math.cos(th) ** 2 + np.sin(al) ** 2)
            lat = lambda Fb: sum((a.w / wal[i]) ** 2 * lateral_weight(KKa, Fb[:, i], wal[i])[0] for i in range(na)) / na      # Fb (nk, na, ..): lateral weight of the tilted beam
            Kp = len(p); om = p.imag; omf = 2 * math.pi * np.fft.fftfreq(NF, T / NF)       # two-sided frequencies of the FFT
            Gb0 = np.array([lat((np.broadcast_to(G0[b], (int(b.sum()), nk, na)) * mask[b][:, :, None]).mean(0)).real for b in bins])

            def gates(W0):
                """g per gate with the window centred on the carriers W0 (ng, nt), rad / um."""
                out_ = np.zeros((len(ZZ), nt), complex)
                for ig, zc in enumerate(ZZ):
                    w0 = W0[ig]; Y = np.zeros((NF, nk, na, nt), complex)
                    wp = np.exp(-0.5 * ((om[:, None] - w0[None, :]) * S) ** 2); wn = np.exp(-0.5 * ((-om[:, None] - w0[None, :]) * S) ** 2)
                    Y[:Kp] = (Ah + 1j * Bh) * wp[:, None, None, :]
                    Y[NF - Kp + 1:] = ((Ah.conj() + 1j * Bh.conj()) * wn[:, None, None, :])[:0:-1]
                    F = (NF / T * np.fft.ifft(Y, axis=0))[KEEP][bins[ig]] * np.exp(12.0 / T * l[bins[ig]])[:, None, None, None]
                    F = F * np.exp(-1j * w0[None, :] * (l[bins[ig]] - 2 * zc)[:, None])[:, None, None, :]
                    out_[ig] = lat((F * mask[bins[ig]][:, :, None, None]).mean(0)) / Gb0[ig]
                return out_
            g = gp = gates(np.zeros((len(ZZ), nt))); W0 = np.zeros((len(ZZ), nt))
            if not a.nodemod:
                for _ in range(2):
                    ph = np.unwrap(np.angle(g), axis=1); okp = abs(g) > 0.8
                    wbar = -np.where(okp, ph * taus, 0.0).sum(1) / np.maximum(np.where(okp, taus ** 2, 0.0).sum(1), 1e-300)     # Doppler frequency per gate (rad/s)
                    W0 = -np.gradient(wbar, 2 * ZZ)[:, None] * taus[None, :]; g = gates(W0)
            out[cs + '/g_plain'] = gp; out[cs + '/carrier'] = W0; out[cs + '/shift'] = float(abs(W0).max() / (om[-1] * (1 - SEXT)))
            out[cs + '/g'] = g; out[cs + '/G0'] = Gb0; out[cs + '/res'] = X[cs + '/res'].max(); out[cs + '/nvec'] = X[cs + '/nvec'].max()

        Ltx = [f'# Tilted beam: whole curves g(tau) per gate from the correlation transfer (run_cte_tilt.py, set {a.set}, {a.pf}, mu_s {a.mus:g} /mm, N = {a.N})', '',
               f'Slab {D:g} um (matched), w = {a.w:g} um, {nk} wavenumbers to {KKa[-1]:.3f} /um, {nt} lags to {taus[-1]:.2e} s (both signs), {na} directions of k on a half turn, '
               f'Krylov spaces to {int(d0["nmax"])} vectors (tol {float(d0["tol"]):g}).', '',
               'Largest carrier relative to the extra range of the Bromwich line (should stay below 1): ' + '; '.join(f'{cs}: {out[cs + "/shift"]:.2f}' for cs in cases), '',
               'Largest residual / largest Krylov space per case: ' + '; '.join(f'{cs}: {float(out[cs + "/res"]):.1e} / {int(out[cs + "/nvec"])}' for cs in cases), '']
        # 0 degrees against the perpendicular model's own report
        for cs in (c for c in cases if c.endswith('_0')):
            pr = cs.rsplit('_', 1)[0]
            for ref in (f'{a.out}/curve/curve_{a.set}{MTAG}_N{a.N}.npz', f'{a.out}/curve/curve_deep{MTAG}_N{a.N}.npz', f'{a.out}/curve/curve_shallow{MTAG}_N{a.N}.npz'):
                if not os.path.exists(ref): continue
                r = np.load(ref)
                if pr + '_matched/g' not in r.files: continue
                iz = [(i, int(np.argmin(abs(r['Z'] - z)))) for i, z in enumerate(ZZ) if abs(r['Z'] - z).min() < 1.0]
                it = [(i, int(np.argmin(abs(r['taus'] - t)))) for i, t in enumerate(taus) if abs(r['taus'] / t - 1).min() < 1e-6]
                if not iz or not it: continue
                dg = np.array([[abs(out[cs + '/g'][i, j] - r[pr + '_matched/g'][i2, j2]) for j, j2 in it] for i, i2 in iz])
                Ltx += [f'0 degrees against the perpendicular model ({os.path.basename(ref)}), {pr}: largest |g_tilt - g_perp| {dg.max():.1e} over {len(iz)} gates ({ZZ[iz[0][0]]:.0f}-{ZZ[iz[-1][0]]:.0f} um) '
                        f'and {len(it)} lags; largest |Im g| at 0 degrees {abs(out[cs + "/g"].imag).max():.1e}.', '']
                break
        profs = sorted({c.rsplit('_', 1)[0] for c in cases})
        for pr in profs:
            cc = [c for c in cases if c.rsplit('_', 1)[0] == pr]; ths = [float(c.rsplit('_', 1)[1]) for c in cc]
            g0 = abs(out[cc[0] + '/g']) if ths[0] == 0 else None
            Ltx += [f'## {pr}', '', 'Per gate (distance along the beam) and angle: depth in the channel Z_g cos(theta); |g| at the last lag; Doppler frequency -arg g / tau at the first lag (rad/s) and its ratio to the '
                    'single-scattering value 2 K0 sin(theta) v(Z_g cos(theta)); 1 - |g| at the lag where the 0 degree curve is closest to 0.98, relative to 0 degrees; lag at which |g| crosses 0.9 / 0.7 / 0.5 relative to 0 degrees, in % (nan: not reached).', '',
                    '| gate (um) | angle | depth (um) | abs g, last lag | Doppler (rad/s) | / single | (1 - abs g) / 0 deg | crossings 0.9 / 0.7 / 0.5 (%) |', '|---|---|---|---|---|---|---|---|']
            for i, z in enumerate(ZZ):
                for c, thd in zip(cc, ths):
                    g = out[c + '/g'][i]; th = math.radians(thd); zc = z * math.cos(th)
                    wd = -np.angle(g[0]) / taus[0]; ws = 2 * K0 * math.sin(th) * float(vprof(zc, pr)) if zc < DCH else float('nan')
                    line = f'| {z:.0f} | {thd:g} | {zc:.0f} | {abs(g[-1]):.4f} | {wd:.0f} | ' + (f'{wd / ws:.3f}' if thd and ws == ws and ws > 0 else '-') + ' | '
                    if g0 is not None:
                        j = int(np.argmin(abs(g0[i] - 0.98))); tc0 = tau_at(np.r_[0.0, taus], np.r_[1.0, g0[i]], LEV); tc = tau_at(np.r_[0.0, taus], np.r_[1.0, abs(g)], LEV)
                        line += f'{(1 - abs(g[j])) / (1 - g0[i, j]):.3f} | ' + ' / '.join(f'{100 * (x / y - 1):+.1f}' for x, y in zip(tc, tc0)) + ' |'
                    else: line += '- | - |'
                    Ltx.append(line)
            Ltx.append('')
        fo = f'{a.out}/tilt/tilt_{name}' + ('_nodemod' if a.nodemod else '')
        np.savez(fo + '.npz', **out); open(fo + '.md', 'w', encoding='utf-8', newline='\n').write('\n'.join(Ltx) + '\n'); print('\n'.join(Ltx))
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        gi = [int(round(x)) for x in np.linspace(0, len(ZZ) - 1, min(4, len(ZZ)))]; col = ['#222222', '#2a78d6', '#e07b1a', '#b3261e', '#5b8c3a']
        fig, ax = plt.subplots(2 * len(profs), len(gi), figsize=(3.4 * len(gi), 5.2 * len(profs)), squeeze=False, sharex=True)
        for ip, pr in enumerate(profs):
            cc = [c for c in cases if c.rsplit('_', 1)[0] == pr]
            for jg, i in enumerate(gi):
                for ic, c in enumerate(cc):
                    g = out[c + '/g'][i]; lab = f'{float(c.rsplit("_", 1)[1]):g} deg'
                    ax[2 * ip, jg].semilogx(1e3 * taus, abs(g), color=col[ic % 5], label=lab); ax[2 * ip + 1, jg].semilogx(1e3 * taus, -np.unwrap(np.angle(g)), color=col[ic % 5], label=lab)
                ax[2 * ip, jg].set_title(f'{pr}, gate {ZZ[i]:.0f} um', fontsize=9); ax[2 * ip, jg].set_ylim(0, 1.02)
                if jg == 0: ax[2 * ip, jg].set_ylabel('|g|'); ax[2 * ip + 1, jg].set_ylabel('-arg g (rad)'); ax[2 * ip, jg].legend(fontsize=7, frameon=False)
        for x in ax[-1]: x.set_xlabel('lag (ms)')
        fig.tight_layout(); fig.savefig(fo + '.png', dpi=140); print('saved', fo + '.png')
