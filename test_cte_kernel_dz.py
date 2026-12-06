"""Grid convergence at gate level of `moments` and of `kernel_basis` on the thin slab of the shallow gates (CPU;
Claude, 6 Dec 2026). The fields carry exp(-i w z / mu) at the Laplace frequency w of the Bromwich line (to 0.14 /um at
a smoothing of 50 um), which the cubic rules of a 10 um grid do not resolve at the far end of the line; the pairing of
the kernel (adjoint times first-order field) oscillates twice as fast. What counts is the result per gate after the
path-length inversion.

  --stage solve --k 0.0403 --dz 5   -> results_cte/kernel/dztest_k<k>_dz<dz>.npz  (one process each; full line)
  --stage report                    -> table: binned M2(l; k) and G0(l; k) per gate, each grid against the finest,
                                       kernel against moments
"""
import sys, os, glob, time, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
from phasefn import GK, _TH
from cte_slab import SlabCTE, legendre_moments, pgrid
from cte_beam import BeamCTE
from run_cte_beam import vprime, MUS, Mk
from cte_kernel import shear_basis, shear_coef, quad

ap = argparse.ArgumentParser()
ap.add_argument('--stage', default='report'); ap.add_argument('--k', type=float, default=0.0); ap.add_argument('--dz', type=float, default=10.0)
ap.add_argument('--N', type=int, default=32); ap.add_argument('--T', type=float, default=8000.0); ap.add_argument('--s', type=float, default=50.0)
ap.add_argument('--D', type=float, default=900.0); ap.add_argument('--tag', default='')
a = ap.parse_args(); od = 'results_cte/kernel'; os.makedirs(od, exist_ok=True)
p, win = pgrid(a.T, a.s); PR = ('pois', 'skewexp'); one = np.array([1.0])

if a.stage == 'solve':
    pdf = GK.matched(0.49, 0.96).pdf(_TH); gl = legendre_moments(pdf, 2 * a.N + 2)
    S = SlabCTE(MUS, gl, N=a.N, D=a.D, dz=a.dz, bottom='matched'); B = BeamCTE(S, Mk(a.k)); HB = shear_basis(S.z)
    sc = [shear_coef(lambda z, pr=pr: vprime(z, pr))[0] for pr in PR]; vp = [vprime(S.z, pr) for pr in PR]
    G0 = []; M2 = []; KQ = []; t0 = time.time()
    for b0 in range(0, len(p), 3):
        pb = p[b0:b0 + 3]; md = (B.modes(pb, a.k, 'e'), B.modes(pb, a.k, 'o'))
        o = B.moments(pb, a.k, vp, order=2, muo=one, pdf=pdf, modes=md); K = B.kernel_basis(pb, a.k, HB, pdf=pdf, modes=md)
        G0.append(o['G0d'][:, 0]); M2.append(0.5 * (o['M2dpar'][:, :, 0] + o['M2dperp'][:, :, 0]).T)
        Kx = 0.5 * (K['Kpar'] + K['Kperp']); KQ.append(np.stack([quad(Kx, s) for s in sc], 1))
        if b0 % 30 == 0: print(f'   {b0} / {len(p)}  {time.time() - t0:.0f} s', flush=True)
    np.savez(f'{od}/dztest{a.tag}_k{a.k:g}_dz{a.dz:g}.npz', G0=np.concatenate(G0), M2=np.concatenate(M2), KQ=np.concatenate(KQ), nz=S.nz, T=a.T, s=a.s)
    print('saved', S.nz, 'cells', flush=True)

if a.stage == 'report':
    NF = 16384 if a.T <= 8000 else 65536; LL = np.arange(NF) * a.T / NF; ZZ = np.arange(100.0, 751.0, 50.0) if a.T <= 8000 else np.arange(900.0, 5901.0, 500.0)
    HALF = 25.0 if a.T <= 8000 else a.s / 2
    def gate(X):
        Y = np.zeros((NF // 2 + 1,) + X.shape[1:], complex); Y[:len(X)] = X * win.reshape((-1,) + (1,) * (X.ndim - 1))
        F = NF / a.T * np.fft.irfft(Y, n=NF, axis=0) * np.exp(12.0 / a.T * LL).reshape((-1,) + (1,) * (X.ndim - 1))
        return np.stack([F[(LL > 2 * (zc - HALF)) & (LL <= 2 * (zc + HALF))].mean(0) for zc in ZZ])
    ks = sorted({float(os.path.basename(f).split('_k')[1].split('_dz')[0]) for f in glob.glob(f'{od}/dztest{a.tag}_k*_dz*.npz')})
    row = lambda name, x: f'| {name} | ' + ' | '.join(f'{v:+.1e}' for v in x) + ' |'
    for k in ks:
        R = {float(os.path.basename(f).split('_dz')[1][:-4]): np.load(f) for f in glob.glob(f'{od}/dztest{a.tag}_k{k:g}_dz*.npz')}
        dzs = sorted(R); fin = dzs[0]; ref0 = gate(np.load(f'{od}/dztest{a.tag}_k0_dz{fin:g}.npz')['G0'])
        print(f'\nk = {k:g} /um; differences per gate in units of the k = 0 light G0(l; 0) times <Omega^2> at k = 0 (finest grid, dz = {fin:g} um), i.e. relative to what the weight integral sums'); print()
        print('| Z_g (um) | ' + ' | '.join(f'{z:g}' for z in ZZ) + ' |'); print('|---|' + '---|' * len(ZZ))
        Rf = R[fin]; m0 = gate(np.load(f'{od}/dztest{a.tag}_k0_dz{fin:g}.npz')['M2'])
        print(row('G0(k) / G0(0), finest', gate(Rf['G0']) / ref0)); print(row('M2(k) / M2(0), finest, Poiseuille', gate(Rf['M2'])[:, 0] / m0[:, 0]))
        for dz in dzs:
            d = R[dz]
            if dz != fin:
                print(row(f'G0, dz {dz:g} - {fin:g}', (gate(d['G0']) - gate(Rf['G0'])) / ref0))
                for i, pr in enumerate(PR): print(row(f'moments {pr}, dz {dz:g} - {fin:g}', (gate(d['M2'])[:, i] - gate(Rf['M2'])[:, i]) / m0[:, i]))
                for i, pr in enumerate(PR): print(row(f'kernel {pr}, dz {dz:g} - {fin:g}', (gate(d['KQ'])[:, i] - gate(Rf['KQ'])[:, i]) / m0[:, i]))
            for i, pr in enumerate(PR): print(row(f'kernel - moments {pr}, dz {dz:g}', (gate(d['KQ'])[:, i] - gate(d['M2'])[:, i]) / m0[:, i]))
