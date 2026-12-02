"""Doppler-variance kernel of model C from a frozen-path library, and its closure test (CPU; Claude, 2 Dec 2026).

Step 1 of the plan agreed with Gijs on 2 Dec 2026 (models doc, section 12, "A deterministic alternative to model C"):
is g(Z_g, tau) of model C's wide part described by the second moment of its Doppler phase alone, as the shapes of the
gated MC's g(tau) suggest, and how many profile parameters do the gates support (kernel_analyse.py)?

Per score s of the library (one detected chain: weight W_s > 0, gate Z_g), model C's decorrelation factor is
    f_s(tau) = cos(K0 tau P_s) gamma_end(z_1) gamma_end(z_s) Prod_legs gamma_mid           (model_c_path.PathEval)
With b_c(rho) = b0 - c_b rho^2 + d_b rho^4 - ...  (c_b = K0^2 m3 / 4, d_b = K0^4 m5 / 64,
m_k = Int_0^thc p sin^k th dth / Int_0^pi p sin th dth, from the J0 series of model_b.kernel_cut), ln gamma = -tau^2 C + tau^4 D:
    gamma_mid (leg of length l, x-direction sx):  C = mus l c_b (1 - sx^2) <dv^2>,  D = mus l d_b (1 - sx^2)^2 <dv^4>
              (<.> over the nleg sample points of the leg, dv = v(end) - v(sample), as WidePaths._lgm)
    gamma_end (in/out leg to depth z_e):  C = mus c_b Int_0^z_e (v(z_e) - v(z))^2 dz + v(z_e)^2 / (2 w0^2),
              D = mus d_b Int_0^z_e (v(z_e) - v(z))^4 dz          (same quadrature as WidePaths.lge_table)
so that f_s = 1 - tau^2 Q_s / 2 + tau^4 R_s + O(tau^6), with C_s, D_s summed over the score's legs and
    Q_s = (K0 P_s)^2 + 2 C_s,    R_s = (K0 P_s)^4 / 24 + D_s + C_s^2 / 2 + (K0 P_s)^2 C_s / 2.
Q_s is a quadratic form in v. With the fits' profile v(z) = Sum_j c_j phi_j(z) (clamped cubic B-spline, 10 inner
knots, v = 0 at the walls, as invert_model_c.Fit), Q_s = c^T M_s c, and the kernel of gate Z_g is
    K(Z_g) = Sum_s W_s M_s / Sum_s W_s,          <Q>(Z_g) = c^T K(Z_g) c.

--moments: per gate and per class of the deepest vertex of the chain up to the score (250 um classes): Sum W,
           Sum W M (spline basis), and for each test profile Sum W Q, Sum W Q^2, Sum W R  -> <out>_moments.npz
--exact NAME: the library's exact G_wide(Z_g, tau) for that test profile (PathEval on the CPU, same chains)
           (--bfix: with the b_c table replaced by its series below 0.25 um, see fix_b; -> <out>_exactq_<NAME>.npz)
           -> <out>_exact_<NAME>.npz
Test profiles: true (Poiseuille, 2 mm, 5 mm/s), skew (skew 0.8), tube1 (1 mm channel), mcfit and synfit (the estimates
of the smoothed 2^22-library fits of the MC data and of the exact-model test, with the dip at 1-1.4 mm), true_spl
(the true profile through the spline basis; moments only: check of c^T (Sum W M) c against Sum W Q).
Usage: python kernel_closure.py --moments | --exact NAME [--bfix] [--half 0|1] [--lib <paths npz>] [--out results_kernel/kc_n26]
--half h: only the chains with gid % 2 == h (outputs <out>_h<h>_...), to separate the closure error from chain noise.
"""
import os, sys, math, time, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
import scipy.sparse as sp
from model_b import K0
from model_c_path import WidePaths, chain_cuts
from run_model_c import _medium
from invert_global import bspline_basis, vprof
from phasefn import _TH, _trapz

LIB = 'results_modelC/deep_blood/paths/paths_blood_th20_n26.npz'
DATA = 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz'
FITS = {'mcfit': 'results_modelC/fits/invc_blood_zg6000_cap15_C_th20_z3000_n26w200.npz',
        'synfit': 'results_modelC/fits/invc_blood_synthC20s3w200_zg6000_cap15_C_th20_z3000_n26w200.npz'}
D = 2000.0; ZMOD = 2000.0; THC = 20.0; NKNOTS = 10; GK_ALPHA = 0.49
ZCLS = np.arange(0.0, 2000.1, 250.0)               # classes of the deepest vertex (um)
NAMES = ('true', 'skew', 'tube1', 'mcfit', 'synfit', 'true_spl')


def _layers(zl, vl):
    def f(z):
        z = np.asarray(z, float)
        return np.where((z > 0) & (z < D), np.interp(z, zl, vl, left=0.0, right=0.0), 0.0)
    return f


def setup():
    pdf, med = _medium('blood', GK_ALPHA, ZMOD)
    zl = med.zc
    kin = np.linspace(0.0, D, NKNOTS + 2)[1:-1]
    B = bspline_basis(np.minimum(zl, D), kin, 0.0, D)[:, 1:-1]; B[zl >= D] = 0.0
    C = WidePaths(med.mus, pdf, lambda z: np.zeros_like(np.asarray(z, float)), thc_deg=THC, zmed=ZMOD, gpu=False)
    th = _TH; w = pdf * np.sin(th); tot = _trapz(w, th); f = th <= math.radians(THC)
    m3 = _trapz((w * np.sin(th) ** 2)[f], th[f]) / tot; m5 = _trapz((w * np.sin(th) ** 4)[f], th[f]) / tot
    cb, db = K0 ** 2 * m3 / 4, K0 ** 4 * m5 / 64
    prof = {'true': lambda z: vprof(z, 2000.0, 5000.0, 0.0), 'skew': lambda z: vprof(z, 2000.0, 5000.0, 0.8),
            'tube1': lambda z: vprof(z, 1000.0, 5000.0, 0.0)}
    for k, fn in FITS.items():
        R = np.load(fn, allow_pickle=True)
        prof[k] = _layers(np.asarray(R['zc'], float), np.asarray(R['v_est'], float))
    ct = np.linalg.lstsq(B, vprof(zl, 2000.0, 5000.0, 0.0), rcond=None)[0]
    prof['true_spl'] = _layers(zl, B @ ct)
    return dict(pdf=pdf, med=med, zl=zl, B=B, C=C, cb=cb, db=db, prof=prof, ct=ct)


def segcum(a, st):
    """Inclusive cumulative sum within chains (vertices sorted by chain, st = index of each vertex's chain start)."""
    c = np.cumsum(a, axis=0)
    return c - (c[st] - a[st])


def end_tables(C, vfun, cb, db):
    """tau^2 and tau^4 coefficients C_end, D_end of -ln gamma_end on C.zg_tab (quadrature of WidePaths.lge_table)."""
    WE = C.WE; zz = WE.zz; dz = zz[1] - zz[0]; ze = C.zg_tab
    dv = (vfun(ze)[:, None] - vfun(zz)[None, :]) * (zz[None, :] <= ze[:, None])
    Ce = WE.mus * cb * (dv ** 2).sum(axis=1) * dz + vfun(ze) ** 2 / (2 * WE.w0 ** 2)
    De = WE.mus * db * (dv ** 4).sum(axis=1) * dz
    return Ce, De


def end_matrix(C, phis, cb):
    """C_end as a quadratic form in the spline coefficients: E[i] (p x p) at ze = C.zg_tab[i]."""
    WE = C.WE; zz = WE.zz; dz = zz[1] - zz[0]; ze = C.zg_tab
    Fz = np.stack([f(zz) for f in phis], 1); Fe = np.stack([f(ze) for f in phis], 1)
    E = np.empty((len(ze), Fz.shape[1], Fz.shape[1]))
    for i in range(len(ze)):
        d = Fe[i][None, :] - Fz[zz <= ze[i]]
        E[i] = WE.mus * cb * dz * (d.T @ d) + np.outer(Fe[i], Fe[i]) / (2 * WE.w0 ** 2)
    return E


def load_lib(a):
    """The library, or with --half h only the chains with gid % 2 == h (nchain halved; as lib_noise_check.py)."""
    P = dict(np.load(a.lib))
    if a.half >= 0:
        m = (P['gid'] % 2) == a.half
        for k in ('gid', 'n', 'z', 'ell', 'sxo', 'W', 'Zg'):
            P[k] = P[k][m]
        P['nchain'] = int(P['nchain']) // 2
    return P


def moments(a, S):
    C, cb, db, B = S['C'], S['cb'], S['db'], S['B']
    P = load_lib(a); nb = int(P['nb']); edges0, dZ = float(P['edges0']), float(P['dZ'])
    ncls = len(ZCLS) - 1; p = B.shape[1]; nleg = C.nleg
    phis = [_layers(S['zl'], B[:, j]) for j in range(p)]
    phi_tab = np.stack([f(C.zv) for f in phis], 1)                       # 1 um table, as WidePaths.v_tab
    E = end_matrix(C, phis, cb).reshape(len(C.zg_tab), p * p)
    vt = {k: f(C.zv) for k, f in S['prof'].items()}
    ends = {k: end_tables(C, f, cb, db) for k, f in S['prof'].items()}
    S0 = np.zeros(ncls * nb); SM = np.zeros((ncls * nb, p * p))
    SQ = {k: np.zeros(ncls * nb) for k in vt}; SQ2 = {k: np.zeros(ncls * nb) for k in vt}; SR = {k: np.zeros(ncls * nb) for k in vt}
    cuts = chain_cuts(P['gid'], a.chunk); t0 = time.time()
    tl = (np.arange(nleg) + 0.5) / nleg
    for ib, (i0, i1) in enumerate(zip(cuts[:-1], cuts[1:])):
        gid = P['gid'][i0:i1]; z = P['z'][i0:i1].astype(float); ell = P['ell'][i0:i1].astype(float)
        sxo = P['sxo'][i0:i1].astype(float); W = P['W'][i0:i1].astype(float); n = len(z)
        first = np.concatenate([[True], gid[1:] != gid[:-1]])
        kk = np.cumsum(first) - 1; st = np.nonzero(first)[0][kk]
        prev = np.maximum(np.arange(n) - 1, 0)
        sprev = np.where(first, 0.0, sxo[prev]); cs = np.sqrt(np.clip(1 - sprev ** 2, 0, 1))
        sc = np.nonzero(W > 0)[0]; Ws = W[sc]
        bi = np.clip(np.floor((P['Zg'][i0:i1][sc].astype(float) - edges0) / dZ).astype(np.int64), 0, nb - 1)
        zmx = np.maximum.accumulate(z + kk * 4096.0) - kk * 4096.0      # deepest vertex so far, per chain
        ci = np.clip(np.searchsorted(ZCLS, zmx[sc], side='right') - 1, 0, ncls - 1)
        key = ci * nb + bi
        za = z[prev]; zlg = za[:, None] + (z - za)[:, None] * tl[None, :]
        z1, zs = z[st][sc], z[sc]
        A = sp.csr_matrix((Ws, (key, np.arange(len(sc)))), shape=(ncls * nb, len(sc)))
        S0 += np.asarray(A.sum(axis=1)).ravel()
        # scalar pass for each test profile
        for k in vt:
            v = C._v(z, vt[k]); am = (sxo - sprev) * v
            Psc = ((segcum(am, st) - am) - sprev * v)[sc]
            dvc = np.abs(v[:, None] - C._v(zlg.ravel(), vt[k]).reshape(zlg.shape)) * cs[:, None]
            Cm = np.where(first, 0.0, C.mus * ell * cb * (dvc ** 2).mean(axis=1))
            Dm = np.where(first, 0.0, C.mus * ell * db * (dvc ** 4).mean(axis=1))
            Ce, De = ends[k]
            Cs = segcum(Cm, st)[sc] + C._lin(Ce, z1, 5.0) + C._lin(Ce, zs, 5.0)
            Ds = segcum(Dm, st)[sc] + C._lin(De, z1, 5.0) + C._lin(De, zs, 5.0)
            x2 = (K0 * Psc) ** 2
            Q = x2 + 2 * Cs; R = x2 ** 2 / 24 + Ds + Cs ** 2 / 2 + x2 * Cs / 2
            SQ[k] += A @ Q; SQ2[k] += A @ (Q * Q); SR[k] += A @ R
        # matrix pass in the spline basis
        Ph = C._lin(phi_tab, z, 1.0)
        am = (sxo - sprev)[:, None] * Ph
        Pv = ((segcum(am, st) - am) - sprev[:, None] * Ph)[sc]
        dl = (Ph[:, None, :] - C._lin(phi_tab, zlg.ravel(), 1.0).reshape(n, nleg, p)) * cs[:, None, None]
        Cm = np.einsum('nlp,nlq->npq', dl, dl).reshape(n, p * p) * (C.mus * ell * cb / nleg)[:, None]
        Cm[first] = 0.0
        del dl
        Ms = K0 ** 2 * (Pv[:, :, None] * Pv[:, None, :]).reshape(len(sc), p * p) \
            + 2 * (segcum(Cm, st)[sc] + C._lin(E, z1, 5.0) + C._lin(E, zs, 5.0))
        SM += A @ Ms
        del Cm, Ms
        if ib % 10 == 0:
            print(f'  block {ib + 1}/{len(cuts) - 1}: {time.time() - t0:.0f} s', flush=True)
    sh = (ncls, nb)
    out = dict(S0=S0.reshape(sh), SM=SM.reshape(ncls, nb, p, p), zcls=ZCLS, nchain=int(P['nchain']), edges0=edges0, dZ=dZ,
               nb=nb, cb=cb, db=db, B=S['B'], zl=S['zl'], ct=S['ct'], lib=a.lib, names=np.array(list(vt)))
    for k in vt:
        out['SQ_' + k] = SQ[k].reshape(sh); out['SQ2_' + k] = SQ2[k].reshape(sh); out['SR_' + k] = SR[k].reshape(sh)
    np.savez(a.out + '_moments.npz', **out)
    print(f'moments: {len(cuts) - 1} blocks in {time.time() - t0:.0f} s -> {a.out}_moments.npz', flush=True)
    # checks
    rb = np.linspace(0.05, 0.3, 6); bt = C.WE.bf0 - C.WE._b(rb)
    print('b0 - b(rho) from the table / (c_b rho^2 - d_b rho^4), rho = ' + ' '.join(f'{r:.2f}' for r in rb) + ' um: '
          + ' '.join(f'{x:.4f}' for x in bt / (cb * rb ** 2 - db * rb ** 4)))
    ct = S['ct']; q1 = np.einsum('i,cnij,j->cn', ct, out['SM'], ct).sum(axis=0); q2 = out['SQ_true_spl'].sum(axis=0)
    m = q2 > 0
    print(f'identity c^T (Sum W M) c / Sum W Q for true_spl: max |ratio - 1| = {np.max(np.abs(q1[m] / q2[m] - 1)):.2e}')


RHO_FIX = 0.25                                        # um; series and table agree to 1e-4 there (printed check)


def fix_b(S):
    """Replace the linear interpolation of the b_c table below RHO_FIX by its series b0 - c_b rho^2 + d_b rho^4. The
    table (step 0.05 um) is linear in rho in its first cell, so b0 - b grows like rho (not rho^2) for rho < 0.05 um:
    a decay of g linear in tau at short lags. Only for --bfix (diagnostic); model_c_path itself is unchanged."""
    C, cb, db = S['C'], S['cb'], S['db']; WE = C.WE; b0 = WE.bf0
    tC, tW = C._b, WE._b

    def bC(r):
        r = np.abs(r); out = tC(r); m = r < RHO_FIX
        out[m] = b0 - cb * r[m] ** 2 + db * r[m] ** 4
        return out

    def bW(r):
        r = np.abs(np.asarray(r, float)); out = np.asarray(tW(r), float).copy(); m = r < RHO_FIX
        out[m] = b0 - cb * r[m] ** 2 + db * r[m] ** 4
        return out
    C._b = bC; WE._b = bW


def exact(a, S):
    P = load_lib(a); C = S['C']
    taus = np.load(DATA, allow_pickle=True)['taus']
    if a.bfix:
        fix_b(S)
    t0 = time.time()
    PE = C.evaluator(P, taus, float(P['edges0']), float(P['dZ']), int(P['nb']), chunk=a.lib_chunk)
    H = PE(S['prof'][a.exact])
    tag = 'exactq' if a.bfix else 'exact'
    np.savez(f'{a.out}_{tag}_{a.exact}.npz', H=H, taus=taus, nchain=int(P['nchain']), edges0=float(P['edges0']),
             dZ=float(P['dZ']), nb=int(P['nb']), lib=a.lib, bfix=bool(a.bfix))
    print(f'{tag} {a.exact}: {time.time() - t0:.0f} s -> {a.out}_{tag}_{a.exact}.npz', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--lib', default=LIB); p.add_argument('--out', default='results_kernel/kc_n26')
    p.add_argument('--moments', action='store_true'); p.add_argument('--exact', default='', choices=('',) + NAMES[:-1])
    p.add_argument('--chunk', type=int, default=300000, help='vertices per block of the moment pass')
    p.add_argument('--lib-chunk', type=int, default=4000000, help='vertices per PathEval block (exact)')
    p.add_argument('--bfix', action='store_true', help='exact with the b_c series below RHO_FIX (diagnostic, -> _exactq_)')
    p.add_argument('--half', type=int, default=-1, choices=(-1, 0, 1), help='only chains with gid %% 2 == half (-> <out>_h<half>)')
    a = p.parse_args()
    if a.half >= 0:
        a.out = f'{a.out}_h{a.half}'
    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    S = setup()
    print(f'c_b = {S["cb"]:.5g} /um^2, d_b = {S["db"]:.5g} /um^4, mus = {S["C"].mus:.4g} /um, nleg = {S["C"].nleg}', flush=True)
    if a.moments:
        moments(a, S)
    if a.exact:
        exact(a, S)
