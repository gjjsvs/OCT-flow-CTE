"""Kernel model at other scattering coefficients: reweighting a model-C path library (CPU; Claude, 3 Dec 2026).
Asked by Gijs: fit the flow profile and the scattering coefficients of the flow (z < D = 2 mm) and of the background
(z > D) with the kernel model.

The library was sampled in a homogeneous medium, mu_ref (35/mm). For a two-layer medium, mu_1 above D and mu_2 below
(same phase function, refractive index and beam), each score's weight changes by its likelihood ratio, exactly in
expectation (importance sampling with the library as the proposal):
    r_s = Prod_{i=1..n} mu(z_i) / mu_ref                         (n wide events; the first one's mu_s is the EHF unit)
          * exp(-f_w Sum_{legs 2..n} [(mu_1 - mu_ref) l_1 + (mu_2 - mu_ref) l_2])   (l_1, l_2: leg length in each layer)
          * X'(z_1, z_n, d) / X(z_1, z_n, d)                     (dressed in/out beams in the layered medium)
with f_w = 1 - b_f(0) the wide fraction. The dressed beam intensity in kappa space (model_b.Dressed) becomes
    ln I'(kappa, z) = ln I(kappa, z) - (mu_1 - mu_ref) S_1(kappa, z) - (mu_2 - mu_ref) S_2(kappa, z),
S_1, S_2 the parts above and below D of Int_0^z (1 - b(kappa (z - z') / K0)) dz' (same trapezoid rule, split at a grid
node), and X' its overlap with the same kappa quadrature as model_c_path.WidePaths._X. The narrow-leg terms of the
kernel (kernel_closure: C_mid ~ mu_s l c_b <dv^2>, C_end ~ mu_s c_b Int dv^2 dz) take mu(z) at their sample points.
Everything stays in EHF units of mu_ref, so the n = 1 term must be scaled by mu(Z) / mu_ref (EHFlayer below).
Variance: E[r^2] = exp(lambda (rho - 1)^2) for a Poisson number lambda of wide events in a layer whose mu_s changes by
the factor rho: fine for the background down to mu_2 = 0 at the gates of interest and for the flow layer within ~20 %.
mu_2 = 0 is the matched bottom (index-matched, non-scattering): only chains entirely above D keep their weight.

Needs a library with the lateral distance d stored (run_lib_d.bat; model_c_path.EXTRA_KEYS).
Libraries with leg_diff (narrow-angle diffusion in the legs; 4 Dec 2026): only the targets (mu_ref, mu_ref) and
(mu_ref, 0) are exact; the latter cuts every chain with a point below D, sub-steps included (model_c_path.LD_KEYS zdeep).
Reweighting the kicks to another mu_s is degenerate (results_kernel/mus_ld/SUMMARY_mus_ld.md).
--moments: kernel moments (as kernel_closure --moments) at a list of (mu_1, mu_2) in one pass over the library
           -> <out>_mu<mu1>_<mu2>_moments.npz (same keys, plus mu1, mu2, mu_ref), mu in 1/mm
--check  : (1) the layered dressed tables at a homogeneous target equal model_b.Dressed at that mu_s; (2) the moments at
           (mu_ref, mu_ref) equal the reference moments file; printed.
Usage: python kernel_mus.py --case static --lib <paths with d> --moments --mu 35,35 35,17.5 35,0 ... [--profs true mcfit]
"""
import os, sys, math, time, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
import scipy.sparse as sp
from scipy.special import j0
import kernel_closure as KC
from kernel_closure import segcum, _layers
from model_b import K0, Dressed
from model_c_path import chain_cuts
from ehf_fast import EHFfast

DCH = 2000.0


def leg_below(za, zb, ell, dch=DCH):
    """Length of the straight leg za -> zb (length ell) that lies below dch."""
    lo, hi = np.minimum(za, zb), np.maximum(za, zb)
    span = np.where(hi > lo, hi - lo, 1.0)
    frac = np.where(hi <= dch, 0.0, np.where(lo >= dch, 1.0, (hi - dch) / span))
    return ell * frac


class DressedLayers:
    """S_1, S_2 tables on the library's Dressed grid and the layered intensity tables I'(kappa, z) per target."""

    def __init__(self, C, dch=DCH):
        D = C.WE.D; z = D.z; dz = D.dz; nk = len(D.kap)
        i_d = int(round(dch / dz)); assert abs(z[i_d] - dch) < 1e-9, 'D must be a node of the Dressed grid'
        self.S1 = np.zeros((len(z), nk)); self.S2 = np.zeros((len(z), nk))
        for iz in range(1, len(z)):
            zp = z[: iz + 1]
            integ = 1 - np.interp(D.kap[:, None] * (z[iz] - zp[None, :]) / K0, D.rho, D.b, right=0.0)
            w = np.full(iz + 1, dz); w[0] *= 0.5; w[-1] *= 0.5          # trapezoid on [0, z]
            if iz <= i_d:
                w1, w2 = w, np.zeros(iz + 1)
            else:                                                        # trapezoids on [0, D] and [D, z]
                w1 = np.where(np.arange(iz + 1) < i_d, w, 0.0); w1[i_d] = 0.5 * dz
                w2 = np.where(np.arange(iz + 1) > i_d, w, 0.0); w2[i_d] = 0.5 * dz
            self.S1[iz] = integ @ w1; self.S2[iz] = integ @ w2
        self.I = D.I; self.D = D; self.mref = C.mus

    def table(self, mu1, mu2):
        """I'(kappa, z) for mu_1, mu_2 in 1/um."""
        return self.I * np.exp(-(mu1 - self.mref) * self.S1 - (mu2 - self.mref) * self.S2)


def lin(tab, x, dx):
    i = np.clip(x / dx, 0, tab.shape[0] - 1.000001); i0 = i.astype(np.int64); f = (i - i0)[:, None]
    return tab[i0] * (1 - f) + tab[i0 + 1] * f


def x_ratios(C, DL, tabs, z1, zn, d, need, chunk=8192):
    """X'/X for each target table (T, n); computed only where need (other entries 1)."""
    out = np.ones((len(tabs), len(z1)))
    ix = np.nonzero(need)[0]
    kap, wk, dzI = C.WE.D.kap, np.gradient(C.WE.D.kap) * C.WE.D.kap / (2 * math.pi), C.WE.D.dz
    for i0 in range(0, len(ix), chunk):
        s = ix[i0: i0 + chunk]
        J = j0(kap[None, :] * d[s, None]) * wk[None, :]
        Xr = (lin(DL.I, z1[s], dzI) * lin(DL.I, zn[s], dzI) * J).sum(axis=1)
        ok = np.abs(Xr) > 1e-300                       # X = 0 only for scores of weight 0 (none are stored)
        for t, T in enumerate(tabs):
            Xt = (lin(T, z1[s], dzI) * lin(T, zn[s], dzI) * J).sum(axis=1)
            out[t, s] = np.where(ok, Xt / np.where(ok, Xr, 1.0), 1.0)
    return out


def end_parts(C, phis, cb, dch=DCH):
    """End-leg quadratic forms split by layer: E(z_e) = mu_1 E_1 + mu_2 E_2 + E_t (E_t: beam transit), (nze, p*p)."""
    WE = C.WE; zz = WE.zz; dz = zz[1] - zz[0]; ze = C.zg_tab
    Fz = np.stack([f(zz) for f in phis], 1); Fe = np.stack([f(ze) for f in phis], 1); p = Fz.shape[1]
    E1 = np.empty((len(ze), p * p)); E2 = np.empty((len(ze), p * p)); Et = np.empty((len(ze), p * p))
    for i in range(len(ze)):
        m = zz <= ze[i]
        dd = Fe[i][None, :] - Fz[m]; up = zz[m] < dch
        E1[i] = (cb * dz * (dd[up].T @ dd[up])).ravel(); E2[i] = (cb * dz * (dd[~up].T @ dd[~up])).ravel()
        Et[i] = (np.outer(Fe[i], Fe[i]) / (2 * WE.w0 ** 2)).ravel()
    return E1, E2, Et


def end_scalar_parts(C, vfun, cb, db, dch=DCH):
    """C_end, D_end of a profile split by layer: C = mu_1 C_1 + mu_2 C_2 + C_t, D = mu_1 D_1 + mu_2 D_2."""
    WE = C.WE; zz = WE.zz; dz = zz[1] - zz[0]; ze = C.zg_tab
    dv = (vfun(ze)[:, None] - vfun(zz)[None, :]) * (zz[None, :] <= ze[:, None])
    up = (zz < dch)[None, :]
    C1 = cb * (dv ** 2 * up).sum(axis=1) * dz; C2 = cb * (dv ** 2 * ~up).sum(axis=1) * dz
    D1 = db * (dv ** 4 * up).sum(axis=1) * dz; D2 = db * (dv ** 4 * ~up).sum(axis=1) * dz
    return C1, C2, vfun(ze) ** 2 / (2 * WE.w0 ** 2), D1, D2


def mu_tag(m1, m2):
    return f'mu{m1:g}_{m2:g}'


def moments_mu(a, S, targets, profs, matrix=True, save=True, P=None, quiet=False):
    """kernel_closure.moments for each target (mu_1, mu_2) in 1/mm, one pass over the library. profs: names of
    S['prof'] or a dict name -> v(z). matrix=False: scalar moments only (S0, SQ, SR; for kappa at an estimate).
    Returns {target: dict of the moment arrays}; save writes <a.out>_mu<mu1>_<mu2>_moments.npz per target."""
    C, cb, db, B = S['C'], S['cb'], S['db'], S['B']
    P = KC.load_lib(a) if P is None else P
    assert 'd' in P, 'library without d (run_lib_d.bat)'
    pf = profs if isinstance(profs, dict) else {k: S['prof'][k] for k in profs}; profs = list(pf)
    mlib = float(P['mus']); mlib = mlib * 1e-3 if mlib > 1.0 else mlib        # libraries store 1/mm (test ones 1/um)
    assert abs(mlib - C.mus) < 1e-12, f'library mu_s {mlib} differs from the model {C.mus} (1/um)'
    # Libraries with narrow-angle diffusion in the legs (leg_diff): the kicks of a leg are a discretised diffusion whose
    # strength D_th scales with mu_s, and reweighting them to another mu_s is degenerate (variance x 1 / (rho (2 - rho))
    # per kick, ~27 kicks per mm of path; results_kernel/mus_ld/SUMMARY_mus_ld.md). Only two targets are exact:
    # (mu_ref, mu_ref), the library itself, and (mu_ref, 0), the matched backdrop, where every chain with a point
    # below D (a vertex or a leg's sub-step, zdeep) gets weight 0, as in the matched model and the --tag-below cut.
    ld = bool(P.get('leg_diff', False))
    if ld:
        assert 'zdeep' in P, 'leg_diff library without zdeep (built before 4 Dec 2026): cannot be cut at D'
        mr = mlib * 1e3
        bad = [t for t in targets if abs(t[0] - mr) > 1e-9 or not (abs(t[1]) < 1e-12 or abs(t[1] - mr) < 1e-9)]
        assert not bad, f'leg_diff library: only (mu_ref, mu_ref) and (mu_ref, 0) are exact targets, not {bad}'
    else:
        bfl = int(P.get('bf_nr', 4001))
        assert bfl == C.bf_nr, f'library b_f table ({bfl} points) differs from the model ({C.bf_nr}): X\'/X inconsistent'
    nb = int(P['nb']); edges0, dZ = float(P['edges0']), float(P['dZ'])
    mref = C.mus; fw = 1 - C.bf0
    ncls = len(KC.ZCLS) - 1; p = B.shape[1]; nleg = C.nleg; T = len(targets)
    mu = [(m1 * 1e-3, m2 * 1e-3) for m1, m2 in targets]
    phis = [_layers(S['zl'], B[:, j]) for j in range(p)]
    phi_tab = np.stack([f(C.zv) for f in phis], 1)
    E1, E2, Et = end_parts(C, phis, cb)
    vt = {k: pf[k](C.zv) for k in profs}
    ends = {k: end_scalar_parts(C, pf[k], cb, db) for k in profs}
    DL = DressedLayers(C); tabs = [DL.table(m1, m2) for m1, m2 in mu]
    flow_changes = any(abs(m1 - mref) > 1e-15 for m1, _ in mu)
    S0 = np.zeros((T, ncls * nb)); SM = np.zeros((T, ncls * nb, p * p))
    SQ = {k: np.zeros((T, ncls * nb)) for k in profs}; SQ2 = {k: np.zeros((T, ncls * nb)) for k in profs}
    SR = {k: np.zeros((T, ncls * nb)) for k in profs}
    cuts = chain_cuts(P['gid'], a.chunk); t0 = time.time()
    tl = (np.arange(nleg) + 0.5) / nleg
    for ib, (i0, i1) in enumerate(zip(cuts[:-1], cuts[1:])):
        gid = P['gid'][i0:i1]; z = P['z'][i0:i1].astype(float); ell = P['ell'][i0:i1].astype(float)
        sxo = P['sxo'][i0:i1].astype(float); W = P['W'][i0:i1].astype(float); dd = P['d'][i0:i1].astype(float)
        n = len(z)
        first = np.concatenate([[True], gid[1:] != gid[:-1]])
        kk = np.cumsum(first) - 1; st = np.nonzero(first)[0][kk]
        prev = np.maximum(np.arange(n) - 1, 0)
        sprev = np.where(first, 0.0, sxo[prev]); cs = np.sqrt(np.clip(1 - sprev ** 2, 0, 1))
        sc = np.nonzero(W > 0)[0]; Ws = W[sc]
        bi = np.clip(np.floor((P['Zg'][i0:i1][sc].astype(float) - edges0) / dZ).astype(np.int64), 0, nb - 1)
        zmx = np.maximum.accumulate(z + kk * 4096.0) - kk * 4096.0
        ci = np.clip(np.searchsorted(KC.ZCLS, zmx[sc], side='right') - 1, 0, ncls - 1)
        key = ci * nb + bi
        za = z[prev]; zlg = za[:, None] + (z - za)[:, None] * tl[None, :]
        z1, zs = z[st][sc], z[sc]
        lb = zlg >= DCH                                                    # leg sample points below D
        # reweighting factors per score
        zdp = np.maximum(z, P['zdeep'][i0:i1].astype(float)) if ld else z  # leg_diff: deepest point of each leg
        below = (zdp >= DCH).astype(float)
        n2 = segcum(below, st)[sc]; n1 = segcum(1 - below, st)[sc]
        l2 = np.where(first, 0.0, leg_below(za, z, ell)); l1 = np.where(first, 0.0, ell) - l2
        L1 = segcum(l1, st)[sc]; L2 = segcum(l2, st)[sc]
        need = np.ones(len(sc), bool) if flow_changes else ((z1 >= DCH) | (zs >= DCH))
        XR = x_ratios(C, DL, tabs, z1, zs, dd[sc], need)
        R = np.empty((T, len(sc)))
        for t, (m1, m2) in enumerate(mu):
            with np.errstate(divide='ignore'):
                R[t] = (m1 / mref) ** n1 * (m2 / mref) ** n2 * np.exp(-fw * ((m1 - mref) * L1 + (m2 - mref) * L2)) * XR[t]
        A = [sp.csr_matrix((Ws * R[t], (key, np.arange(len(sc)))), shape=(ncls * nb, len(sc))) for t in range(T)]
        for t in range(T):
            S0[t] += np.asarray(A[t].sum(axis=1)).ravel()
        # scalar pass for each profile
        for k in profs:
            v = C._v(z, vt[k]); am = (sxo - sprev) * v
            Psc = ((segcum(am, st) - am) - sprev * v)[sc]
            dvc = np.abs(v[:, None] - C._v(zlg.ravel(), vt[k]).reshape(zlg.shape)) * cs[:, None]
            c2a = np.where(first, 0.0, ell * cb * (dvc ** 2 * ~lb).sum(axis=1) / nleg)
            c2b = np.where(first, 0.0, ell * cb * (dvc ** 2 * lb).sum(axis=1) / nleg)
            d4a = np.where(first, 0.0, ell * db * (dvc ** 4 * ~lb).sum(axis=1) / nleg)
            d4b = np.where(first, 0.0, ell * db * (dvc ** 4 * lb).sum(axis=1) / nleg)
            Ce1, Ce2, Cet, De1, De2 = ends[k]
            e = lambda tab: C._lin(tab, z1, 5.0) + C._lin(tab, zs, 5.0)
            ca, cbb, ct_, da, dbb = (segcum(c2a, st)[sc] + e(Ce1), segcum(c2b, st)[sc] + e(Ce2), e(Cet),
                                     segcum(d4a, st)[sc] + e(De1), segcum(d4b, st)[sc] + e(De2))
            x2 = (K0 * Psc) ** 2
            for t, (m1, m2) in enumerate(mu):
                Cs = m1 * ca + m2 * cbb + ct_; Ds = m1 * da + m2 * dbb
                Q = x2 + 2 * Cs; Rr = x2 ** 2 / 24 + Ds + Cs ** 2 / 2 + x2 * Cs / 2
                SQ[k][t] += A[t] @ Q; SQ2[k][t] += A[t] @ (Q * Q); SR[k][t] += A[t] @ Rr
        if not matrix:
            continue
        # matrix pass in the spline basis
        Ph = C._lin(phi_tab, z, 1.0)
        am = (sxo - sprev)[:, None] * Ph
        Pv = ((segcum(am, st) - am) - sprev[:, None] * Ph)[sc]
        dl = (Ph[:, None, :] - C._lin(phi_tab, zlg.ravel(), 1.0).reshape(n, nleg, p)) * cs[:, None, None]
        w = (ell * cb / nleg)[:, None]
        Cma = np.einsum('nlp,nlq->npq', dl * ~lb[:, :, None], dl).reshape(n, p * p) * w; Cma[first] = 0.0
        Cmb = np.einsum('nlp,nlq->npq', dl * lb[:, :, None], dl).reshape(n, p * p) * w; Cmb[first] = 0.0
        del dl
        e = lambda tab: C._lin(tab, z1, 5.0) + C._lin(tab, zs, 5.0)
        Ma = segcum(Cma, st)[sc] + e(E1); Mb = segcum(Cmb, st)[sc] + e(E2); Mt = e(Et)
        del Cma, Cmb
        Pk = K0 ** 2 * (Pv[:, :, None] * Pv[:, None, :]).reshape(len(sc), p * p)
        for t, (m1, m2) in enumerate(mu):
            SM[t] += A[t] @ (Pk + 2 * (m1 * Ma + m2 * Mb + Mt))
        del Ma, Mb, Mt, Pk
        if ib % 10 == 0 and not quiet:
            print(f'  block {ib + 1}/{len(cuts) - 1}: {time.time() - t0:.0f} s', flush=True)
    sh = (ncls, nb); res = {}
    for t, (m1, m2) in enumerate(targets):
        out = dict(S0=S0[t].reshape(sh), zcls=KC.ZCLS, nchain=int(P['nchain']),
                   edges0=edges0, dZ=dZ, nb=nb, cb=cb, db=db, B=S['B'], zl=S['zl'], ct=S['ct'], lib=a.lib,
                   names=np.array(list(profs)), mu1=m1, mu2=m2, mu_ref=mref * 1e3)
        if matrix:
            out['SM'] = SM[t].reshape(ncls, nb, p, p)
        for k in profs:
            out['SQ_' + k] = SQ[k][t].reshape(sh); out['SQ2_' + k] = SQ2[k][t].reshape(sh); out['SR_' + k] = SR[k][t].reshape(sh)
        res[(m1, m2)] = out
        if save:
            np.savez(f'{a.out}_{mu_tag(m1, m2)}_moments.npz', **out)
    if not quiet:
        print(f'moments at {T} targets: {len(cuts) - 1} blocks in {time.time() - t0:.0f} s'
              + (f' -> {a.out}_mu*_moments.npz' if save else ''), flush=True)
    return res


class EHFlayer(EHFfast):
    """EHF n = 1 term with mu_s(z) per layer, in EHF units of mu_ref: the attenuation sum mu dz Sum_l (1 - b_l) takes
    each layer's own mu, and the backscatter at the plane is scaled by mu(Z) / mu_ref. mu_l: (nz,) in 1/mm."""

    def set_mu(self, mu_l):
        self.wl = np.asarray(mu_l, float) * 1e-3 / self.mus

    def curve(self, j, v, vplane, taus):
        L = j + 1; M = len(self.a)
        w = self.wl[:L]
        return self._curve_w(j, v, vplane, taus, np.repeat(w, M)) * w[-1]

    def _curve_w(self, j, v, vplane, taus, wrep):
        import ehf_fast as EF
        k, gam = self.k, self.gam
        Z = self.Zb[j]; L = j + 1; M = len(self.a)
        zl = self.zc[:L][:, None, None]
        vl = np.asarray(v[:L], float)[:, None, None]
        a = self.a[None, :, None]; s2 = (self.s ** 2)[None, :, None]
        s = self.kap + k / Z
        sig = 1 / math.sqrt((gam ** 2 + s ** 2) / (4 * gam))
        tw = self.bw * min(1.0, math.sqrt(3 / max(self.mus * Z, 1e-12)))
        fine = min(sig, tw) / self.nfine
        md = self.mus * self.dz
        pref = (k / (2 * math.pi * Z)) ** 2
        yy, wy = EF.sgrid(0.0, fine, self.nsig * sig)
        envy = -gam * yy ** 2 / 4 - (s * yy) ** 2 / (4 * gam)
        ry = yy[None, None, :] * (1 - zl / Z)
        by = np.exp(-ry ** 2 / s2).reshape(L * M, -1)
        out = np.zeros(len(taus))
        Lw = wrep.reshape(L, M)[:, 0].sum()
        for it, tau in enumerate(taus):
            xd = -vplane * tau; u = k * xd / Z
            off = abs(s * u / (gam ** 2 + s ** 2) - xd)
            if off > self.nsig * sig:
                continue
            xx, wx = EF.sgrid(xd, fine, off + self.nsig * sig)
            envx = -gam * xx ** 2 / 4 - (s * xx - u) ** 2 / (4 * gam)
            rx = xx[None, None, :] * (1 - zl / Z) + (xd * zl / Z + vl * tau)
            bx = (a * np.exp(-rx ** 2 / s2)).reshape(L * M, -1)
            E = Lw - (bx * wrep[:, None]).T @ by
            Wt = np.exp(envx[:, None] + envy[None, :] - md * E)
            out[it] = float((Wt * Wt[::-1, ::-1] * (wx[:, None] * wy[None, :])).sum()) * pref
        return out


def check(a, S):
    C = S['C']
    DL = DressedLayers(C)
    for m in (17.5, 30.0, 42.0):
        Dm = Dressed(m, DL.D.rho, DL.D.b, DL.D.z[-1], dz=DL.D.dz, w0=C.WE.w0)
        T = DL.table(m * 1e-3, m * 1e-3)
        ok = (T > 1e-250) & (Dm.I > 1e-250)
        print(f'dressed tables, homogeneous {m}/mm: max |ln I_layers - ln I_Dressed| = '
              f'{np.abs(np.log(T[ok]) - np.log(Dm.I[ok])).max():.1e} over {ok.mean():.3f} of the table '
              f'(rest below 1e-250 in both: {bool(((T <= 1e-250) == (Dm.I <= 1e-250)).all())})', flush=True)
    # EHF with layers: uniform weights reproduce EHFfast
    from run_model_c import _medium
    from model_b import kernel_cut
    pdf, med = _medium('blood', 0.49, KC.ZMOD)
    kern = kernel_cut(pdf, 20.0)
    E0 = EHFfast(med.mus, med.g, med.dz, med.nz, kernel=kern); EL = EHFlayer(med.mus, med.g, med.dz, med.nz, kernel=kern)
    v = KC.vprof(med.zc, 2000.0, 5000.0, 0.0); taus = np.array([0.0, 2e-5, 2e-4, 2e-3])
    j = int(round(1500 / med.dz)) - 1
    EL.set_mu(np.full(med.nz, med.mus))
    r = EL.curve(j, v, float(v[j]), taus) / E0.curve(j, v, float(v[j]), taus)
    print(f'EHF layers, uniform mu: ratio to EHFfast at 1.5 mm {" ".join(f"{x:.12f}" for x in r)}', flush=True)
    E3 = EHFfast(30.0, med.g, med.dz, med.nz, kernel=kern); EL.set_mu(np.full(med.nz, 30.0))
    r = EL.curve(j, v, float(v[j]), taus) / E3.curve(j, v, float(v[j]), taus) / (30.0 / med.mus)
    print(f'EHF layers, uniform 30/mm against EHFfast(30/mm) (scaled by mu ratio): {" ".join(f"{x:.6f}" for x in r)}', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--case', default='static', choices=('', 'static'))
    p.add_argument('--lib', default=''); p.add_argument('--out', default='')
    p.add_argument('--moments', action='store_true'); p.add_argument('--check', action='store_true')
    p.add_argument('--mu', nargs='+', default=['35,35'], help='targets mu_1,mu_2 in 1/mm')
    p.add_argument('--profs', nargs='+', default=['true', 'true_spl', 'mcfit'])
    p.add_argument('--chunk', type=int, default=300000)
    a = p.parse_args(); a.half = -1
    out = KC.use_case(a.case) if a.case else 'results_kernel/kc_n26'
    a.out = a.out or out; a.lib = a.lib or KC.LIB
    S = KC.setup()
    if a.check:
        check(a, S)
    if a.moments:
        moments_mu(a, S, [tuple(float(x) for x in m.split(',')) for m in a.mu], a.profs)
