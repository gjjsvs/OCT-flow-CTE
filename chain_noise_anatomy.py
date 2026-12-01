"""Anatomy of the chain noise of model C (CPU; Claude, 1 Dec 2026; asked by Gijs).

Where does the Monte Carlo noise of model C's wide part come from, and can a sampling change inside model C (same
physics) cut it? Blood, theta_c 20 deg, matched backdrop, gates to 3 mm (the deep_blood library and runs).

Stage lib (the 2^22-chain library results_modelC/deep_blood/paths/paths_blood_th20_n26.npz, seed 2):
  per score the contribution c(tau) = W exp(lgt) cos(K0 tau P) as WidePaths.eval_paths, for the true profile v_t
  and two reference profiles v_r (the estimates of the matched generic-start fit to the MC data and of the
  synthetic exact-model test), summed per chain and gate bin (a chain can score more than once in a bin).
  - predicted chain noise of |g| of one 2^22-chain estimate (G = G1 + H, G1 the n = 1 term of the deep_blood run):
    Var(g) = Sum_chains (u_t e(tau) - g u_0 e(0))^2 / G(0)^2, e the chain's share of H, u the sign of G; in chi2 per
    point (/ sigma(Z)^2, mean over lags 1..26), compared with the measured two-seed noise of fwd_chain_conv.md;
  - predicted noise of the v-dependence G_lib(v_t) - G_lib(v_r) (what the fit takes from the library), for the
    synthetic-test step compared with the two-half measurement of lib_noise_check.py (SUMMARY_smooth.md);
  - heavy tails per band and order class: contributing chains m, ESS = (Sum w)^2 / Sum w^2 of the chain sums,
    shares of Sum w and Sum w^2 carried by the top 0.1 % / 1 % of chains, and the same for the v-dependence
    delta = c(v_t) - c(v_r) at the lag of each gate where the MC data have g = 1/e.
Stage fresh (new chains on the CPU, same settings, seed 11): a copy of the WidePaths.run loop that records per score
  order n, z1, zn, lateral offset d, cos of the final turn cup, f(z1), X(z1, zn, d), p(cup), W, Z_g, and that also
  evaluates, at every vertex, the conditional expectation of the next score over the last leg (direction and length
  resampled M times from the same state; the chain continues with its original draw). Replacing each score by that
  conditional mean is what an exact integration of the last leg would achieve (e.g. forced scoring toward the beam):
  Var(orig) / Var(cond) per band is the gain of such a change, for W and for the v-dependence at three lags.
Stage report: table, figure, SUMMARY_chain_noise.md in results_modelC/chain_noise.
Usage: python chain_noise_anatomy.py --stage lib|fresh|report [--nfresh 131072] [--batch 8192] [--M 16]
"""
import os, sys, math, time, argparse
sys.path.insert(0, os.getcwd())
import numpy as np

OUT = 'results_modelC/chain_noise'
LIB = 'results_modelC/deep_blood/paths/paths_blood_th20_n26.npz'
MCF = 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz'
CRUN = 'results_modelC/deep_blood/modelC_blood_th20_n26.npz'
FITS = {'generic': 'results_modelC/fits/invc_blood_zg6000_cap15_C_th20_z3000_n26g.npz',
        'synth': 'results_modelC/fits/invc_blood_synthC20s3_zg6000_cap15_C_th20_z3000_n26.npz'}
BANDS = [(300, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000)]
CBANDS = [(300, 1000), (1000, 1600), (1600, 2000), (2000, 2500), (2500, 3000)]      # bands of fwd_chain_conv.md
MEAS_LEVEL = [3.29, 7.09, 18.1, 30.3, 13.4]           # chain noise of one 2^22 estimate, fwd_chain_conv / SUMMARY_deep6
SBANDS = [(500, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000)]      # bands of SUMMARY_smooth.md
MEAS_VAR = [0.01, 1.46, 13.68, 8.30, 30.34]           # library 2^22 v-dependence noise, synthetic step (lib_noise_check)

p = argparse.ArgumentParser()
p.add_argument('--stage', required=True, choices=['lib', 'fresh', 'report'])
p.add_argument('--nfresh', type=int, default=2 ** 17)
p.add_argument('--batch', type=int, default=2 ** 13)
p.add_argument('--M', type=int, default=16)
p.add_argument('--tag', default='', help='fresh stage: output fresh_stats_<tag or seed>.npz; the report combines all')
p.add_argument('--seed', type=int, default=11)
a = p.parse_args()
os.makedirs(OUT, exist_ok=True)


def setup():
    from run_model_c import _medium
    from model_c_path import WidePaths
    from invert_global import vprof
    import invert_model_c as IMC
    pdf, med = _medium('blood', 0.49, 2000.0)
    vt = lambda z: vprof(z, 2000.0, 5000.0, 0.0)
    C = WidePaths(med.mus, pdf, vt, thc_deg=20.0, zmed=2000.0, gpu=False)
    vr = {}
    for k, fn in FITS.items():
        R = np.load(fn, allow_pickle=True); zl, vl = R['zc'], R['v_est']
        vr[k] = (lambda zl, vl: (lambda z: np.where((np.asarray(z) > 0) & (np.asarray(z) < 2000.0),
                                                    np.interp(z, zl, vl, left=0.0, right=0.0), 0.0)))(zl, vl)
    Zp, taus, gd, sig, _ = IMC.load_data(MCF, 3000.0, 50.0)
    return C, vt, vr, Zp, taus, gd, sig


def tau_e(Zp, taus, gd):
    """Per gate the lag where the MC |g| crosses 1/e (log-interpolated) and the index of the nearest lag."""
    te = np.full(len(Zp), np.nan)
    for i, g in enumerate(gd):
        j = np.nonzero(g < math.exp(-1))[0]
        if len(j) and j[0] > 0:
            j = j[0]; x0, x1 = math.log(taus[j - 1]), math.log(taus[j]); y0, y1 = g[j - 1], g[j]
            te[i] = math.exp(x0 + (math.exp(-1) - y0) * (x1 - x0) / (y1 - y0))
    it = np.array([int(np.argmin(np.abs(np.log(taus[1:]) - math.log(t)))) + 1 for t in te])
    return te, it


# ---------------------------------------------------------------------------------------------------- stage lib
def per_score(C, P, vfun, taus, chunk=3_000_000):
    """c(tau) per score (W > 0) of the library for profile vfun, as _PathBlock.add on the CPU; (nscore, ntau)."""
    from model_c_path import chain_cuts
    from model_b import K0
    vtab = vfun(C.zv); lge = C.lge_table(vfun, taus)
    out = []
    cuts = chain_cuts(P['gid'], chunk)
    for a0, b0 in zip(cuts[:-1], cuts[1:]):
        gid = P['gid'][a0:b0]; z = P['z'][a0:b0].astype(float); ell = P['ell'][a0:b0].astype(float)
        sxo = P['sxo'][a0:b0].astype(float); W = P['W'][a0:b0].astype(float)
        first = np.r_[True, gid[1:] != gid[:-1]]
        pos = np.arange(len(z)); st = np.nonzero(first)[0][np.cumsum(first) - 1]; prev = np.maximum(pos - 1, 0)
        sprev = np.where(first, 0.0, sxo[prev]); cs = np.sqrt(np.clip(1 - sprev ** 2, 0, 1))
        sc = np.nonzero(W > 0)[0]
        z1 = z[st][sc]; zsc = z[sc]; za = z[prev]
        tl = (np.arange(C.nleg) + 0.5) / C.nleg
        zl = za[:, None] + (z - za)[:, None] * tl[None, :]
        v = C._v(z, vtab); aa = (sxo - sprev) * v
        ca = np.cumsum(aa); A = ca - (ca[st] - aa[st])
        Psc = ((A - aa) - sprev * v)[sc]
        dvc = np.abs(v[:, None] - C._v(zl.ravel(), vtab).reshape(zl.shape)) * cs[:, None]
        del zl
        res = np.empty((len(sc), len(taus)))
        for it, t in enumerate(taus):
            if t == 0:
                lgm = np.zeros(len(z))
            else:
                r = t * dvc
                lgm = -C.mus * ell * (C.bf0 - C._b(r.ravel()).reshape(r.shape)).mean(axis=1)
                lgm = np.where(first, 0.0, lgm)
            cl = np.cumsum(lgm); Lc = cl - (cl[st] - lgm[st])
            lgt = Lc[sc] + C._lin(lge[:, it], z1, 5.0) + C._lin(lge[:, it], zsc, 5.0)
            res[:, it] = W[sc] * np.exp(lgt) * np.cos(K0 * t * Psc)
        out.append(res)
        print(f'  per_score block {a0}-{b0}: {len(sc)} scores', flush=True)
    return np.concatenate(out)


def top_shares(w):
    """For chain sums w (one band): m, ESS, shares of Sum w and Sum w^2 by the top 0.1 % / 1 % (by w^2), n50 = chains
    carrying half of Sum w^2."""
    w = w[w != 0]; m = len(w)
    if m == 0:
        return dict(m=0)
    w2 = np.sort(w ** 2)[::-1]; aw = np.abs(w)[np.argsort(-w ** 2)]
    k1, k2 = max(1, int(math.ceil(1e-3 * m))), max(1, int(math.ceil(1e-2 * m)))
    c2 = np.cumsum(w2) / w2.sum()
    return dict(m=m, ess=float(aw.sum() ** 2 / w2.sum()), s1=float(aw[:k1].sum() / aw.sum()), s2=float(aw[:k2].sum() / aw.sum()),
                v1=float(c2[k1 - 1]), v2=float(c2[k2 - 1]), n50=int(np.searchsorted(c2, 0.5) + 1))


def stage_lib():
    t0 = time.time()
    C, vt, vr, Zp, taus, gd, sig = setup()
    P = dict(np.load(LIB, allow_pickle=True))
    nchain, edges0, dZ, nb = int(P['nchain']), float(P['edges0']), float(P['dZ']), int(P['nb'])
    assert np.allclose(P['taus'], taus)
    sc = np.nonzero(P['W'] > 0)[0]
    gid = P['gid'][sc].astype(np.int64); n = P['n'][sc].astype(np.int64); Zg = P['Zg'][sc].astype(float)
    bi = np.clip(np.floor((Zg - edges0) / dZ).astype(np.int64), 0, nb - 1)
    print(f'library: {len(P["z"])} vertices, {len(sc)} scores, {nchain} chains; setup {time.time() - t0:.0f} s', flush=True)
    cvt = per_score(C, P, vt, taus)
    cr = {k: per_score(C, P, f, taus) for k, f in vr.items()}
    print(f'per-score contributions done, {time.time() - t0:.0f} s', flush=True)
    # groups (chain, bin): keys are non-decreasing (vertices sorted by chain, Z_g non-decreasing along a chain)
    key = gid * nb + bi
    assert np.all(np.diff(key) >= 0)
    gs = np.r_[0, np.nonzero(np.diff(key))[0] + 1]
    gb = bi[gs]; norm = nchain * dZ
    e = np.add.reduceat(cvt, gs, axis=0) / norm                       # (ngroup, ntau) chain shares of H(v_t)
    er = {k: np.add.reduceat(c, gs, axis=0) / norm for k, c in cr.items()}
    CR = np.load(CRUN); G1 = CR['G1']; Zc = CR['Zg']
    bz = np.round((Zp - edges0) / dZ - 0.5).astype(int)              # bin of each data gate
    assert np.allclose(edges0 + dZ * (bz + 0.5), Zp) and np.allclose(Zc, Zp)
    nt = len(taus)
    H = np.stack([np.bincount(gb, weights=e[:, t], minlength=nb) for t in range(nt)], 1)
    Hr = {k: np.stack([np.bincount(gb, weights=x[:, t], minlength=nb) for t in range(nt)], 1) for k, x in er.items()}
    G = G1 + H[bz]; G0 = G[:, :1]; u = np.sign(G); g = np.abs(G) / np.abs(G0)
    # predicted level noise of |g|
    ub = np.zeros((nb, nt)); ub[bz] = u; gbb = np.zeros((nb, nt)); gbb[bz] = g
    dlev = ub[gb] * e - gbb[gb] * ub[gb, :1] * e[:, :1]
    var_lev = np.stack([np.bincount(gb, weights=dlev[:, t] ** 2, minlength=nb) for t in range(nt)], 1)[bz] / G0 ** 2
    chi_lev = (var_lev[:, 1:] / sig[:, None] ** 2).mean(axis=1)
    out = dict(Zp=Zp, taus=taus, sig=sig, chi_lev=chi_lev, H=H[bz], G1=G1)
    # predicted noise of the v-dependence for each reference profile
    for k in er:
        dH = (H - Hr[k])[bz]
        dg = ub[bz] * dH / G0                                           # library part of g(v_t) - g(v_r)
        dgb = np.zeros((nb, nt)); dgb[bz] = dg
        dd = ub[gb] * (e - er[k]) - dgb[gb] * ub[gb, :1] * e[:, :1]
        var_d = np.stack([np.bincount(gb, weights=dd[:, t] ** 2, minlength=nb) for t in range(nt)], 1)[bz] / G0 ** 2
        out[f'chi_var_{k}'] = (var_d[:, 1:] / sig[:, None] ** 2).mean(axis=1)
        out[f'dg_{k}'] = dg
    # heavy tails per band and order class: tau = 0 weights, and the v-dependence (generic step) at the 1/e lag
    te, it = tau_e(Zp, taus, gd)
    itb = np.zeros(nb, int); itb[bz] = it
    lagc = itb[bi]                                                      # 1/e lag of each score's gate
    dsc = (cvt[np.arange(len(sc)), lagc] - cr['generic'][np.arange(len(sc)), lagc])
    w0 = cvt[:, 0]
    cls = np.minimum(n, 4) - 2
    zb = edges0 + dZ * (bi + 0.5)
    rows = []
    for (b0, b1) in BANDS:
        mband = (zb >= b0) & (zb < b1)
        for cname, cm in (('all', mband), ('n=2', mband & (cls == 0)), ('n=3', mband & (cls == 1)), ('n>=4', mband & (cls == 2))):
            ii = np.nonzero(cm)[0]
            if len(ii) == 0:
                rows.append((b0, b1, cname, dict(m=0), dict(m=0), 0)); continue
            g_ = gid[ii]; s_ = np.r_[0, np.nonzero(np.diff(g_))[0] + 1]
            ws = np.add.reduceat(w0[ii], s_); ds = np.add.reduceat(dsc[ii], s_)
            rows.append((b0, b1, cname, top_shares(ws), top_shares(ds), len(ii)))
    # largest single-chain share of the v-dependence variance per gate
    dg_s = np.zeros(len(gs)); dg_s[:] = (e - er['generic'])[np.arange(len(gs)), itb[gb]]
    tot = np.bincount(gb, weights=dg_s ** 2, minlength=nb)
    mx = np.zeros(nb); np.maximum.at(mx, gb, dg_s ** 2)
    out['maxshare_var'] = (mx / np.maximum(tot, 1e-300))[bz]
    out['te'] = te; out['it'] = it
    np.savez(os.path.join(OUT, 'lib_stats.npz'), rows=np.array(rows, dtype=object), **out)
    print(f'stage lib done in {time.time() - t0:.0f} s', flush=True)


# ---------------------------------------------------------------------------------------------------- stage fresh
def stage_fresh():
    from model_b import K0
    t0 = time.time()
    C, vt, vr_all, Zp, taus, gd, sig = setup()
    vr = vr_all['generic']
    te, _ = tau_e(Zp, taus, gd)
    tk = np.array([np.nanmedian(te[(Zp >= b0) & (Zp < b1)]) for b0, b1 in ((300, 1000), (1000, 2000), (2000, 3000))])
    print('lags (1/e of the MC data, band medians 0.3-1 / 1-2 / 2-3 mm):', tk, flush=True)
    vtab = {'t': vt(C.zv), 'r': vr(C.zv)}; lge = {'t': C.lge_table(vt, tk), 'r': C.lge_table(vr, tk)}
    Lmax, dZ = 6100.0, 50.0; edges0 = -dZ / 2; nb = int(math.floor((Lmax / 2 - edges0) / dZ))
    N, B, M = a.nfresh, a.batch, a.M
    rng = np.random.default_rng(a.seed)
    lam, zs, mix = C.muw, C.zmed, 0.5
    origW = np.zeros(N * nb); origD = np.zeros((3, N * nb))
    cWA = np.zeros(N * nb); cWB = np.zeros(N * nb); cDA = np.zeros((3, N * nb)); cDB = np.zeros((3, N * nb))
    rec = {k: [] for k in ('gid', 'n', 'z1', 'zn', 'd', 'cup', 'f', 'X', 'p', 'W', 'Zg')}
    down = np.array([0.0, 0.0, 1.0])

    def contrib(W, z1, zn, P_, lg, sx_last, v_):
        """W exp(lgt) cos(K0 tau ph) at the three lags (n, 3); P_ before the score, sx_last the arriving x-direction."""
        ph = P_ - sx_last * C._v(zn, vtab[v_])
        lgt = lg + C._lin(lge[v_], z1, 5.0) + C._lin(lge[v_], zn, 5.0)
        return W[:, None] * np.exp(lgt) * np.cos(K0 * tk[None, :] * ph[:, None])

    for b0 in range(0, N, B):
        n = min(B, N - b0)
        u = rng.random(n); pick = rng.random(n) < mix
        z1 = np.where(pick, u * zs, -np.log1p(-u * (1 - math.exp(-lam * zs))) / lam)
        f = mix / zs + (1 - mix) * lam * np.exp(-lam * z1) / (1 - math.exp(-lam * zs))
        s_in = np.tile(down, (n, 1)); s = C._sample_dir(s_in, rng)
        z = z1.copy(); x = np.zeros(n); y = np.zeros(n); Ls = z1.copy()
        P = {'t': s[:, 0] * C._v(z1, vtab['t']), 'r': s[:, 0] * C._v(z1, vtab['r'])}
        lg = {'t': np.zeros((n, 3)), 'r': np.zeros((n, 3))}
        idx = np.arange(n) + b0; w0 = 1.0 / (f * C.ppi)
        for order in range(2, 401):
            # conditional expectation of this order's score over the last leg (direction from s_in, length)
            m = len(idx); rr = np.repeat(np.arange(m), M); half = np.tile(np.arange(M) < M // 2, m)
            sp = C._sample_dir(s_in[rr], rng); lp = -np.log1p(-rng.random(m * M)) / lam
            zp = z[rr] + lp * sp[:, 2]
            okp = (zp >= 0) & (zp <= zs) & (Ls[rr] + lp + zp <= Lmax) & (-sp[:, 2] < C.cthc)
            k = np.nonzero(okp)[0]
            if len(k):
                rk = rr[k]
                xp_ = x[rk] + lp[k] * sp[k, 0]; yp_ = y[rk] + lp[k] * sp[k, 1]
                Wp = w0[rk] * C._p(-sp[k, 2]) * C._X(z1[rk], zp[k], np.sqrt(xp_ ** 2 + yp_ ** 2))
                Zgp = 0.5 * (Ls[rk] + lp[k] + zp[k])
                bip = np.floor((Zgp - edges0) / dZ).astype(np.int64); keep = bip < nb
                k, rk, Wp, bip = k[keep], rk[keep], Wp[keep], bip[keep]
                dP = (sp[k, 0] - s[rk, 0])                              # replaces the original direction's update
                cc = {}
                for v_ in ('t', 'r'):
                    Pn = P[v_][rk] + dP * C._v(z[rk], vtab[v_])
                    lgn = lg[v_][rk] + C._lgm(z[rk], zp[k], lp[k], sp[k, 0], tk, vtab[v_])
                    cc[v_] = contrib(Wp, z1[rk], zp[k], Pn, lgn, sp[k, 0], v_)
                key = (idx[rk] - b0) * nb + bip; hA = half[k]; ln = n * nb; gsl = slice(b0 * nb, b0 * nb + ln)
                cWA[gsl] += np.bincount(key[hA], weights=Wp[hA], minlength=ln) / (M // 2)
                cWB[gsl] += np.bincount(key[~hA], weights=Wp[~hA], minlength=ln) / (M - M // 2)
                for j in range(3):
                    dj = cc['t'][:, j] - cc['r'][:, j]
                    cDA[j, gsl] += np.bincount(key[hA], weights=dj[hA], minlength=ln) / (M // 2)
                    cDB[j, gsl] += np.bincount(key[~hA], weights=dj[~hA], minlength=ln) / (M - M // 2)
            # the original leg (as WidePaths.run, straight legs)
            ell = -np.log1p(-rng.random(m)) / lam
            zn = z + ell * s[:, 2]; xn = x + ell * s[:, 0]; yn = y + ell * s[:, 1]
            ok = (zn >= 0) & (zn <= zs) & (Ls + ell + zn <= Lmax)
            if not ok.any():
                break
            sel = np.nonzero(ok)[0]
            idx, z1, f, w0, s_in, s, z, zn, xn, yn, Ls, ell = (q[sel] for q in (idx, z1, f, w0, s_in, s, z, zn, xn, yn, Ls, ell))
            for v_ in ('t', 'r'):
                P[v_] = P[v_][sel]; lg[v_] = lg[v_][sel] + C._lgm(z, zn, ell, s[:, 0], tk, vtab[v_])
            x, y, z, Ls = xn, yn, zn, Ls + ell
            cup = -s[:, 2]; wide = cup < C.cthc
            if wide.any():
                k = np.nonzero(wide)[0]
                d = np.sqrt(x[k] ** 2 + y[k] ** 2); pk = C._p(cup[k]); Xk = C._X(z1[k], z[k], d)
                W = w0[k] * pk * Xk; Zg = 0.5 * (Ls[k] + z[k])
                bi = np.floor((Zg - edges0) / dZ).astype(np.int64); keep = bi < nb
                k, d, pk, Xk, W, Zg, bi = (q[keep] for q in (k, d, pk, Xk, W, Zg, bi))
                cc = {v_: contrib(W, z1[k], z[k], P[v_][k], lg[v_][k], s[k, 0], v_) for v_ in ('t', 'r')}
                key = (idx[k] - b0) * nb + bi; ln = n * nb; gsl = slice(b0 * nb, b0 * nb + ln)
                origW[gsl] += np.bincount(key, weights=W, minlength=ln)
                for j in range(3):
                    origD[j, gsl] += np.bincount(key, weights=cc['t'][:, j] - cc['r'][:, j], minlength=ln)
                for kk_, val in (('gid', idx[k]), ('n', np.full(len(k), order)), ('z1', z1[k]), ('zn', z[k]), ('d', d),
                                 ('cup', cup[k]), ('f', f[k]), ('X', Xk), ('p', pk), ('W', W), ('Zg', Zg)):
                    rec[kk_].append(val)
            sn = C._sample_dir(s, rng)
            for v_ in ('t', 'r'):
                P[v_] = P[v_] + (sn[:, 0] - s[:, 0]) * C._v(z, vtab[v_])
            s_in, s = s, sn
        print(f'  batch {b0 // B + 1}/{int(math.ceil(N / B))}: {time.time() - t0:.0f} s', flush=True)
    rec = {k: np.concatenate(v) for k, v in rec.items()}
    np.savez(os.path.join(OUT, f'fresh_stats_{a.tag or a.seed}.npz'), N=N, M=M, nb=nb, dZ=dZ, edges0=edges0, tk=tk, seed=a.seed,
             **{f'rec_{k}': v for k, v in rec.items()},
             **_fresh_var(origW, origD, cWA, cWB, cDA, cDB, N, nb))
    print(f'stage fresh done in {time.time() - t0:.0f} s; {len(rec["W"])} scores', flush=True)


def _fresh_var(origW, origD, cWA, cWB, cDA, cDB, N, nb):
    """Per bin: sums and variances (sum over chains of squared chain-bin sums) of the original scores and of their
    conditional means over the last leg, the latter corrected for the finite M (halves A, B)."""
    sh = (N, nb)
    oW = origW.reshape(sh); A, B = cWA.reshape(sh), cWB.reshape(sh); cW = 0.5 * (A + B)
    v = lambda c: (c ** 2).sum(0) - c.sum(0) ** 2 / N              # sum over chains of squared deviations
    out = dict(sumW=oW.sum(0), sumWc=cW.sum(0), varW=v(oW),
               varWc=v(cW) - ((A - B) ** 2).sum(0) / 4, resWc=((A - B) ** 2).sum(0) / 4)
    for j in range(3):
        oD = origD[j].reshape(sh); A, B = cDA[j].reshape(sh), cDB[j].reshape(sh); cD = 0.5 * (A + B)
        out[f'sumD{j}'] = oD.sum(0); out[f'sumDc{j}'] = cD.sum(0); out[f'varD{j}'] = v(oD)
        out[f'varDc{j}'] = v(cD) - ((A - B) ** 2).sum(0) / 4
    return out


# ---------------------------------------------------------------------------------------------------- stage report
def _combine_fresh():
    """Sum the per-bin sums and variances of all fresh_stats_*.npz (independent seeds); concatenate the records."""
    import glob
    fs = sorted(glob.glob(os.path.join(OUT, 'fresh_stats_*.npz')))
    if not fs:
        return None
    Fs = [dict(np.load(f, allow_pickle=True)) for f in fs]
    out = {k: Fs[0][k] for k in ('nb', 'dZ', 'edges0', 'tk', 'M')}
    assert all(np.allclose(F['tk'], out['tk']) and int(F['M']) == int(out['M']) for F in Fs)
    out['N'] = sum(int(F['N']) for F in Fs); out['seed'] = ', '.join(str(int(F['seed'])) for F in Fs)
    for k in Fs[0]:
        if k.startswith(('sum', 'var', 'res')):
            out[k] = sum(F[k] for F in Fs)
        elif k.startswith('rec_'):
            out[k] = np.concatenate([F[k] for F in Fs])
    out['per'] = Fs
    return out


def _gains(F, mb, j):
    """Variance ratios in bins mb: ideal last-leg integration (finite-M residual removed), the M-sample resampling
    estimator as run (residual kept), and the same two for the v-dependence at lag j."""
    vW, vWc, rW = F['varW'][mb].sum(), F['varWc'][mb].sum(), F['resWc'][mb].sum()
    vD, vDc = F[f'varD{j}'][mb].sum(), F[f'varDc{j}'][mb].sum()
    return vW / max(vWc, 1e-300), vW / max(vWc + rW, 1e-300), vD / max(vDc, 1e-300)


def stage_report():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    L = np.load(os.path.join(OUT, 'lib_stats.npz'), allow_pickle=True)
    Fr = _combine_fresh()
    Zp = L['Zp']
    bm = lambda arr, bands: [float(np.mean(arr[(Zp >= b0) & (Zp < b1)])) for b0, b1 in bands]
    T = ['# Chain noise of model C: anatomy (blood, theta_c 20 deg, matched backdrop, gates to 3 mm)\n',
         'Library: results_modelC/deep_blood/paths/paths_blood_th20_n26.npz (2^22 chains, seed 2, pruned to 99.9 % per bin). '
         'chi2 per point = noise variance of |g| / data noise variance sigma(Z)^2, mean over lags 1-26 and the gates of the band.\n',
         '## Predicted from the library vs measured\n',
         '| band | level, predicted | level, measured (two seeds, fwd_chain_conv) |', '|---|---|---|']
    pl = bm(L['chi_lev'], CBANDS)
    for (b0, b1), x, y in zip(CBANDS, pl, MEAS_LEVEL):
        T.append(f'| {b0 / 1e3:g}-{b1 / 1e3:g} mm | {x:.2f} | {y:.2f} |')
    T += ['', '| band | v-dependence, synthetic step, predicted | measured (two halves, lib_noise_check) | '
          'generic-fit step, predicted |', '|---|---|---|---|']
    ps, pg = bm(L['chi_var_synth'], SBANDS), bm(L['chi_var_generic'], SBANDS)
    for (b0, b1), x, y, z in zip(SBANDS, ps, MEAS_VAR, pg):
        T.append(f'| {b0 / 1e3:g}-{b1 / 1e3:g} mm | {x:.2f} | {y:.2f} | {z:.2f} |')
    T += ['', '## Heavy tails per band and order class (chain sums; the v-dependence at the 1/e lag, generic-fit step)\n',
          '| band | class | scores | chains m | ESS (tau 0) | ESS / m | top 0.1 % / 1 %: share of Sum w | of Sum w^2 | '
          'v-dep.: chains m | top 0.1 % / 1 % share of Sum delta^2 | chains with half of Sum delta^2 |',
          '|---|---|---|---|---|---|---|---|---|---|---|']
    for b0, b1, cname, s, sd, ns in L['rows']:
        if s.get('m', 0) == 0:
            continue
        T.append(f'| {b0 / 1e3:g}-{b1 / 1e3:g} mm | {cname} | {ns} | {s["m"]} | {s["ess"]:.0f} | {s["ess"] / s["m"]:.3f} | '
                 f'{s["s1"]:.3f} / {s["s2"]:.3f} | {s["v1"]:.3f} / {s["v2"]:.3f} | {sd.get("m", 0)} | '
                 + (f'{sd["v1"]:.3f} / {sd["v2"]:.3f} | {sd["n50"]} |' if sd.get('m', 0) else '- | - |'))
    T += ['', 'Largest single-chain share of the v-dependence variance at one gate (1/e lag), band max / median: '
          + ', '.join(f'{b0 / 1e3:g}-{b1 / 1e3:g} mm {np.max(L["maxshare_var"][(Zp >= b0) & (Zp < b1)]):.2f} / '
                      f'{np.median(L["maxshare_var"][(Zp >= b0) & (Zp < b1)]):.2f}' for b0, b1 in BANDS)]
    if Fr is not None:
        nb, dZ, e0 = int(Fr['nb']), float(Fr['dZ']), float(Fr['edges0'])
        zc = e0 + dZ * (np.arange(nb) + 0.5)
        T += ['', f'## Fresh CPU chains ({int(Fr["N"])} chains, seeds {Fr["seed"]}, last leg resampled M = {int(Fr["M"])} times)\n',
              'Gain = variance of the analog scores / variance with the last leg integrated (sum over chains of squared '
              'chain-bin sums, deviations from the mean). "ideal": finite-M residual removed (exact integration of the last '
              'leg); "M as run": the resampling estimator itself, residual kept. Per-seed range in brackets (4 seeds).\n',
              '| band | Sum W fresh / library (per chain), per seed | Sum W cond / orig | gain W, ideal | gain W, M as run | '
              'v-dep. lag | gain delta, ideal |', '|---|---|---|---|---|---|---|']
        Pl = np.load(LIB, allow_pickle=True)
        wl = np.bincount(np.clip(np.floor((Pl['Zg'] - float(Pl['edges0'])) / float(Pl['dZ'])).astype(int), 0, nb - 1),
                         weights=Pl['W'].astype(float), minlength=nb) / int(Pl['nchain'])
        for b0, b1 in BANDS:
            mb = (zc >= b0) & (zc < b1); j = 0 if b1 <= 1000 else (1 if b1 <= 2000 else 2)
            sw, swc = Fr['sumW'][mb].sum(), Fr['sumWc'][mb].sum()
            g = _gains(Fr, mb, j); gp = np.array([_gains(F, mb, j) for F in Fr['per']])
            rat = ' / '.join(f'{F["sumW"][mb].sum() / int(F["N"]) / max(wl[mb].sum(), 1e-300):.2f}' for F in Fr['per'])
            T.append(f'| {b0 / 1e3:g}-{b1 / 1e3:g} mm | {rat} | {swc / sw:.3f} | {g[0]:.1f} ({gp[:, 0].min():.1f}-{gp[:, 0].max():.0f}) | '
                     f'{g[1]:.1f} ({gp[:, 1].min():.1f}-{gp[:, 1].max():.0f}) | {Fr["tk"][j] * 1e6:.0f} us | '
                     f'{g[2]:.1f} ({gp[:, 2].min():.1f}-{gp[:, 2].max():.0f}) |')
        # factor decomposition of the scores
        R = {k[4:]: Fr[k] for k in Fr if k.startswith('rec_')}
        dec = lambda x: float(np.log10(np.percentile(x, 99.9) / np.percentile(x, 0.1)))     # decades spanned
        T += ['', '## Factor decomposition of the scores (fresh chains): W = p(cup) X(z1, zn, d) / (f(z1) p(pi))\n',
              'Spread of each factor in decades (0.1-99.9 percentiles; X over the scores with X > 0). X is the kappa '
              'quadrature of the beam overlap; at large d it rounds to tiny values of either sign (share of scores with '
              'X <= 0 and their share of Sum |W| listed).\n',
              '| band | scores | decades W (> 0) | decades 1/f | decades p | decades X (> 0) | X <= 0: share of scores / of Sum abs W | '
              'top 1 % of W: share of Sum W | median d all / top 1 % (um) | median z1 all / top | median zn all / top | '
              'median p/p(pi) all / top | median X / band median X, top 1 % |', '|---|---|---|---|---|---|---|---|---|---|---|---|---|']
        for b0, b1 in BANDS:
            m = (R['Zg'] >= b0) & (R['Zg'] < b1)
            if not m.any():
                continue
            w = R['W'][m]; o = np.argsort(-w); k = max(1, int(math.ceil(0.01 * len(w)))); top = o[:k]
            pos = R['X'][m] > 0
            T.append(f'| {b0 / 1e3:g}-{b1 / 1e3:g} mm | {m.sum()} | {dec(w[w > 0]):.1f} | {dec(1 / R["f"][m]):.2f} | '
                     f'{dec(R["p"][m]):.1f} | {dec(R["X"][m][pos]):.1f} | {1 - pos.mean():.3f} / '
                     f'{np.abs(w[~pos]).sum() / np.abs(w).sum():.1e} | '
                     f'{w[top].sum() / w.sum():.3f} | {np.median(R["d"][m]):.0f} / {np.median(R["d"][m][top]):.0f} | '
                     f'{np.median(R["z1"][m]):.0f} / {np.median(R["z1"][m][top]):.0f} | {np.median(R["zn"][m]):.0f} / '
                     f'{np.median(R["zn"][m][top]):.0f} | {np.median(R["p"][m]) / PPI:.1f} / {np.median(R["p"][m][top]) / PPI:.1f} | '
                     f'{np.median(R["X"][m][top]) / np.median(R["X"][m]):.1f} |')
        T += ['', '## Where Sum W^2 sits (fresh chains): scores whose last vertex is near the beam axis (d) and shallow (zn)\n',
              '| band | max W / mean W | largest score: share of Sum W^2 | share of scores: d < 100 um / zn < 300 um / both | '
              'share of Sum W^2: d < 100 um / zn < 300 um / both | share of Sum W^2 with final turn < 40 deg |',
              '|---|---|---|---|---|---|']
        for b0, b1 in BANDS:
            m = (R['Zg'] >= b0) & (R['Zg'] < b1)
            w = R['W'][m]; w2 = w ** 2; dn = R['d'][m] < 100; zs = R['zn'][m] < 300; nt = R['cup'][m] > math.cos(math.radians(40))
            T.append(f'| {b0 / 1e3:g}-{b1 / 1e3:g} mm | {w.max() / w.mean():.0f} | {w2.max() / w2.sum():.3f} | '
                     f'{dn.mean():.4f} / {zs.mean():.3f} / {(dn & zs).mean():.4f} | '
                     f'{w2[dn].sum() / w2.sum():.3f} / {w2[zs].sum() / w2.sum():.3f} / {w2[dn & zs].sum() / w2.sum():.3f} | '
                     f'{w2[nt].sum() / w2.sum():.3f} |')
    open(os.path.join(OUT, 'chain_noise.md'), 'w', encoding='utf-8').write('\n'.join(T) + '\n')
    print('\n'.join(T))
    # figure
    INK, GRID = '#191919', '#666666'; C1, C2, C3 = '#1b64be', '#f47230', '#8c8c8c'
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    xc = [0.5 * (b0 + b1) / 1e3 for b0, b1 in CBANDS]
    ax[0].semilogy(xc, pl, color=C1, lw=1.6, marker='o', ms=8, label='level, predicted from the library')
    ax[0].semilogy(xc, MEAS_LEVEL, color=C1, lw=1.2, ls='--', marker='s', ms=8, label='level, measured (two seeds)')
    xs = [0.5 * (b0 + b1) / 1e3 for b0, b1 in SBANDS]
    ax[0].semilogy(xs, ps, color=C2, lw=1.6, marker='o', ms=8, label='v-dependence, predicted (synthetic step)')
    ax[0].semilogy(xs, np.maximum(MEAS_VAR, 1e-3), color=C2, lw=1.2, ls='--', marker='s', ms=8, label='v-dependence, measured (two halves)')
    ax[0].set_title('(a) chain noise of the 2^22 library, chi2 per point', loc='left', fontsize=10, color=INK)
    ax[0].set_ylabel('chi2 per point (1 = data noise)')
    xb = [0.5 * (b0 + b1) / 1e3 for b0, b1 in BANDS]
    rows = [r for r in L['rows'] if r[2] == 'all']
    ax[1].semilogy(xb, [r[3]['m'] for r in rows], color=C3, lw=1.6, marker='o', ms=8, label='chains contributing to the band')
    ax[1].semilogy(xb, [r[3]['ess'] for r in rows], color=C1, lw=1.2, ls='--', marker='s', ms=8, label='effective sample size (tau 0)')
    ax[1].semilogy(xb, [r[3]['n50'] for r in rows], color=C1, lw=1.6, marker='o', ms=8, label='chains carrying half of Sum w^2 (tau 0)')
    ax[1].semilogy(xb, [r[4]['n50'] for r in rows], color=C2, lw=1.6, marker='o', ms=8,
                   label='chains carrying half of Sum delta^2 (v-dependence)')
    ax[1].set_ylabel('number of chains (2^22 library)'); ax[1].set_ylim(0.5, 3e9)
    ax[1].set_title('(b) heavy tails: a few chains carry the variance', loc='left', fontsize=10, color=INK)
    if Fr is not None:
        G_, Gp = [], []
        for b0, b1 in BANDS:
            mb = (zc >= b0) & (zc < b1); j = 0 if b1 <= 1000 else (1 if b1 <= 2000 else 2)
            G_.append(_gains(Fr, mb, j)); Gp.append([_gains(F, mb, j) for F in Fr['per']])
        G_ = np.array(G_); Gp = np.array(Gp)
        ax[2].semilogy(xb, G_[:, 0], color=C1, lw=1.6, marker='o', ms=8, label='tau = 0 weights, exact last leg (4 seeds pooled)')
        ax[2].semilogy(xb, G_[:, 1], color=C1, lw=1.2, ls='--', marker='s', ms=8, label=f'tau = 0 weights, M = {int(Fr["M"])} resamples')
        ax[2].semilogy(xb, G_[:, 2], color=C2, lw=1.6, marker='o', ms=8, label='v-dependence (1/e lag), exact last leg')
        for i in range(Gp.shape[1]):
            ax[2].semilogy(xb, Gp[:, i, 0], color=C3, lw=0, marker='.', ms=8, label='single seeds (tau = 0, exact)' if i == 0 else None)
        ax[2].axhline(1, color=GRID, lw=0.8)
        ax[2].set_ylabel('variance, analog / last leg integrated')
        ax[2].set_title('(c) gain from integrating the last leg (fresh chains)', loc='left', fontsize=10, color=INK)
    for x in ax:
        x.set_xlabel('gate depth Z_g (mm)'); x.grid(alpha=0.25, lw=0.6)
        for sp in ('top', 'right'):
            x.spines[sp].set_visible(False)
        x.legend(fontsize=8, frameon=False, loc='upper right' if x is ax[1] else 'best')
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'chain_noise.png'), dpi=130)
    print('wrote', os.path.join(OUT, 'chain_noise.md'), os.path.join(OUT, 'chain_noise.png'))


PPI = None
if __name__ == '__main__':
    if a.stage == 'lib':
        stage_lib()
    elif a.stage == 'fresh':
        stage_fresh()
    else:
        from run_model_c import _medium
        from model_b import p_per_sr
        PPI = float(p_per_sr(_medium('blood', 0.49, 2000.0)[0])[-1])
        stage_report()
