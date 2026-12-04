"""CPU checks of kernel_param_mu.py --ld-hybrid (option A for leg diffusion at intermediate mu_2; Claude, 4 Dec 2026).
(1) Without the option, MuGrid and kappa_at are bit for bit the committed code (git HEAD copy given by --head).
(2) Identity: with the straight static moment files in place of the leg-diffusion ones, the hybrid grid is the straight
    grid (kernel, W ratio, first-pass kappa); with --pool on as well, it is the straight grid without the matched pool
    (at gates shallower than 2 mm the hybrid is the leg-diffusion set alone, here the six straight static files).
(3) With the leg-diffusion files, the hybrid at mu_2 = 0 and 35 is the grid of the six leg-diffusion libraries alone
    (kernel, kappa, W(0) / W(35)); between, linear in mu_2 in each per-chain moment (checked on S0 at 17.5).
(4) kappa at the estimate (kappa_ld) on libraries cut to their first --nchain chains: (a) leg-diffusion libraries
    replaced by the straight ones, pool on, equals kappa_at without pool; (b) the real leg-diffusion libraries at
    mu_2 = 0 and 35 equal kappa of their own pooled moments (an independent pooling).
Usage: python test_ld_hybrid.py --head <path of kernel_param_mu.py at HEAD> [--nchain 16384]
       -> results_kernel/mus_ld/logs/test_ld_hybrid.log (via the shell)
"""
import os, sys, time, argparse, importlib.util
sys.path.insert(0, os.getcwd())
import numpy as np
from concurrent.futures import ThreadPoolExecutor
import invert_model_c as IMC
from invert_model_c import smooth_matrix
import kernel_analyse as KA, kernel_closure as KC, kernel_param as KP, kernel_mus as KMU
import kernel_param_mu as KPM

p = argparse.ArgumentParser(); p.add_argument('--head', required=True); p.add_argument('--nchain', type=int, default=16384)
a = p.parse_args()
spec = importlib.util.spec_from_file_location('kpm_head', a.head); H = importlib.util.module_from_spec(spec)
spec.loader.exec_module(H)
IMC.POOL = ThreadPoolExecutor(2)
t0 = time.time(); ok_all = True


def rep(name, ok, msg):
    global ok_all
    ok_all &= bool(ok)
    print(f'{"ok  " if ok else "FAIL"} {name}: {msg}', flush=True)


def rel(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float); m = np.isfinite(x) & np.isfinite(y)
    same_nan = bool((np.isfinite(x) == np.isfinite(y)).all())
    return (float(np.abs(x[m] - y[m]).max() / max(np.abs(y[m]).max(), 1e-300)) if m.any() else 0.0), same_nan


Sm = KC.setup()                                               # matched setup (before the switch, as main())
pool_mom = [dict(np.load(f, allow_pickle=True)) for f in KPM.POOL_MOM]
KC.use_case('static'); KA.use_case('static')
M, Zp, taus, _, _, bins = KA.load_all()
sm = smooth_matrix(Zp, 1000.0, 200.0)
G2 = [0.0, 8.75, 17.5, 26.25, 35.0]
PRE = 'results_kernel/kc_n26_static'
ST6 = [PRE] + KPM.SPOOL_GRID

# (1) default MuGrid against HEAD
g_new = KPM.MuGrid([35.0], G2, bins, Zp, sm, PRE, pool=pool_mom, spool=KPM.SPOOL_GRID)
g_old = H.MuGrid([35.0], G2, bins, Zp, sm, PRE, pool=pool_mom, spool=KPM.SPOOL_GRID)
same = all(np.array_equal(getattr(g_new, k), getattr(g_old, k)) for k in ('Kt', 'W', 'kap', 'Wref'))
rep('(1) MuGrid default = HEAD', same, f'Kt, W, kap, Wref bit for bit: {same}')

# (2) identity with the straight files as the leg-diffusion set
g_np = KPM.MuGrid([35.0], G2, bins, Zp, sm, PRE, pool=None, spool=KPM.SPOOL_GRID)
h_np = KPM.MuGrid([35.0], G2, bins, Zp, sm, PRE, pool=None, spool=KPM.SPOOL_GRID, ld=ST6)
rK, _ = rel(h_np.Kt, g_np.Kt); rk, nk = rel(h_np.kap, g_np.kap); rW, _ = rel(h_np.W / h_np.Wref, g_np.W / g_np.Wref)
rep('(2a) hybrid(ld = straight), no pool = straight grid', max(rK, rk, rW) < 1e-12 and nk,
    f'max rel. difference kernel {rK:.1e}, kappa {rk:.1e}, W / Wref {rW:.1e}')
h_p = KPM.MuGrid([35.0], G2, bins, Zp, sm, PRE, pool=pool_mom, spool=KPM.SPOOL_GRID, ld=ST6)
rK, _ = rel(h_p.Kt, g_np.Kt); rk, nk = rel(h_p.kap, g_np.kap)
rW, _ = rel(h_p.W / h_p.W[:, -1:], g_np.W / g_np.W[:, -1:])
rep('(2b) hybrid(ld = straight), pool on = straight grid without the matched pool', max(rK, rk, rW) < 1e-12 and nk,
    f'max rel. difference kernel {rK:.1e}, kappa {rk:.1e}, W(mu_2) / W(35) {rW:.1e}')
shal = Zp < KPM.POOL_BELOW
rep('(2c) W reference with pool on: the straight (pooled) power at 35/mm, as without the option',
    np.array_equal(h_p.Wref, g_new.Wref),
    f'bit for bit: {np.array_equal(h_p.Wref, g_new.Wref)}; hybrid W(35) / Wref at gates < 2 mm (6 / 11 straight '
    f'libraries, chain noise): {np.min(h_p.W[0, -1][shal] / h_p.Wref[shal]):.3f}..{np.max(h_p.W[0, -1][shal] / h_p.Wref[shal]):.3f}')

# (3) the real leg-diffusion files
have = all(os.path.exists(f'{p_}_mu35_{m}_moments.npz') for p_ in KPM.LD_GRID for m in (0, 35))
if have:
    h = KPM.MuGrid([35.0], G2, bins, Zp, sm, PRE, pool=pool_mom, spool=KPM.SPOOL_GRID, ld=KPM.LD_GRID)
    l = KPM.MuGrid([35.0], [0.0, 35.0], bins, Zp, sm, KPM.LD_GRID[0], pool=None, spool=KPM.LD_GRID[1:])
    for i, m in ((0, 0.0), (-1, 35.0)):
        rK, _ = rel(h.Kt[0, i], l.Kt[0, i]); rk, nk = rel(h.kap[0, i], l.kap[0, i])
        rep(f'(3) hybrid at mu_2 = {m:g} = leg-diffusion libraries alone', max(rK, rk) < 1e-10 and nk,
            f'max rel. difference kernel {rK:.1e}, kappa {rk:.1e}')
    rW, _ = rel(h.W[0, 0] / h.W[0, -1], l.W[0, 0] / l.W[0, -1])
    rep('(3) W(0) / W(35)', rW < 1e-10, f'max rel. difference {rW:.1e}')
    # linearity at 17.5 in S0 per chain (deep gates): hybrid - straight = mean of the two differences
    rd = lambda pre, m: KPM.per_chain(KP.pool_dicts([dict(np.load(f'{q}_mu35_{m:g}_moments.npz', allow_pickle=True)) for q in pre],
                                                    ['S0'], np.inf), ['S0'])['S0'].sum(0)
    st = {m: rd(ST6, m) for m in (0, 17.5, 35)}; ld = {m: rd(KPM.LD_GRID, m) for m in (0, 35)}
    hy = st[17.5] + 0.5 * (ld[0] - st[0]) + 0.5 * (ld[35] - st[35])
    rH, _ = rel(h.W[0, 2], sm @ hy[bins])
    rep('(3) linear in mu_2 at 17.5', rH < 1e-10, f'smoothed hybrid S0 at 17.5 against the hand formula with the six '
        f'straight files: {rH:.1e} (at gates < 2 mm both are the leg-diffusion set, so the matched pool drops out)')
else:
    rep('(3) leg-diffusion moment files', False, 'missing; rerun when kernel_mus.py has written all six')


# (4) kappa at the estimate on cut libraries
def cut(f, n):
    P = dict(np.load(f)); m = P['gid'] < n; nv = len(P['gid'])
    for k in [k for k in P if np.ndim(P[k]) == 1 and len(P[k]) == nv]:
        P[k] = P[k][m]
    P['nchain'] = n
    return P


S = KC.setup(); n = a.nchain
Pst = [cut(KPM.LIBD, n), cut(KPM.SPOOL_LIB[0], n)]
Pm = [cut(KPM.POOL_LIB[0], n), cut(KPM.POOL_LIB[1], n)]
Pld = [cut(KPM.LD_LIB[0], n), cut(KPM.LD_LIB[1], n)]
vfun = KP.truth('true')[0]
for m2 in (17.5, 0.0):
    k0 = KPM.kappa_at(Pst, S, vfun, 35.0, m2, bins, sm, None)
    kh = H.kappa_at(Pst, S, vfun, 35.0, m2, bins, sm, None)
    rep(f'(4) kappa_at default = HEAD, mu_2 = {m2:g}', np.array_equal(k0, kh, equal_nan=True), 'bit for bit')
    k1 = KPM.kappa_at(Pst, S, vfun, 35.0, m2, bins, sm, (Sm, Pm), Pst)
    r1, nn = rel(k1, k0)
    rep(f'(4a) kappa_ld(ld = straight), pool on = kappa_at without pool, mu_2 = {m2:g}', r1 < 1e-10 and nn,
        f'max rel. difference {r1:.1e} over {int(np.isfinite(k0).sum())} finite gates of {len(k0)}')
ns = argparse.Namespace(lib=KPM.LIBD, out='', chunk=300000)
for m2 in (0.0, 35.0):
    kh = KPM.kappa_at(Pst, S, vfun, 35.0, m2, bins, sm, (Sm, Pm), Pld)
    rs = [KMU.moments_mu(ns, S, [(35.0, m2)], {'est': vfun}, matrix=False, save=False, P=Pi, quiet=True)[(35.0, m2)] for Pi in Pld]
    tot = {k: sum(r[k] for r in rs) for k in ('S0', 'SQ_est', 'SR_est')}; tot.update(nchain=2 * n)
    _, mk, rk, _, _ = KA.class_moments(tot, bins, 'est', sm)
    kr = 4 * (rk - mk ** 2 / 8) / mk ** 2
    r2, nn = rel(kh, kr)
    rep(f'(4b) kappa_ld at mu_2 = {m2:g} = leg-diffusion libraries alone', r2 < 1e-10 and nn, f'max rel. difference {r2:.1e}')
print(f'{"all ok" if ok_all else "FAILURES"} in {time.time() - t0:.0f} s', flush=True)
