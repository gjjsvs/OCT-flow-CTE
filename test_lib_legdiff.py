"""CPU checks for leg-diffusion kernel libraries (Claude, 4 Dec 2026): model_c_path zdeep (LD_KEYS), the b_f table
option bf_nr, kernel_mus at (mu_ref, 0) for leg_diff libraries, and kernel_closure.load_lib with --half.
(1) defaults identical to git HEAD: model_b's b_f and dressed tables, and WidePaths.run (H, Hb, Hs, stored paths) with
    straight legs and with leg_diff + end_delay;
(2) zdeep: stored with leg_diff only; z1 at the first vertex; >= both ends of its leg elsewhere;
(3) zdeep against the run's own tag (zbelow = 1 mm, same chains): the scores whose chain has a vertex or zdeep below
    1 mm carry exactly Hbelow (all scores, tau = 0, summed over the gates and per 0.5 mm band);
(4) kernel_mus on a leg_diff static library: (35, 35) equals kernel_closure.moments (identity); (35, 0) equals an
    independent cut of the same scores (every chain with a point below 2 mm removed); targets other than these two refused;
(5) bf_nr = 40001: same chains (b_f enters only X and the decorrelation), power per band within 0.5 % of the default;
    the real-space floor of the dressed beam (z = 100 um, rho 0.5-3 mm, fine kappa grid) below 1e-8 of its peak;
(6) load_lib with --half cuts every per-vertex array (d and zdeep included).
Usage: python test_lib_legdiff.py [--nchain 16384]
"""
import os, sys, math, time, argparse, subprocess, tempfile
sys.path.insert(0, os.getcwd())
import numpy as np

p = argparse.ArgumentParser(); p.add_argument('--nchain', type=int, default=16384)
a = p.parse_args()
tmp = tempfile.mkdtemp()
for mod in ('model_c_path', 'model_b'):
    open(os.path.join(tmp, f'{mod}_head.py'), 'wb').write(subprocess.run(['git', 'show', f'HEAD:{mod}.py'],
                                                                         capture_output=True, check=True).stdout)
sys.path.insert(0, tmp)
import model_c_path_head as old
import model_b_head as oldb
import model_b, model_c_path as new
import kernel_closure as KC
import kernel_mus as KM
from run_model_c import _medium

ok_all = True


def check(name, cond):
    global ok_all
    ok_all &= bool(cond)
    print(f'  {name}: {"ok" if cond else "FAILED"}', flush=True)


t0 = time.time()
pdf, med = _medium('blood', 0.49, 3000.0)
zero = lambda z: np.zeros_like(np.asarray(z, float))
vf = lambda z: np.where((z >= 0) & (z <= 2000), 5000 * 4 * z * (2000 - z) / 2000 ** 2, 0.0)
taus = np.array([0.0, 20.0, 50.0, 100.0])
print('(1) defaults against git HEAD', flush=True)
Wo = oldb.WideEvents(med.mus, pdf, vf, thc_deg=20, zmed=3000.0); Wn = model_b.WideEvents(med.mus, pdf, vf, thc_deg=20, zmed=3000.0)
check('model_b: b_f table and dressed table identical', np.array_equal(Wo.bf, Wn.bf) and np.array_equal(Wo.D.I, Wn.D.I))
kw = dict(nchain=4096, batch=1024, Lmax=6100, dZ=50, seed=5, nstore=4096)
for ld, ed in ((False, False), (True, True)):
    ro = old.WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=3000.0, gpu=False, leg_diff=ld, end_delay=ed).run(taus, **kw)
    rn = new.WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=3000.0, gpu=False, leg_diff=ld, end_delay=ed).run(taus, **kw)
    same = all(np.array_equal(ro[k], rn[k]) for k in ('H', 'Hb', 'Hs')) and \
        all(np.array_equal(ro['paths'][k], rn['paths'][k]) for k in old.PATH_KEYS + old.EXTRA_KEYS)
    check(f'leg_diff={ld}, end_delay={ed}: H, Hb, Hs and paths identical to HEAD', same)
    check(f'leg_diff={ld}: zdeep stored {"" if ld else "not "}(only with leg_diff)', ('zdeep' in rn['paths']) == ld)

print(f'(2), (3) zdeep, leg_diff + end_delay, {a.nchain} chains, static medium to 3 mm ({time.time() - t0:.0f} s)', flush=True)
ZB = 1000.0
C = new.WidePaths(med.mus, pdf, zero, thc_deg=20, zmed=3000.0, gpu=False, leg_diff=True, end_delay=True)
r = C.run(taus, nchain=a.nchain, batch=4096, Lmax=6100, dZ=50, seed=7, nstore=a.nchain, zbelow=ZB)
P = r['paths']; gid, z, zd, W, Zg = P['gid'], P['z'].astype(float), P['zdeep'].astype(float), P['W'], P['Zg']
first = np.r_[True, gid[1:] != gid[:-1]]; prev = np.maximum(np.arange(len(z)) - 1, 0)
check('zdeep = z1 at the first vertex', np.array_equal(P['zdeep'][first], P['z'][first]))
check('zdeep >= both ends of the leg elsewhere', bool(np.all(zd[~first] >= np.maximum(z, z[prev])[~first] - 1e-3)))
ch = np.cumsum(first) - 1
deep = np.maximum(z, zd)
runmax = np.maximum.accumulate(deep + ch * 1e5) - ch * 1e5                 # running maximum within each chain
sc = W != 0
nb, edges0, dZ = int(r['nb']), float(r['edges0']), float(r['dZ'])
Zc = edges0 + dZ * (np.arange(nb) + 0.5)
bi = np.clip(np.floor((Zg[sc].astype(float) - edges0) / dZ).astype(int), 0, nb - 1)
norm = a.nchain * dZ
hb_paths = np.bincount(bi, weights=W[sc] * (runmax[sc] > ZB), minlength=nb) / norm
hb_run = r['Hbelow'][:, 0].sum(0)
check(f'tagged weight from zdeep = Hbelow of the run, all gates (rel. diff '
      f'{abs(hb_paths.sum() / hb_run.sum() - 1):.1e}; {int((runmax[sc] > ZB).sum())} of {int(sc.sum())} scores tagged)',
      abs(hb_paths.sum() / hb_run.sum() - 1) < 1e-12)
band = lambda h: np.array([h[(Zc > lo) & (Zc <= lo + 500)].sum() for lo in range(0, 3000, 500)])
e = np.abs(band(hb_paths) - band(hb_run)) / np.maximum(np.abs(band(hb_run)), 1e-300)
check(f'per 0.5 mm band (float32 Z_g of the library may move a score across a bin edge): max rel. diff {e.max():.1e}',
      e.max() < 1e-3)

print(f'(4) kernel_mus on the leg_diff library ({time.time() - t0:.0f} s)', flush=True)
fl = os.path.join(tmp, 'lib_ld.npz')
np.savez(fl, gid=gid.astype(np.int32), n=P['n'].astype(np.int16), z=P['z'], ell=P['ell'], sxo=P['sxo'], W=W, Zg=Zg,
         d=P['d'], zdeep=P['zdeep'], nchain=P['nchain'], edges0=edges0, dZ=dZ, nb=nb, mus=med.mus * 1e-3, zmed=3000.0,
         Lmax=6100.0, seed=7, leg_diff=True, end_delay=True, bf_nr=C.bf_nr)
KC.use_case('static'); S = KC.setup()
ns = lambda lib, out, half=-1: argparse.Namespace(lib=lib, out=out, half=half, chunk=300000)
KC.moments(ns(fl, os.path.join(tmp, 'kc')), S)
KM.moments_mu(ns(fl, os.path.join(tmp, 'km')), S, [(35.0, 35.0), (35.0, 0.0)], ['true', 'true_spl', 'mcfit'], quiet=True)
A = np.load(os.path.join(tmp, 'kc_moments.npz')); B = np.load(os.path.join(tmp, 'km_mu35_35_moments.npz'))
e = max(np.abs(B[k] - A[k]).max() / np.abs(A[k]).max() for k in ('S0', 'SM', 'SQ_true', 'SR_true', 'SQ2_mcfit'))
check(f'(35, 35) = kernel_closure.moments (max rel. diff {e:.1e})', e < 1e-10)
M0 = np.load(os.path.join(tmp, 'km_mu35_0_moments.npz'))
pos = W > 0                                          # the moments use the positive scores (as prune_paths)
bi2 = np.clip(np.floor((Zg[pos].astype(float) - edges0) / dZ).astype(int), 0, nb - 1)
keep = runmax[pos] < KM.DCH
s0_cut = np.bincount(bi2, weights=W[pos] * keep, minlength=nb)
s0_km = M0['S0'].sum(0)
e = np.abs(s0_km - s0_cut).max() / np.abs(s0_cut).max()
check(f'(35, 0): S0 = the same scores cut at 2 mm by zdeep (max rel. diff {e:.1e}; '
      f'{int((~keep).sum())} of {int(pos.sum())} scores cut)', e < 1e-12)
lost = 1 - s0_km[Zc > 2000].sum() / A['S0'].sum(0)[Zc > 2000].sum()
print(f'      share of the power below 2 mm in Z_g 2-3 mm (cut / all): {lost:.3f}')
for t in ((30.0, 30.0), (35.0, 17.5)):
    try:
        KM.moments_mu(ns(fl, os.path.join(tmp, 'kx')), S, [t], ['true'], save=False, quiet=True)
        check(f'target {t} refused', False)
    except AssertionError as ex:
        check(f'target {t} refused ({str(ex)[:60]}...)', True)

print(f'(5) bf_nr = 40001 ({time.time() - t0:.0f} s)', flush=True)
kw = dict(nchain=8192, batch=4096, Lmax=6100, dZ=50, seed=9)
r0 = new.WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=3000.0, gpu=False, leg_diff=True, end_delay=True).run(taus, **kw)
C1 = new.WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=3000.0, gpu=False, leg_diff=True, end_delay=True, bf_nr=40001)
r1 = C1.run(taus, **kw)
check('bf_nr = 40001: WidePaths.bf_nr and table step', C1.bf_nr == 40001 and abs(C1.drho - 0.005) < 1e-12)
check('same chains (mean order identical)', r0['mean_order'] == r1['mean_order'] or
      abs(r0['mean_order'] / r1['mean_order'] - 1) < 1e-3)
g0, g1 = band(r0['H'][:, 0].sum(0)), band(r1['H'][:, 0].sum(0))
e = np.abs(g1 / g0 - 1)
check('power per 0.5 mm band within 0.5 % of the default: ' + ' '.join(f'{x:+.4f}' for x in g1 / g0 - 1), e.max() < 5e-3)
# real-space floor of the dressed beam: transformed on a 4x finer kappa grid (the 900-point production grid itself
# aliases J0(kappa rho) at rho > 0.5 mm near the surface, results_modelC/x_floor)
from scipy.special import j0
rr = np.linspace(500, 3000, 251)
fl_ = {}
for lab, WE_ in (('default', model_b.WideEvents(med.mus, pdf, zero, thc_deg=20, zmed=1000.0)), ('40001', C1.WE)):
    Df = model_b.Dressed(med.mus, WE_.rho, WE_.bf, 1000.0, dz=5.0, w0=30.0, nk=3600)
    kk = Df.kap; wk = np.gradient(kk) * kk / (2 * math.pi); iz = int(round(100 / Df.dz))
    Ir = (Df.I[iz][None, :] * j0(kk[None, :] * rr[:, None]) * wk[None, :]).sum(1) / (Df.I[iz] * wk).sum()
    fl_[lab] = np.abs(Ir).max()
check(f'dressed beam at z = 100 um, rho 0.5-3 mm: max |I| / I(0) = {fl_["40001"]:.1e} with bf_nr 40001, '
      f'{fl_["default"]:.1e} with the default (< 1e-8 and 30x lower)', fl_['40001'] < 1e-8 and fl_['default'] > 30 * fl_['40001'])

print('(6) load_lib --half', flush=True)
H0 = KC.load_lib(ns(fl, '', 0)); nv = len(H0['gid'])
check('every per-vertex array cut (d, zdeep included)',
      all(len(H0[k]) == nv for k in ('n', 'z', 'ell', 'sxo', 'W', 'Zg', 'd', 'zdeep')) and np.all(H0['gid'] % 2 == 0))
print('all ok' if ok_all else 'SOME CHECKS FAILED', f'({time.time() - t0:.0f} s)')
