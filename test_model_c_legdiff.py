"""Checks of the narrow-angle transport options of model_c_path (leg_diff, end_delay), CPU (Claude, 1 Dec 2026).
(1) options off: bit for bit equal to the code before the options (git d1e0e86); options on: finite, and the library
    evaluation reproduces the run. (2) transport rate of free chains (decay of <s_z> with arc length) against
    mu_s (1 - g) with leg diffusion and mu_s (1 - g) - D_th / 2 without, theta_c 20 and 30. (3) single legs: mean
    2 (1 - cos), axial shortening, lateral spread. (4) delay sampler: mean and sd.
Usage: python test_model_c_legdiff.py [--skip1]
"""
import sys, os, math, time, subprocess, tempfile
sys.path.insert(0, os.getcwd())
import numpy as np
import model_c_path as new
from run_model_c import _medium
from phasefn import _TH, _trapz
tmp = tempfile.mkdtemp()
open(os.path.join(tmp, 'model_c_path_head.py'), 'wb').write(subprocess.run(['git', 'show', 'd1e0e86:model_c_path.py'],
                                                                           capture_output=True, check=True).stdout)
sys.path.insert(0, tmp)
import model_c_path_head as old
pdf, med = _medium('blood', 0.49, 2000.0)
vf = lambda z: np.where((z >= 0) & (z <= 2000), 5000 * 4 * z * (2000 - z) / 2000 ** 2, 0.0)
taus = np.array([0.0, 20.0, 50.0, 100.0])
# (1) options off: identical to HEAD
t0 = time.time()
if '--skip1' not in sys.argv:
    A = old.WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=2000.0, gpu=False)
    B = new.WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=2000.0, gpu=False)
    ra = A.run(taus, nchain=4096, batch=1024, Lmax=4100, dZ=50, seed=5, nstore=2048)
    rb = B.run(taus, nchain=4096, batch=1024, Lmax=4100, dZ=50, seed=5, nstore=2048)
    same = all(np.array_equal(ra[k], rb[k]) for k in ('H', 'Hb', 'Hs')) and \
           all(np.array_equal(ra['paths'][k], rb['paths'][k]) for k in old.PATH_KEYS)
    print(f'(1) options off identical to HEAD: {same}  (H max {np.abs(ra["H"]).max():.3e}, {time.time() - t0:.0f} s)')
    # options on: runs, finite, library evaluation reproduces the run (the lumped Doppler keeps the library form)
    for ld, ed in ((True, False), (True, True)):
        Cn = new.WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=2000.0, gpu=False, leg_diff=ld, end_delay=ed)
        r = Cn.run(taus, nchain=4096, batch=1024, Lmax=4100, dZ=50, seed=5, nstore=4096)
        E = Cn.eval_paths(r['paths'], vf, taus, r['edges0'], r['dZ'], r['nb'])
        PE = new.PathEval(Cn, r['paths'], taus, r['edges0'], r['dZ'], r['nb'])(vf)
        sc = np.abs(r['Hs']).max()
        print(f'    leg_diff={ld} end_delay={ed}: finite {np.isfinite(r["H"]).all()}, H max {np.abs(r["H"]).max():.3e}, '
              f'mean order {r["mean_order"]:.2f}; library vs run max err {np.abs(E - r["Hs"]).max() / sc:.1e} '
              f'(PathEval {np.abs(PE - r["Hs"]).max() / sc:.1e})')
# (2) transport rate, weighted fit of E[s_z | L] = c0 exp(-mu L) on L < 1.5 mm
w = pdf * np.sin(_TH); tot = _trapz(w, _TH); mutr = med.mus * 1e-3 * _trapz(w * (1 - np.cos(_TH)), _TH) / tot
for thc in (20, 30):
    for ld in (False, True):
        C = new.WidePaths(med.mus, pdf, vf, thc_deg=thc, zmed=2000.0, gpu=False, leg_diff=ld)
        rng = np.random.default_rng(11); n = 1000000
        s = C._sample_dir(np.tile([0.0, 0.0, 1.0], (n, 1)), rng); c0 = s[:, 2].mean()
        x = np.zeros(n); y = np.zeros(n); z = np.zeros(n); L = np.zeros(n)
        Ls, sz = [], []
        for it in range(12):
            ell = -np.log1p(-rng.random(n)) / C.muw
            se, x, y, z, _ = C._leg(s, x, y, z, ell, rng); L = L + ell
            Ls.append(L.copy()); sz.append(se[:, 2].copy()); s = C._sample_dir(se, rng)
        Ls = np.concatenate(Ls); sz = np.concatenate(sz)
        # least squares for E[s_z | L] = c0 exp(-mu L) on L < 1500 um (weights: bin counts / variance)
        edges = np.arange(0, 1501, 100.0); X, Y, Wt = [], [], []
        for a0, a1 in zip(edges[:-1], edges[1:]):
            m = (Ls >= a0) & (Ls < a1)
            mu_ = sz[m].mean(); se_ = sz[m].std() / math.sqrt(m.sum())
            X.append(Ls[m].mean()); Y.append(math.log(mu_ / c0)); Wt.append((mu_ / se_) ** 2)
        X, Y, Wt = map(np.array, (X, Y, Wt))
        A = np.vstack([np.ones_like(X), X]).T * np.sqrt(Wt)[:, None]
        coef, *_ = np.linalg.lstsq(A, Y * np.sqrt(Wt), rcond=None)
        pred = mutr - (0 if ld else C.Dth / 2)
        print(f'theta_c {thc} leg_diff={ld}: rate {-coef[1] * 1e3:.4f}/mm (intercept {coef[0]:+.4f}), expected {pred * 1e3:.4f}/mm')
# (3) single leg from vertical: mean axial shortening vs D_th l^2 / 4, mean square angle vs D_th l
C = new.WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=2000.0, gpu=False, leg_diff=True)
rng = np.random.default_rng(3); n = 400000
for l in (100.0, 300.0, 1000.0):
    s0 = np.tile([0.0, 0.0, 1.0], (n, 1)); ell = np.full(n, l)
    se, x, y, z, _ = C._leg(s0, np.zeros(n), np.zeros(n), np.zeros(n), ell, rng)
    th2 = np.mean(2 * (1 - se[:, 2]))
    print(f'(3) l = {l:.0f} um: <2(1-cos)> {th2:.4f} (D l = {C.Dth * l:.4f}, exp(-D l/2) form {2*(1-math.exp(-C.Dth*l/2)):.4f}); '
          f'shortening {l - z.mean():.2f} um (D l^2/4 = {C.Dth * l * l / 4:.2f}); lateral rms {math.sqrt(np.mean(x*x+y*y)):.2f} um '
          f'(sqrt(D l^3/3) = {math.sqrt(C.Dth * l ** 3 / 3):.2f})')
# (4) delay sampler: mean and variance against D z^2/4, D^2 z^4/24
z = np.full(400000, 800.0); d = C._delay(z, rng)
print(f'(4) delay at 800 um: mean {d.mean():.2f} (expected {C.Dth*800**2/4:.2f}), sd {d.std():.2f} '
      f'(expected {C.Dth*800**2/math.sqrt(24):.2f})')
