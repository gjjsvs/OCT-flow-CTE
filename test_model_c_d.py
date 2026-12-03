"""CPU check (3 Dec 2026): the path library now also stores d, the lateral distance of each vertex from the chain's
first vertex (model_c_path.EXTRA_KEYS), for reweighting the library to other scattering coefficients. The sampling
must not change: the committed model_c_path.py (--old) and the new one give bit-identical H and paths. Sanity of d:
0 at the first vertex, and not larger than the chain's total leg length. (Its use in X(z1, zn, d) is checked by the
reweighting at the reference mu_s, which must return the stored W: kernel_mus.py.)
Usage: python test_model_c_d.py --old <HEAD version of model_c_path.py>
"""
import os, sys, argparse, importlib.util
sys.path.insert(0, os.getcwd())
import numpy as np
from run_model_c import _medium
import model_c_path as NEW

p = argparse.ArgumentParser(); p.add_argument('--old', required=True); a = p.parse_args()
spec = importlib.util.spec_from_file_location('model_c_path_old', a.old); OLD = importlib.util.module_from_spec(spec)
spec.loader.exec_module(OLD)
pdf, med = _medium('blood', 0.49, 3000.0)
taus = np.concatenate([[0], np.logspace(np.log10(2e-6), np.log10(2e-2), 26)])
v = lambda z: np.where((np.asarray(z) > 0) & (np.asarray(z) < 2000), 5000 * (1 - (2 * np.asarray(z) / 2000 - 1) ** 2), 0.0)
res = []
for M in (NEW, OLD):
    C = M.WidePaths(med.mus, pdf, v, thc_deg=20.0, zmed=3000.0, gpu=False)
    res.append(C.run(taus, nchain=2048, batch=1024, Lmax=6100.0, dZ=50.0, seed=2, nstore=2048))
rn, ro = res
ok = np.array_equal(rn['H'], ro['H']) and all(np.array_equal(rn['paths'][k], ro['paths'][k]) for k in OLD.PATH_KEYS)
print(f'{"PASS" if ok else "FAIL"} H and paths bit-identical to the committed code; vertices {len(rn["paths"]["z"])}')
P = rn['paths']; d = P['d']
first = np.r_[True, P['gid'][1:] != P['gid'][:-1]]
ok2 = np.all(d[first] == 0) and np.all(d >= 0) and float(d[~first].max()) > 0
print(f'{"PASS" if ok2 else "FAIL"} d = 0 at the first vertex, >= 0 elsewhere; max {float(d.max()):.0f} um, median at '
      f'scores {float(np.median(d[P["W"] > 0])):.0f} um')
ch = np.cumsum(first) - 1; Lsum = np.bincount(ch, weights=P['ell'].astype(float))
ok3 = np.all(d <= Lsum[ch] + 1e-3)
print(f'{"PASS" if ok3 else "FAIL"} d <= total leg length of the chain')
# every score's weight from the stored quantities: W = p(cup) X(z1, zn, d) / (f(z1) p(pi)), cup = -s_z of the last leg
C = NEW.WidePaths(med.mus, pdf, v, thc_deg=20.0, zmed=3000.0, gpu=False)
sc = np.nonzero(P['W'] > 0)[0]
z = P['z'].astype(float); ell = P['ell'].astype(float); z1 = z[np.nonzero(first)[0][ch]]
lam, zs, mix = C.muw, C.zmed, 0.5
f = mix / zs + (1 - mix) * lam * np.exp(-lam * z1[sc]) / (1 - np.exp(-lam * zs))
cup = -(z[sc] - z[sc - 1]) / ell[sc]
Wr = C._p(cup) * C._X(z1[sc], z[sc], d[sc].astype(float)) / (f * C.ppi)
Ws = P['W'][sc].astype(float); e = np.abs(Wr / Ws - 1); ew = float(np.abs(Wr - Ws).sum() / Ws.sum())
ok4 = ew < 1e-5
print(f'{"PASS" if ok4 else "FAIL"} W recomputed from z1, zn, d and the last leg over {len(sc)} scores: weighted '
      f'sum |dW| / sum W {ew:.1e}; |ratio - 1| median {np.median(e):.1e}, 99th percentile {np.percentile(e, 99):.1e}, '
      f'max {e.max():.1e} (at a score of weight {Ws[np.argmax(e)] / np.median(Ws):.1e} x the median: float32 storage of '
      f'z, ell, d and the far tail of X)')
print('ALL PASS' if ok and ok2 and ok3 and ok4 else 'SOME CHECKS FAILED')
