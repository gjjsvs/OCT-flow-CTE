"""Chunked library evaluation against the unchunked one (CPU; Claude, 1 Dec 2026).

PathEval(chunk=None) must equal the PathEval of git 7d9e9e5 bit for bit; PathEval with chunks and
WidePaths.eval_paths_chunked must agree with it to rounding; chain_cuts must cut at chain starts only, also when a
chain is longer than the chunk. Uses the first 400 000 chains of the 3 mm blood library (about 2.2 M vertices).
Usage: python test_patheval_chunk.py
"""
import os, sys, subprocess, tempfile
sys.path.insert(0, os.getcwd())
import numpy as np
import model_c_path as new
from run_model_c import _medium
tmp = tempfile.mkdtemp()
open(os.path.join(tmp, 'model_c_path_7d9e9e5.py'), 'wb').write(subprocess.run(['git', 'show', '7d9e9e5:model_c_path.py'],
                                                                              capture_output=True, check=True).stdout)
sys.path.insert(0, tmp)
import model_c_path_7d9e9e5 as old
pdf, med = _medium('blood', 0.49, 2000.0)
P = dict(np.load('results_modelC/deep_blood/paths/paths_blood_th20_n26.npz'))
m = P['gid'] < 400000
Q = {k: P[k][m] for k in old.PATH_KEYS}; Q['nchain'] = 400000
taus = np.load('results_mcG12/mcC_GX_blood_zg6000_cap15.npz')['taus']
vf = lambda z: np.where((np.asarray(z) > 0) & (np.asarray(z) < 2000), 5000 * 4 * np.asarray(z) * (2000 - np.asarray(z)) / 2000 ** 2, 0.0)
zero = lambda z: np.zeros_like(np.asarray(z, float))
Wo = old.WidePaths(med.mus, pdf, zero, thc_deg=20, zmed=2000.0, gpu=False)
Wn = new.WidePaths(med.mus, pdf, zero, thc_deg=20, zmed=2000.0, gpu=False)
args = (taus, float(P['edges0']), float(P['dZ']), int(P['nb']))
print(f'subset: {m.sum()} vertices, {len(np.unique(Q["gid"]))} chains with vertices', flush=True)
Ho = Wo.evaluator(Q, *args)(vf); sc = np.abs(Ho).max()
print(f'PathEval chunk None identical to git 7d9e9e5: {np.array_equal(Ho, Wn.evaluator(Q, *args)(vf))}', flush=True)
for ch in (500000, 100000):
    PE = Wn.evaluator(Q, *args, chunk=ch)
    print(f'PathEval chunk {ch}: {len(PE.blocks)} blocks, max |diff| / max {np.abs(PE(vf) - Ho).max() / sc:.1e}; '
          f'eval_paths_chunked {np.abs(Wn.eval_paths_chunked(Q, vf, *args, chunk=ch) - Ho).max() / sc:.1e}', flush=True)
small = {k: Q[k][Q['gid'] < 300] for k in old.PATH_KEYS}; small['nchain'] = 300
Hs = Wo.evaluator(small, *args)(vf)
for ch in (3, 12):
    c = new.chain_cuts(small['gid'], ch)
    ok = all(small['gid'][k] != small['gid'][k - 1] for k in c[1:-1]) and c[0] == 0 and c[-1] == len(small['gid'])
    d = np.abs(Wn.evaluator(small, *args, chunk=ch)(vf) - Hs).max() / np.abs(Hs).max()
    print(f'small subset, chunk {ch} (longest chain {np.bincount(small["gid"]).max()}): {len(c) - 1} blocks, cuts at chain '
          f'starts and complete: {ok}; max |diff| / max {d:.1e}', flush=True)
