"""Chain-count checkpoints of WidePaths.run against the committed run (CPU; Claude, 1 Dec 2026).

run(checkpoints=()) must equal the run of git 8531427 bit for bit; with checkpoints the sampling is unchanged (H equal
bit for bit), the last checkpoint equals H, and the checkpoint at nstore chains equals Hs (the stored chains only).
Small run: blood, theta_c 20, 2^12 chains in batches of 2^10, true profile.
Usage: python test_chain_checkpoints.py
"""
import os, sys, subprocess, tempfile
sys.path.insert(0, os.getcwd())
import numpy as np
import model_c_path as new
from run_model_c import _medium
tmp = tempfile.mkdtemp()
open(os.path.join(tmp, 'model_c_path_8531427.py'), 'wb').write(subprocess.run(['git', 'show', '8531427:model_c_path.py'],
                                                                              capture_output=True, check=True).stdout)
sys.path.insert(0, tmp)
import model_c_path_8531427 as old
pdf, med = _medium('blood', 0.49, 2000.0)
taus = np.load('results_mcG12/mcC_GX_blood_zg6000_cap15.npz')['taus']
vf = lambda z: np.where((np.asarray(z) > 0) & (np.asarray(z) < 2000), 5000 * 4 * np.asarray(z) * (2000 - np.asarray(z)) / 2000 ** 2, 0.0)
kw = dict(nchain=2 ** 12, batch=2 ** 10, Lmax=6100.0, dZ=50.0, seed=2)
Wo = old.WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=2000.0, gpu=False)
Wn = new.WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=2000.0, gpu=False)
ro = Wo.run(taus, nstore=2 ** 11, **kw)
rn = Wn.run(taus, nstore=2 ** 11, **kw)
rc = Wn.run(taus, nstore=2 ** 11, checkpoints=(2 ** 10, 2 ** 11, 2 ** 12), **kw)
print('no checkpoints: H, Hs identical to git 8531427:', np.array_equal(ro['H'], rn['H']), np.array_equal(ro['Hs'], rn['Hs']),
      '; no H_cp key:', 'H_cp' not in rn, flush=True)
print('with checkpoints: H identical:', np.array_equal(ro['H'], rc['H']), '; n_cp', rc['n_cp'].tolist(), flush=True)
sc = np.abs(rc['H']).max()
print(f'last checkpoint vs H: max |diff| / max {np.abs(rc["H_cp"][-1] - rc["H"]).max() / sc:.1e}', flush=True)
print(f'checkpoint 2^11 vs Hs (first 2^11 chains): max |diff| / max {np.abs(rc["H_cp"][1] - rc["Hs"]).max() / sc:.1e}', flush=True)
print(f'max |H| {sc:.3e}; nonzero bins {int((np.abs(rc["H"]).sum(axis=(0, 1)) > 0).sum())}', flush=True)
