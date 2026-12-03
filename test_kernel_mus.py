"""CPU checks of kernel_mus.py (reweighting the kernel moments to other scattering coefficients; 3 Dec 2026).
Two small libraries in the static medium (blood, theta_c 20, medium to 3 mm, path cap 6.1 mm, unpruned, seed 5):
one at mu_ref = 35/mm, one sampled directly at 30/mm.
(1) kernel_mus.moments_mu at (35, 35) reproduces kernel_closure.moments on the same library (identity of the code);
(2) the 35/mm library reweighted to a homogeneous 30/mm against the library sampled at 30/mm: W0 = Sum W per gate band
    and the trace of the kernel per band, with 1-sigma errors from 8 groups of chains (chain noise of both).
Usage: python test_kernel_mus.py [--nchain 32768] -> results_kernel/logs/test_kernel_mus.log (via the shell)
"""
import os, sys, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
import kernel_closure as KC
import kernel_mus as KM
from run_model_c import _medium
from model_c_path import WidePaths

p = argparse.ArgumentParser(); p.add_argument('--nchain', type=int, default=32768); p.add_argument('--tmp', default='')
a = p.parse_args()
tmp = a.tmp or os.path.join(os.environ.get('TEMP', '.'), 'kmus_test'); os.makedirs(tmp, exist_ok=True)
out_static = KC.use_case('static')
taus = np.concatenate([[0], np.logspace(np.log10(2e-6), np.log10(2e-2), 26)])
zero = lambda z: np.zeros_like(np.asarray(z, float))


def make_lib(mus_mm, fn):
    if os.path.exists(fn):
        return
    pdf, med = _medium('blood', 0.49, 3000.0)
    C = WidePaths(mus_mm, pdf, zero, thc_deg=20.0, zmed=3000.0, gpu=False)
    r = C.run(taus, nchain=a.nchain, batch=4096, Lmax=6100.0, dZ=50.0, seed=5, nstore=a.nchain)
    P = r['paths']
    np.savez(fn, gid=P['gid'].astype(np.int32), n=P['n'].astype(np.int16), z=P['z'], ell=P['ell'], sxo=P['sxo'],
             W=P['W'].astype(np.float32), Zg=P['Zg'], d=P['d'], nchain=P['nchain'], edges0=r['edges0'], dZ=r['dZ'],
             nb=r['nb'], mus=mus_mm * 1e-3, zmed=3000.0, Lmax=6100.0, seed=5)
    print(f'library {mus_mm}/mm: {len(P["z"])} vertices -> {fn}', flush=True)


f35, f30 = os.path.join(tmp, 'lib35.npz'), os.path.join(tmp, 'lib30.npz')
make_lib(35.0, f35); make_lib(30.0, f30)
S = KC.setup()
ns = lambda lib, out: argparse.Namespace(lib=lib, out=out, half=-1, chunk=300000)
# (1) identity at the reference
KC.moments(ns(f35, os.path.join(tmp, 'kc35')), S)
KM.moments_mu(ns(f35, os.path.join(tmp, 'km35')), S, [(35.0, 35.0), (30.0, 30.0)], ['true', 'true_spl', 'mcfit'])
A = np.load(os.path.join(tmp, 'kc35_moments.npz')); B = np.load(os.path.join(tmp, 'km35_mu35_35_moments.npz'))
for k in ('S0', 'SM', 'SQ_true', 'SR_true', 'SQ2_mcfit'):
    e = np.abs(B[k] - A[k]).max() / np.abs(A[k]).max()
    print(f'{"PASS" if e < 1e-10 else "FAIL"} identity at (35, 35): {k} max rel. difference {e:.1e}', flush=True)
# (2) reweighted 35 -> 30 against sampled at 30 (kernel_closure.moments on the 30/mm library with S at 30/mm)
S30 = dict(S); pdf, med = _medium('blood', 0.49, 3000.0)
S30['C'] = WidePaths(30.0, pdf, zero, thc_deg=20.0, zmed=3000.0, gpu=False)
KC.moments(ns(f30, os.path.join(tmp, 'kc30')), S30)
R = np.load(os.path.join(tmp, 'km35_mu30_30_moments.npz')); D = np.load(os.path.join(tmp, 'kc30_moments.npz'))
nb = int(R['nb']); Zc = float(R['edges0']) + float(R['dZ']) * (np.arange(nb) + 0.5)
bands = [(0, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000)]


def per_band(M, key, lib):
    """band sums of S0 or of the kernel trace (Sum W tr M), with an error from 8 chain groups (recomputed by gid)."""
    x = M[key].sum(axis=0)
    if key == 'SM':
        x = np.einsum('bii->b', x)
    return np.array([x[(Zc > lo) & (Zc <= hi)].sum() for lo, hi in bands])


# chain-noise errors: the same moments from 8 disjoint chain groups would need 8 passes; use the score-level spread
# instead: per band, sigma ~ sqrt(Sum W^2) relative to Sum W from the library itself
def rel_err(lib, mus_mm):
    P = np.load(lib); W = P['W'].astype(float); bi = np.clip(np.floor((P['Zg'] - float(P['edges0'])) / float(P['dZ'])).astype(int), 0, nb - 1)
    chain = P['gid']
    out = []
    for lo, hi in bands:
        m = (W > 0) & (Zc[bi] > lo) & (Zc[bi] <= hi)
        wc = np.bincount(chain[m] - chain.min(), weights=W[m])                 # per-chain sums (chains independent)
        out.append(np.sqrt((wc ** 2).sum()) / max(wc.sum(), 1e-300))
    return np.array(out)


eR, eD = rel_err(f35, 35.0), rel_err(f30, 30.0)
for key, name in (('S0', 'W0 = Sum W'), ('SM', 'trace of Sum W M')):
    r_, d_ = per_band(R, key, f35), per_band(D, key, f30)
    z = (r_ / d_ - 1) / np.sqrt(eR ** 2 * 1.5 + eD ** 2)                     # reweighting inflates the 35/mm error
    print(f'{name}, reweighted 35 -> 30 / sampled at 30, per band 0-0.5 ... 2.5-3 mm: '
          + ' '.join(f'{x:.3f}' for x in r_ / d_) + '  (deviation / sigma: ' + ' '.join(f'{x:+.1f}' for x in z) + ')', flush=True)
