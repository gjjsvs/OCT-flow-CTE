"""Formal 1-sigma uncertainty of a finished invert_model_c.py fit, recomputed on the CPU (Claude, 30 Nov 2026).

Rebuilds the model (library evaluated with NumPy, so the GPU stays free), fixes the saved n = 1 correction (Delta) and
wide offset (Woff), computes the finite-difference Jacobian at the saved estimate and writes sigma_v into a copy of
the result file (<name>_sigma.npz). Usage: python sigma_invert_c.py <invc npz> [--threads 8]
"""
import os, sys, argparse
import numpy as np
import invert_model_c as IMC
from invert_model_c import ModelC, Fit, load_data

p = argparse.ArgumentParser()
p.add_argument('res')
p.add_argument('--threads', type=int, default=8)
a = p.parse_args()
from concurrent.futures import ThreadPoolExecutor
IMC.POOL = ThreadPoolExecutor(a.threads)
R = dict(np.load(a.res, allow_pickle=True))
data, zfit, model = str(R['data']), float(R['zfit']), str(R['model'])
Zp, taus, gd, sig, meta = load_data(data, zfit, 50.0)
D = float(R['D'])
lib = str(R['lib']) if model == 'C' else None
zmod = float(np.load(lib)['zmed']) if lib and 'zmed' in np.load(lib) else max(zfit, D)   # deep-gate fits: medium shallower than the gates
M = ModelC(str(R['medium']), model, Zp, taus, D, zmod, thc=float(R['thc']), lib=lib, gpu=False)
F = Fit(M, gd, sig)
if model == 'C':
    M.Delta = R['Delta']; M.Woff = R['Woff']
    if float(R.get('smooth_wide', 0.0)) > 0:
        M.S = IMC.smooth_matrix(Zp, float(R['smooth_from']), float(R['smooth_wide']))
c = np.linalg.lstsq(F.Bl, R['v_est'], rcond=None)[0]
gm, _ = F.g(c); r = F.resid_from_g(gm, c); base = dict(g1=M.last_g1.copy())
print(f'chi2 at the saved estimate {r @ r:.1f} (saved {float(R["chi2"]):.1f})', flush=True)
cols = []
for i in range(len(c)):
    cp = c.copy(); cp[i] += F.h
    gmi, _ = F.g(cp, base=base, col=i); cols.append(F.resid_from_g(gmi, cp))
    print(f'  column {i + 1}/{len(c)}', flush=True)
F.J = (np.array(cols).T - r[:, None]) / F.h
n = gd[:, 1:].size
sv = F.sigma_v(c, (r @ r) / n)
R['sigma_v'] = sv; R['J'] = F.J; R['resid'] = r; R['Bl'] = F.Bl; R['Rpen'] = F.R
out = a.res[:-4] + '_sigma.npz'
np.savez(out, **R)
zl = M.zl
print('sigma_v (% of vmax, scaled by sqrt(chi2/n)) median per band 0-0.5/0.5-1/1-1.5/1.5-2 mm: ' + ', '.join(
    f'{np.median(100 * sv[(zl >= lo) & (zl < lo + 500) & (zl <= zfit)] / meta["vmax"]):.1f}' for lo in (0, 500, 1000, 1500)
    if ((zl >= lo) & (zl <= zfit)).any()) + f' -> {out}', flush=True)
