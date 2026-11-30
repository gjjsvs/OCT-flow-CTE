"""Do the gates below the channel see the far-wall velocity? (Claude, 30 Nov 2026)

Jacobian columns of the model-C residuals (g / sigma, as in invert_model_c.py) for selected spline coefficients, at
the true profile, with the frozen-path library (orders n >= 2) and the EHF with the forward kernel b_<theta_c (n = 1).
No fit is needed: the n = 1 correction Delta and the wide offset Woff are additive and fixed during a fit, so they
drop out of the derivative except through the normalisation G(0); they are set to zero here (the column norms are an
estimate to about the size of Woff / G(0), 10 % at 1 mm). Prints the column norm per gate band (0.5 mm bands to zfit),
so the sensitivity of gates beyond the channel bottom can be compared with that of gates inside it.
Usage: python jac_farwall.py --data <mc npz> --lib <paths npz> --zfit 3000 [--coefs 4 8 9 10 11] [--h 250]
"""
import argparse, time
import numpy as np
import invert_model_c as IMC
from invert_model_c import ModelC, Fit, load_data
from invert_global import vprof

p = argparse.ArgumentParser()
p.add_argument('--data', required=True)
p.add_argument('--lib', required=True)
p.add_argument('--medium', default='blood')
p.add_argument('--thc', type=float, default=20.0)
p.add_argument('--zfit', type=float, default=3000.0)
p.add_argument('--coefs', type=int, nargs='+', default=[4, 8, 9, 10, 11])
p.add_argument('--h', type=float, default=250.0)
p.add_argument('--threads', type=int, default=6)
p.add_argument('--out', default=None)
a = p.parse_args()
from concurrent.futures import ThreadPoolExecutor
IMC.POOL = ThreadPoolExecutor(a.threads)
t0 = time.time()
Zp, taus, gd, sig, meta = load_data(a.data, a.zfit, 50.0)
D = meta['Dch']
P = np.load(a.lib)
zmod = float(P['zmed']) if 'zmed' in P else max(a.zfit, D)
M = ModelC(a.medium, 'C', Zp, taus, D, zmod, thc=a.thc, lib=a.lib, gpu=False)
F = Fit(M, gd, sig)
M.Delta = np.zeros((len(Zp), len(taus))); M.Woff = np.zeros((len(Zp), len(taus)))
vt = vprof(M.zl, D, meta['vmax'], meta['skew'])
c = np.linalg.lstsq(F.Bl, vt, rcond=None)[0]
gm, _ = F.g(c); r = F.resid_from_g(gm, c); base = dict(g1=M.last_g1.copy())
nt = len(taus) - 1
LO = np.arange(0, Zp.max(), 500)
blab = '/'.join(f'{lo / 1000:g}-{(lo + 500) / 1000:g}' for lo in LO) + ' mm'
print(f'{a.data}, library {a.lib} (medium to {zmod:g} um), gates to {Zp.max():g} um ({len(Zp)} planes), '
      f'channel {D:g} um; chi2/n at the true profile with Delta = Woff = 0: {(r @ r) / gd[:, 1:].size:.2f}; '
      f'{time.time() - t0:.0f} s', flush=True)
out = {}
for k in a.coefs:
    cp = c.copy(); cp[k] += a.h
    gmi, _ = F.g(cp, base=base, col=k)
    col = (F.resid_from_g(gmi, cp) - r) / a.h
    J = col[:len(Zp) * nt].reshape(len(Zp), nt)
    band = [float(np.sqrt(np.sum(J[(Zp > lo) & (Zp <= lo + 500)] ** 2))) for lo in LO]
    out[k] = J
    print(f'  coef {k} (support from {F.lo[k]:.0f} um): |J| per band {blab}: ' + ' '.join(f'{x:.2e}' for x in band)
          + f'; total {np.sqrt(np.sum(J ** 2)):.2e}; {time.time() - t0:.0f} s', flush=True)
if a.out:
    np.savez(a.out, Z=Zp, coefs=np.array(a.coefs), J=np.array([out[k] for k in a.coefs]), lo=F.lo, h=a.h)
print(f'done in {time.time() - t0:.0f} s', flush=True)
