"""Does the outer iteration of invert_model_c.py stop at a stationary point of the full model? (Claude, 30 Nov 2026)

In the fit the n = 1 term is EHF(v) + Delta_k, Delta_k = A(v_k) - EHF(v_k) fixed during the LM fit, so the fixed point of
the outer iteration satisfies J_s^T r = 0 with the surrogate Jacobian J_s (n = 1 columns from the EHF), not with the
Jacobian of the full model J_t (n = 1 columns from model A). If the two differ near the far wall, the fixed point is
biased there. This script takes a finished fit (CPU only), recomputes model A at the estimate and at the estimate +
h e_k for the selected spline coefficients, and compares the columns of J_t and J_s (norm per depth band, gradient
J^T r of the full model) and the Gauss-Newton step on those coefficients under both Jacobians (other coefficients fixed).
Usage: python jac_n1_check.py <invc npz> [--cols 4 8 9 10 11] [--h 250] [--threads 4]
"""
import os, argparse, time
import numpy as np
import invert_model_c as IMC
from invert_model_c import ModelC, Fit, load_data

p = argparse.ArgumentParser()
p.add_argument('res')
p.add_argument('--cols', nargs='+', type=int, default=[4, 8, 9, 10, 11])
p.add_argument('--h', type=float, default=250.0)
p.add_argument('--threads', type=int, default=4)
a = p.parse_args()
from concurrent.futures import ThreadPoolExecutor
IMC.POOL = ThreadPoolExecutor(a.threads)
R = dict(np.load(a.res, allow_pickle=True))
data, zfit = str(R['data']), float(R['zfit'])
Zp, taus, gd, sig, meta = load_data(data, zfit, 50.0)
D = float(R['D']); zmod = max(zfit, D)
medium, lobe = str(R['medium']), bool(R['lobe'])
M = ModelC(medium, 'C', Zp, taus, D, zmod, thc=float(R['thc']), lib=str(R['lib']), gpu=False)
F = Fit(M, gd, sig)
M.Delta = R['Delta']; M.Woff = R['Woff']
tag = os.path.basename(data)[len('mcC_GX_'):-4]
ref_dir, suffix = os.path.dirname(data), tag[len(medium):]
c0 = np.array(R['coef'], float) if 'coef' in R else np.linalg.lstsq(F.Bl, R['v_est'], rcond=None)[0]   # older files
t00 = time.time()


def parts(c):
    vl, vp = F.vel(c)
    e = M.g1_ehf(vl, vp)
    A = M.n1_model_a(vl, ref_dir, suffix, zmod, lobe)
    w = M.g_wide(M.vfun_of(vl)) + M.Woff
    return e, A, w


def resid(G, c):
    g = np.abs(G) / np.maximum(np.abs(G[:, :1]), 1e-300)
    return F.resid_from_g(g, c)


e0, A0, w0 = parts(c0)
rt0 = resid(A0 + w0, c0)                     # full model at the estimate
rs0 = resid(e0 + M.Delta + w0, c0)           # surrogate (what the fit minimised)
n = gd[:, 1:].size
print(f'{a.res}: chi2/n full model {rt0 @ rt0 / n:.3f}, surrogate {rs0 @ rs0 / n:.3f} (saved {float(R["chi2"]) / n:.3f}); '
      f'max |A - (EHF + Delta)| / G(0) at the estimate {np.max(np.abs(A0 - e0 - M.Delta) / np.abs(A0[:, :1] + w0[:, :1])):.4f}; '
      f'{time.time() - t00:.0f} s', flush=True)
ntau = len(taus) - 1
band = lambda col: [float(np.sqrt(np.sum(col[:len(Zp) * ntau].reshape(len(Zp), ntau)[(Zp > lo) & (Zp <= lo + 500)] ** 2)))
                    for lo in (0, 500, 1000, 1500)]
Jt, Js = [], []
for k in a.cols:
    ck = c0.copy(); ck[k] += a.h
    ek, Ak, wk = parts(ck)
    jt = (resid(Ak + wk, ck) - rt0) / a.h
    js = (resid(ek + M.Delta + wk, ck) - rs0) / a.h
    Jt.append(jt); Js.append(js)
    print(f'  coef {k} (support from {F.lo[k]:.0f} um): |J| per band 0-0.5/0.5-1/1-1.5/1.5-2 mm, full '
          + ' '.join(f'{x:.2e}' for x in band(jt)) + ' | surrogate ' + ' '.join(f'{x:.2e}' for x in band(js))
          + f' | cos(J_t, J_s) {jt @ js / np.sqrt((jt @ jt) * (js @ js)):.3f} | gradient J^T r: full {jt @ rt0:+.3e}, '
          f'surrogate {js @ rs0:+.3e} | {time.time() - t00:.0f} s', flush=True)
Jt, Js = np.array(Jt).T, np.array(Js).T
for lab, J, r in (('full', Jt, rt0), ('surrogate', Js, rs0)):
    step = -np.linalg.lstsq(J, r, rcond=None)[0]
    print(f'  Gauss-Newton step on coefficients {a.cols} ({lab} Jacobian, others fixed), % of vmax: '
          + ' '.join(f'{100 * s / meta["vmax"]:+.1f}' for s in step), flush=True)
cf = c0.copy(); cf[a.cols] += -np.linalg.lstsq(Jt, rt0, rcond=None)[0]
vl0, vlf = F.Bl @ c0, F.Bl @ cf
zl = M.zl
from invert_global import vprof
vt = vprof(zl, D, meta['vmax'], meta['skew'])
for lab, v in (('estimate', vl0), ('after the full-model step', vlf)):
    e = 100 * (v - vt) / meta['vmax']
    print(f'  {lab}: error % of vmax median per band 0-0.5/0.5-1/1-1.5/1.5-2 mm: ' + ', '.join(
        f'{np.median(e[(zl >= lo) & (zl < lo + 500) & (zl <= zfit)]):+.1f}' for lo in (0, 500, 1000, 1500)), flush=True)
np.savez(a.res[:-4] + '_jacn1.npz', cols=np.array(a.cols), h=a.h, Jt=Jt, Js=Js, rt0=rt0, rs0=rs0, cf=cf)
print(f'done in {time.time() - t00:.0f} s', flush=True)
