"""Objective of a finished invert_model_c.py fit at the true profile, with the fit's own model (Claude, 30 Nov 2026).

The chi2 of the true profile saved by invert_model_c.py comes from a separate forward model-C run (--ctrue, 2^26
chains); the fit itself uses G_big(v_k) + [G_lib(v) - G_lib(v_k)] (2^25 chains, other noise realisation). To decide
whether the fit sits in a local minimum, compare the objective at the estimate and at the true profile with the same
model: rebuilds the model on the CPU (GPU stays free), fixes the saved Delta and Woff, evaluates both, and prints
chi2 per depth band (data part) and the penalty part. With <invc npz>@<modelC npz at the true profile> it also splits
the difference between the two models at the true profile into the n = 1 part (EHF(v) + Delta_k against model A at
v_true) and the wide part (G_lib(v) + Woff against the separate run), as rate ratios and G(0) ratios per depth.
Usage: python chi2_true_own.py <invc npz>[@<ctrue npz>] [...] [--threads 8] [--lib-chunk 20000000]
"""
import argparse
import numpy as np
import invert_model_c as IMC
from invert_model_c import ModelC, Fit, load_data
from invert_global import vprof
from ehf_core import rate

p = argparse.ArgumentParser()
p.add_argument('res', nargs='+')
p.add_argument('--threads', type=int, default=8)
p.add_argument('--lib-chunk', type=int, default=0, help='evaluate the library in blocks of this many vertices (for 2^24-chain libraries)')
a = p.parse_args()
from concurrent.futures import ThreadPoolExecutor
IMC.POOL = ThreadPoolExecutor(a.threads)
for spec in a.res:
    fn, ctrue = (spec.split('@') + [None])[:2]
    R = dict(np.load(fn, allow_pickle=True))
    data, zfit = str(R['data']), float(R['zfit'])
    Zp, taus, gd, sig, meta = load_data(data, zfit, 50.0)
    D = float(R['D'])
    P = np.load(str(R['lib']))
    zmod = float(P['zmed']) if 'zmed' in P else max(zfit, D)   # deep-gate fits: medium shallower than the gates
    M = ModelC(str(R['medium']), 'C', Zp, taus, D, zmod, thc=float(R['thc']), lib=str(R['lib']), gpu=False,
               lib_chunk=a.lib_chunk or None)
    F = Fit(M, gd, sig)
    M.Delta = R['Delta']; M.Woff = R['Woff']
    if float(R.get('smooth_wide', 0.0)) > 0:      # fits with the wide part smoothed over gates
        M.S = IMC.smooth_matrix(Zp, float(R['smooth_from']), float(R['smooth_wide']))
    if float(R.get('model_noise', 0.0)) > 0:      # fits weighted by data + model chain noise (option 4)
        F.sw = R['sig_w']
    vt = vprof(M.zl, D, meta['vmax'], meta['skew'])
    LO = np.arange(0, Zp.max(), 500)
    blab = '/'.join(f'{lo / 1000:g}-{(lo + 500) / 1000:g}' for lo in LO) + ' mm'
    rows = []
    for lab, v in (('estimate', R['v_est']), ('true', vt)):
        c = np.linalg.lstsq(F.Bl, v, rcond=None)[0]
        gm, _ = F.g(c)
        rd = ((gm[:, 1:] - gd[:, 1:]) / sig[:, None]) ** 2
        pen = float((F.R @ c) @ (F.R @ c))
        per = rd.sum(1)
        bands = [per[(Zp > lo) & (Zp <= lo + 500)].sum() for lo in LO]
        if F.sw is not None:
            rw = float(F.resid_from_g(gm, c) @ F.resid_from_g(gm, c))
            print(f"  {lab}: chi2/n with the fit's weights (data + model noise) {rw / gd[:, 1:].size:.3f}", flush=True)
        rows.append((lab, rd.sum() + pen, pen, bands, per))
    n = gd[:, 1:].size
    print(f'{fn}: saved chi2/n {float(R["chi2"]) / n:.2f}, saved true (separate run) {float(R["chi2_true"]) / n:.2f}')
    for lab, f, pen, bands, per in rows:
        print(f'  {lab:8s} chi2/n {f / n:.3f} (penalty {pen:.1f}); data chi2 per band ' + blab + ': '
              + ' '.join(f'{b:.0f}' for b in bands), flush=True)
    d = rows[1][4] - rows[0][4]
    worst = np.argsort(-np.abs(d))[:6]
    print('  planes with the largest chi2 difference (true - estimate): '
          + ', '.join(f'{Zp[i]:.0f} um {d[i]:+.0f}' for i in sorted(worst)), flush=True)
    if ctrue:
        T = np.load(ctrue)
        ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp])
        Gt, G1t = T['G'][ix], T['G1'][ix]
        if M.S is not None:
            Gt = G1t + IMC.smooth_wide(Gt - G1t, M.S)
        c = np.linalg.lstsq(F.Bl, vt, rcond=None)[0]
        vl, vp = F.vel(c)
        Gm = M.G(vl, vp); n1m = M.last_g1 + M.Delta; wm = Gm - n1m
        nr = lambda G: np.abs(G) / np.maximum(np.abs(G[:, :1]), 1e-300)
        rt_d, rt_t, rt_m = rate(gd, taus), rate(nr(Gt), taus), rate(nr(Gm), taus)
        print('  at the true profile, fit model / separate run (rate of g; G(0) of the parts); data / separate run (rate):')
        print('  Z_g (um) | rate total | rate data | G1(0) | rate n=1 part | G_wide(0) | rate wide part')
        for z in [100, 250, 500, 750, 1000, 1250, 1500, 1750, 1950] + [z for z in (2250, 2500, 2750, 2950) if z < Zp.max() + 50]:
            i = int(np.argmin(np.abs(Zp - z)))
            rw_m = rate(nr(wm[i:i + 1]), taus)[0]; rw_t = rate(nr((Gt - G1t)[i:i + 1]), taus)[0]
            r1_m = rate(nr(n1m[i:i + 1]), taus)[0]; r1_t = rate(nr(G1t[i:i + 1]), taus)[0]
            print(f'  {Zp[i]:7.0f}  | {rt_m[i] / rt_t[i]:.3f}      | {rt_d[i] / rt_t[i]:.3f}     | '
                  f'{np.real(n1m[i, 0] / G1t[i, 0]):.3f} | {r1_m / r1_t:.3f}         | '
                  f'{np.real(wm[i, 0] / (Gt - G1t)[i, 0]):.3f}     | {rw_m / rw_t:.3f}', flush=True)
