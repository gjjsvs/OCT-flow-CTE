"""Does the modulus bias of |g| at small g pull the far-half velocity down? (CPU; Claude, 2 Dec 2026)

The fits compare |g_model| with |g_data| = |g + n_r + i n_i| (n_r, n_i ~ N(0, s), s = sigma(Z) before the floor). Where
|g| is comparable to s, E|g_data| exceeds |g| (Rice mean), so the data look less decorrelated than the model at the
true profile; a lower velocity mimics that. Test on the exact-model synthetic data (smoothed seed-3 truth): the
noise-free truth g_t (make_synth --no-noise), the expected data d = Rice mean(|g_t|, s), and the fit's own model at
its estimate g_f (saved g_fit). Prints per band chi2 (with the fit's weights 1 / sig, sig with the floor) of
  d against g_t (bias cost of the truth), d against g_f, g_f against g_t (the size of the step),
  the actual data against g_t and g_f,
and the share of points in the noise floor (|g_t| < 2 s).
Usage: python results_modelC/fits/checks/modulus_bias.py <invc npz> <noise-free synthetic npz> <noisy synthetic npz>
"""
import os, sys
sys.path.insert(0, os.getcwd())
import numpy as np
from scipy.special import ive
from invert_model_c import load_data, SIGFLOOR

fit, nf, noisy = sys.argv[1:4]
R = np.load(fit, allow_pickle=True)
zfit = float(R['zfit'])
Zp, taus, gt, _, _ = load_data(nf, zfit, 50.0)
_, _, gd, sig, _ = load_data(noisy, zfit, 50.0)
s = np.sqrt(np.maximum(sig ** 2 - SIGFLOOR ** 2, 0))[:, None]          # per-component noise as added by make_synth
x = gt ** 2 / (4 * s ** 2)
rice = s * np.sqrt(np.pi / 2) * ((1 + 2 * x) * ive(0, x) + 2 * x * ive(1, x))   # E|A + n|, A = |g_t|
gf = R['g_fit']
assert gf.shape == gd.shape, (gf.shape, gd.shape)
w = 1 / sig[:, None]
LO = np.arange(0, zfit, 500)
def bands(r):
    return ' '.join(f'{r[(Zp > lo) & (Zp <= lo + 500), 1:].sum():8.0f}' for lo in LO) + f' | {r[:, 1:].sum():8.0f}'
print(fit)
print('chi2 per band ' + ' '.join(f'{lo / 1e3:g}-{(lo + 500) / 1e3:g}' for lo in LO) + ' mm | all (n = %d)' % gd[:, 1:].size)
print(f'  expected data vs truth      {bands(((rice - gt) * w) ** 2)}')
print(f'  expected data vs fit        {bands(((rice - gf) * w) ** 2)}')
print(f'  fit vs truth (step)         {bands(((gf - gt) * w) ** 2)}')
print(f'  data vs truth               {bands(((gd - gt) * w) ** 2)}')
print(f'  data vs fit                 {bands(((gd - gf) * w) ** 2)}')
fl = (gt < 2 * s)
print('  share of points with |g_t| < 2 s: ' + ' '.join(f'{fl[(Zp > lo) & (Zp <= lo + 500), 1:].mean():.2f}' for lo in LO))
b = (rice - gt)[:, 1:].ravel(); st = (gf - gt)[:, 1:].ravel(); ww = w.repeat(gt.shape[1] - 1, 1).ravel() if False else np.repeat(w[:, 0], gt.shape[1] - 1)
m = np.repeat(Zp > 1000, gt.shape[1] - 1)
c = np.sum(b[m] * st[m] * ww[m] ** 2) / np.sqrt(np.sum((b[m] * ww[m]) ** 2) * np.sum((st[m] * ww[m]) ** 2))
print(f'  weighted correlation of the bias (E|g_d| - |g_t|) and the step (g_f - g_t), gates > 1 mm: {c:+.3f}')
for z in (750, 1000, 1250, 1500, 2000, 2500, 3000):
    i = int(np.argmin(np.abs(Zp - z)))
    print(f'  Z {Zp[i]:5.0f}: s {s[i, 0]:.4f}; |g_t| at lags 1/5/10/15/20/25: ' + ' '.join(f'{gt[i, k]:.3f}' for k in (1, 5, 10, 15, 20, 25) if k < gt.shape[1])
          + ' | g_f - g_t: ' + ' '.join(f'{gf[i, k] - gt[i, k]:+.4f}' for k in (1, 5, 10, 15, 20, 25) if k < gt.shape[1])
          + ' | bias: ' + ' '.join(f'{rice[i, k] - gt[i, k]:+.4f}' for k in (1, 5, 10, 15, 20, 25) if k < gt.shape[1]))

# Chain noise of other model-C runs at the true profile against the noise-free synthetic truth (same smoothing, same
# weights): how large is a model's own noise compared with the step g_f - g_t and with the data noise?
from invert_model_c import smooth_matrix, smooth_wide
for run in sys.argv[4:]:
    T = np.load(run)
    ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp])
    G, G1 = T['G'][ix], T['G1'][ix]
    if float(R.get('smooth_wide', 0.0)) > 0:
        G = G1 + smooth_wide(G - G1, smooth_matrix(Zp, float(R['smooth_from']), float(R['smooth_wide'])))
    gm = np.abs(G) / np.abs(G[:, :1])
    print(f'  {os.path.basename(run)} at v_true vs truth   {bands(((gm - gt) * w) ** 2)}  (nchain {int(T["nchain"]) if "nchain" in T.files else -1})')
