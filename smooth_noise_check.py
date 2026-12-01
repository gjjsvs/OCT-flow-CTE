"""Chain noise of model C against the data noise, and the effect of smoothing the wide part over gates (Claude, 1 Dec 2026).

Two model-C forward runs at the true profile that differ only in the chain seed (2^26 chains each) give the chain noise:
chi2 per point of |g|_A - |g|_B weighted by the data noise sigma(Z) of invert_model_c.load_data (MC noise plus the
floor 0.005), per depth band. With 2^25 chains in the control-variate run of a fit, the fit's own model noise has the
variance of this difference (2 x 2^-26 = 2^-25), so the numbers apply to a fit on MC data directly.
Smoothing (invert_model_c.smooth_matrix / smooth_wide, window w1 x Z / 1 mm from --smooth-from) is applied to both runs;
its bias is estimated on a reference = mean of both runs with the normalised wide part smoothed hard (cubic
Savitzky-Golay over 41 gates, from 0.8 mm), as chi2 per point of smooth(ref) - ref.
Also prints the autocorrelation of the seed difference along Z (are neighbouring gates independent?).
Usage: python smooth_noise_check.py [--a ...modelC_blood_th20_n26.npz] [--b ...th20_n26s3.npz] [--w1 0 100 150 200 300 400]
"""
import argparse
import numpy as np
from scipy.signal import savgol_filter
from invert_model_c import load_data, smooth_matrix, smooth_wide
from ehf_core import rate

p = argparse.ArgumentParser()
p.add_argument('--data', default='results_mcG12/mcC_GX_blood_zg6000_cap15.npz', help='MC file: sigma(Z) of the data')
p.add_argument('--a', default='results_modelC/deep6_blood/modelC_blood_th20_n26.npz')
p.add_argument('--b', default='results_modelC/deep6_blood/modelC_blood_th20_n26s3.npz')
p.add_argument('--zfit', type=float, default=6000.0)
p.add_argument('--smooth-from', type=float, default=1000.0)
p.add_argument('--w1', type=float, nargs='+', default=[0, 100, 150, 200, 300, 400])
a = p.parse_args()
Zp, taus, gd, sig, meta = load_data(a.data, a.zfit, 50.0)


def load(fn):
    T = np.load(fn)
    ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp])
    assert np.allclose(T['Zg'][ix], Zp)
    return T['G'][ix], T['G1'][ix]


GA, G1 = load(a.a)
GB, G1b = load(a.b)
assert np.allclose(G1, G1b), 'n = 1 parts differ: not a pure seed pair'
nr = lambda G: np.abs(G) / np.abs(G[:, :1])
B = [(lo, hi) for lo, hi in [(0, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000), (3000, 4000),
                              (4000, 5000), (5000, 6000)] if lo < a.zfit]
band = lambda r: ' | '.join(f'{r[(Zp > lo) & (Zp <= hi)].mean():5.2f}' for lo, hi in B)
print(f'{a.a} vs {a.b}; data noise from {a.data}')
d = np.log(rate(nr(GA), taus) / rate(nr(GB), taus))
for lo, hi in ((1000, 3000), (3000, 6000)):
    m = (Zp > lo) & (Zp <= hi)
    if m.sum() < 8:
        continue
    y = d[m] - d[m].mean()
    print(f'seed difference of log rate, {lo / 1e3:g}-{hi / 1e3:g} mm: sd {y.std():.3f}; autocorrelation at 1/2/3/5 gates '
          + ' '.join(f'{np.sum(y[:-k] * y[k:]) / np.sum(y * y):+.2f}' for k in (1, 2, 3, 5)))
W = 0.5 * (GA + GB) - G1
w = W / W[:, :1]
m0 = Zp >= 800
w[m0] = savgol_filter(w[m0], 41, 3, axis=0, mode='interp')
Gref = G1 + W[:, :1] * w
print('chi2 per point, bands ' + ' | '.join(f'{lo / 1e3:g}-{hi / 1e3:g}' for lo, hi in B) + ' mm')
for w1 in a.w1:
    S = smooth_matrix(Zp, a.smooth_from, w1) if w1 > 0 else np.eye(len(Zp))
    sm = lambda G: G1 + smooth_wide(G - G1, S)
    r = ((nr(sm(GA))[:, 1:] - nr(sm(GB))[:, 1:]) / sig[:, None]) ** 2
    rb = ((nr(sm(Gref))[:, 1:] - nr(Gref)[:, 1:]) / sig[:, None]) ** 2
    k = [int(S[int(np.argmin(np.abs(Zp - z)))].astype(bool).sum()) for z in (1000, 2000, 3000, 6000) if z <= Zp.max()]
    print(f'w1 {w1:3.0f} um (gates per window at 1/2/3/6 mm {k}):')
    print(f'   seed A - seed B | {band(r)}')
    print(f'   smoothing bias  | {band(rb)}')
