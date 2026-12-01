"""Checks of the model-noise weights of invert_model_c.py (option 4; CPU; Claude, 1 Dec 2026).

1. chain_noise_var against a Monte Carlo with known noise: G = G1 + H, the wide part H estimated from two halves with
   independent complex Gaussian noise; the estimator (averaged over replicas) must match the empirical variance of |g|
   of the full estimate, and its single-replica scatter must be reduced by the gate/lag averaging.
2. Default behaviour unchanged: Fit.resid_from_g with sw = None equals the expression of git 2084cb0.
Usage: python test_model_noise.py
"""
import os, sys
sys.path.insert(0, os.getcwd())
import numpy as np
import invert_model_c as IMC

rng = np.random.default_rng(1)
nz, nt = 40, 27
Z = np.arange(1, nz + 1) * 50.0
tau = np.r_[0, np.geomspace(2e-6, 2e-2, nt - 1)]
G1 = (0.3 * np.exp(-Z / 600.0))[:, None] * np.exp(-tau[None, :] / 1e-3)
H0 = (1.0 + 0.0 * Z)[:, None] * np.exp(-tau[None, :] * (500 + Z[:, None]))
s = (0.002 + 0.02 * Z / Z.max())[:, None] * np.ones(nt)          # noise sd of one half, grows with depth


def half():
    return H0 + s * (rng.standard_normal((nz, nt)) + 1j * rng.standard_normal((nz, nt))) / np.sqrt(2)


R = 4000
gf = np.empty((R, nz, nt)); est = np.empty((R, nz, nt)); raw = np.empty((R, nz, nt))
for r in range(R):
    H1, H2 = half(), half()
    G = G1 + 0.5 * (H1 + H2)
    gf[r] = np.abs(G) / np.abs(G[:, :1])
    est[r] = IMC.chain_noise_var(G1, H1, H2)
    ga = np.abs(G1 + H1); ga /= ga[:, :1]; gb = np.abs(G1 + H2); gb /= gb[:, :1]
    raw[r] = (ga - gb) ** 2 / 4
emp = gf.var(axis=0)
m = (slice(2, nz - 2), slice(2, nt - 1))                           # interior (full averaging windows)
ratio = est.mean(axis=0)[m] / emp[m]
print(f'1. mean estimate / empirical variance of |g| (interior points): median {np.median(ratio):.3f}, '
      f'5-95 % {np.percentile(ratio, 5):.3f}-{np.percentile(ratio, 95):.3f}', flush=True)
print(f'   single-replica relative scatter: raw pair {np.median(raw.std(0)[m] / raw.mean(0)[m]):.2f}, '
      f'averaged over 5 gates x 3 lags {np.median(est.std(0)[m] / est.mean(0)[m]):.2f}', flush=True)

# 2. default residuals unchanged
class _M:                                                           # minimal stand-in for ModelC
    pass
F = IMC.Fit.__new__(IMC.Fit)
F.gd = rng.random((nz, nt)); F.sig = 0.005 + 0.01 * rng.random(nz); F.sel = np.ones(nz, bool)
F.R = rng.random((8, 10)); F.sw = None
gm = rng.random((nz, nt)); c = rng.random(10)
old = np.concatenate([((gm[:, 1:] - F.gd[:, 1:]) / F.sig[:, None]).ravel(), F.R @ c])
print(f'2. resid_from_g with sw = None equals the previous expression: {np.array_equal(F.resid_from_g(gm, c), old)}',
      flush=True)
F.sw = np.broadcast_to(F.sig[:, None], (nz, nt)).copy()
print(f'   with sw = sig for every lag: equal as well: {np.allclose(F.resid_from_g(gm, c), old)}', flush=True)
