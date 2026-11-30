"""Synthetic 'MC' data from a model-C forward run, for the inversion test with an exact model (Claude, 1 Dec 2026).

Takes a gated-MC file (for the gate grid, taus, metadata and the noise level) and a model-C forward file at the true
profile (modelC_<tag>.npz, run with a different chain seed than the library used in the fit), and writes an MC-format
file in which, at the model gates, G(Z, tau) / G(Z, 0) = g_model + n_r + i n_i, with n_r, n_i ~ N(0, sigma(Z))
and sigma(Z) the rms of Im g of the MC data over the lags (the noise estimate of invert_model_c.load_data before
its floor). load_data then sees the same noise level as in the MC data; |g| has the same modulus bias at small g. G(Z, 0) is the MC value, so the absolute scale is unchanged. All other keys
are copied from the MC file, except Ggroups and sigG (dropped); G is NaN at gates without a model value.
Usage: python make_synth.py --mc <mcC_GX npz> --model <modelC npz> --out <dir>/mcC_GX_<medium><suffix>.npz [--seed 1]
"""
import argparse, os
import numpy as np

p = argparse.ArgumentParser()
p.add_argument('--mc', required=True)
p.add_argument('--model', required=True)
p.add_argument('--out', required=True)
p.add_argument('--seed', type=int, default=1)
p.add_argument('--no-noise', action='store_true')
a = p.parse_args()
O = dict(np.load(a.mc, allow_pickle=True))
T = np.load(a.model)
Z, G = O['Z'], O['G']
assert np.allclose(T['taus'], O['taus']) if 'taus' in T.files else True
gm = np.abs(T['G']) / np.abs(T['G'][:, :1])
d = np.abs(Z[:, None] - T['Zg'][None, :])
rows = np.nonzero(d.min(axis=1) < 1e-6)[0]                    # MC gates (5 um grid) that are model gates (50 um)
ix = d[rows].argmin(axis=1)
im = np.imag(G[rows] / G[rows, :1])[:, 1:]
sig = np.sqrt(np.mean(im ** 2, axis=1))                       # MC noise; load_data adds the floor again
rng = np.random.default_rng(a.seed)
g = gm[ix].astype(complex)
if not a.no_noise:
    nr = rng.standard_normal(g.shape) * sig[:, None]; ni = rng.standard_normal(g.shape) * sig[:, None]
    nr[:, 0] = 0.0; ni[:, 0] = 0.0
    g = g + nr + 1j * ni
Gs = np.full_like(G, np.nan)                                   # gates without a model value: NaN (fail loudly)
Gs[rows] = g * np.abs(G[rows, :1])
O['G'] = Gs
for k in ('Ggroups', 'sigG'):                                  # MC-only quantities: not valid for synthetic data
    O.pop(k, None)
O['synthetic_from'] = a.model; O['synthetic_seed'] = a.seed; O['synthetic_noise'] = not a.no_noise
os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
np.savez(a.out, **O)
print(f'{a.out}: {len(rows)} gates to {Z[rows].max():g} um from {a.model}; noise sigma median '
      f'{np.median(sig):.4f} (range {sig.min():.4f}-{sig.max():.4f})', flush=True)
