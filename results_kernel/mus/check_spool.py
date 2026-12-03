"""Identity check of MuGrid(spool=...): pooling the seed-2 static grid with copies of itself must leave the kernel,
the W0 ratio and kappa unchanged (pooling is a sum, the model uses per-bin ratios); with --pool as well."""
import os, sys
sys.path.insert(0, os.getcwd())
import numpy as np
import kernel_param_mu as KPM
import kernel_analyse as KA
import kernel_closure as KC
from invert_model_c import smooth_matrix

pool_mom = [dict(np.load(f, allow_pickle=True)) for f in KPM.POOL_MOM]
KC.use_case('static'); KA.use_case('static')
M, Zp, taus, _, _, bins = KA.load_all()
sm = smooth_matrix(Zp, 1000.0, 200.0)
pre = 'results_kernel/kc_n26_static'
m2s = [0.0, 17.5, 35.0]
for pool in (None, pool_mom):
    G0 = KPM.MuGrid([35.0], m2s, bins, Zp, sm, pre, pool=pool)
    G1 = KPM.MuGrid([35.0], m2s, bins, Zp, sm, pre, pool=pool, spool=[pre, pre])
    for m2 in (0.0, 10.0, 35.0):
        a, b = G0.at(35.0, m2), G1.at(35.0, m2)
        d = [float(np.max(np.abs(x - y)) / max(np.max(np.abs(x)), 1e-300)) for x, y in zip(a, b)]
        print(f'pool={"matched" if pool else "none"} mu_2={m2:5.2f}: max rel diff kernel {d[0]:.1e}, W0 ratio {d[1]:.1e}, kappa {d[2]:.1e}')

# with --pool, tripling the static library changes its weight against the matched ones below 2 mm (expected), but must
# leave the gates beyond the smoothing reach of 2 mm unchanged, and equal the pooled kernel built from three copies
import kernel_param as KP
G0 = KPM.MuGrid([35.0], m2s, bins, Zp, sm, pre, pool=pool_mom)
G1 = KPM.MuGrid([35.0], m2s, bins, Zp, sm, pre, pool=pool_mom, spool=[pre, pre])
deep, shal = Zp > 2400, Zp < 1600
for m2 in (0.0, 35.0):
    a, b = G0.at(35.0, m2), G1.at(35.0, m2)
    rel = lambda x, y, s: float(np.max(np.abs(x[s] - y[s])) / np.max(np.abs(x[s])))
    print(f'pool=matched mu_2={m2:5.2f}: kernel max rel diff beyond 2.4 mm {rel(a[0], b[0], deep):.1e}, shallower than 1.6 mm '
          f'{rel(a[0], b[0], shal):.1e}; W0 ratio beyond 2.4 mm {rel(a[1], b[1], deep):.1e}')
M3 = dict(np.load(f'{pre}_mu35_0_moments.npz', allow_pickle=True))
Mk = KP.pool_dicts([KP.pool_dicts([M3, M3, M3], ['S0', 'SM'], np.inf)] + pool_mom, ['S0', 'SM'], KPM.POOL_BELOW, per_chain=True)
Mx = KP.pool_dicts([M3] * 3 + pool_mom, ['S0', 'SM'], KPM.POOL_BELOW, per_chain=False)
Ka, fa = KA.kernel_arrays(Mk, bins, Zp, sm); Kb, fb = KA.kernel_arrays(Mx, bins, Zp, sm)
x, y = np.einsum('cz,czij->zij', fa, Ka), np.einsum('cz,czij->zij', fb, Kb)
print(f'two-step pooling (static copies at all gates, then matched below 2 mm) against one step (all eleven summed): '
      f'kernel max rel diff shallower than 1.6 mm {float(np.max(np.abs(x[shal] - y[shal])) / np.max(np.abs(x[shal]))):.1e}')
