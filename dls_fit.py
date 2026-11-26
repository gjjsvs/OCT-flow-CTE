"""Single-scattering (DLS-type) velocity estimate per plane: same beam and |g(tau)| data, multiple scattering switched off.
Model: EHF with mus -> 0, i.e. the focused Gaussian beam crossing the backscatterer at speed v (transit decorrelation only).
Each plane is fitted on its own (1 parameter, all lags, same weights as invert_global)."""
import sys, math, os
import numpy as np
from invert_global import load, vtrue
from ehf_fast import EHFfast

GR = (math.sqrt(5) - 1) / 2


def fit_plane(M, j, taus, g, sig, vcap=2e5):
    def obj(v):
        vl = np.full(j + 1, v)
        gm, _ = M.g1([j], vl, [v], taus)
        return float(np.sum(((gm[0, 1:] - g[1:]) / sig) ** 2))
    grid = vcap * np.linspace(0, 1, 61) ** 3
    vals = [obj(x) for x in grid]; ib = int(np.argmin(vals))
    lo, hi = grid[max(ib - 1, 0)], grid[min(ib + 1, 60)]
    c1 = hi - GR * (hi - lo); c2 = lo + GR * (hi - lo); f1, f2 = obj(c1), obj(c2)
    for _ in range(30):
        if f1 < f2: hi, c2, f2 = c2, c1, f1; c1 = hi - GR * (hi - lo); f1 = obj(c1)
        else: lo, c1, f1 = c1, c2, f2; c2 = lo + GR * (hi - lo); f2 = obj(c2)
    return min([(vals[ib], grid[ib]), (f1, c1), (f2, c2)])[1]


if __name__ == '__main__':
    os.makedirs('results_dls', exist_ok=True)
    for name in sys.argv[1:]:
        Zp, taus, gd, sig_mc = load('.', 'results_mcC', 'XM', name, 4)
        sig = np.sqrt(sig_mc ** 2 + 0.005 ** 2)
        M = EHFfast(1e-9, 0.9, 10.0, 200)              # no scattering: free focused beam, same geometry
        js = np.round(Zp / 10.0).astype(int) - 1
        v = np.array([fit_plane(M, j, taus, gd[i], sig[i]) for i, j in enumerate(js)])
        np.savez(f'results_dls/dls_{name}.npz', Z=Zp, v_est=v, v_true=vtrue(Zp))
        e = 100 * (v - vtrue(Zp)) / 5000
        print(name, 'DLS err % vmax at', ', '.join(f'{z:.0f}:{np.interp(z, Zp, e):+.0f}' for z in (100, 300, 500, 1000, 1500)), flush=True)
