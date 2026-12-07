"""Flow profile from the second moments of the gates inside the channel, with the channel width D as an input.

A path of length L = 2 n Z_g cannot reach deeper than Z_g, so the kernel of a gate above the far wall depends neither on
the width of the channel nor on what lies below it: the per-gate kernel of a blood slab (cte_kernel.py --stage gates,
thin slab, gates 100..750 um) holds for every channel whose far wall is below the gate. D enters through the basis of
the profile only (v = 0 at 0 and D, cubic B-spline of v' with knots every D / nk).

    python invert_cte_width.py --case D1000v10 [--data mc|exact|noisy] [--lam 0.1 1 10] [--zmax 750]
    python invert_cte_width.py --case pois --D 500 --vmax 5000 --data exact noisy   (no MC: errors of the 2 mm MC per gate)

First test of the width as a free input (7 Dec 2026); the kernel's own basis has its knots on a fixed grid (50, 100,
200, ..., um), so the profile's knots must lie on it, and only gates to 750 um exist (thin slab of 900 um).
CPU, seconds."""
import os, sys, math, argparse
import numpy as np
from cte_kernel import shear_basis, quad, bspl, KNOTS
from invert_cte import Moments, resid, lm, mc_moments

R0 = ''
MC = {'D1000v10': (R0 + 'results_mcG12_cases/mcC_GX_blood_D1000_v10_zg6000_cap15.npz', 1000.0, 10000.0, 'pois'),
      'pois2000': (R0 + 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz', 2000.0, 5000.0, 'pois')}
ZSLAB = 900.0


def shape(u, prof):
    """Profile shapes on u = 2 z / D - 1 (not normalised to a maximum of 1 for the skewed one)."""
    if prof == 'pois': return 1 - u * u
    if prof == 'blunt3': return 1 - np.abs(u) ** 3
    if prof.startswith('skew'): return (1 - u * u) * (1 - float(prof[4:]) * u)
    raise KeyError(prof)


class WidthBasis:
    """Spline of v' on [0, D] (nk intervals), v by integration, v(D) = 0 eliminated; P: coefficients of v' in the kernel's
    basis, by least squares on [0, min(D, zslab)] (exact there when the knots are knots of the kernel's basis)."""
    def __init__(self, D, nk=10, lam=1.0, zslab=ZSLAB, pen='greville'):
        self.D = D; dk = D / nk; kin = np.arange(1, nk) * dk
        self.onknots = all(np.abs(np.r_[KNOTS, 0.0, 2000.0] - x).min() < 1e-9 for x in kin[kin < zslab])
        nc = len(kin) + 4; self.npar = nc - 1
        wall = bspl(np.array([D]), kin, 0.0, D, deriv=-1)[:, 0]
        Nsp = np.linalg.svd(wall[None, :])[2][1:].T
        self.phi = lambda z: (bspl(z, kin, 0.0, D, deriv=-1) * ((np.asarray(z) > 0) & (np.asarray(z) < D))[None, :]).T @ Nsp
        zp = np.linspace(0.0, min(D, zslab), 4001); H = shear_basis(zp).T; use = np.abs(H).max(0) > 0
        dphi = bspl(zp, kin, 0.0, D).T @ Nsp
        sol = np.linalg.lstsq(H[:, use], dphi, rcond=None)[0]
        self.P = np.zeros((H.shape[1], self.npar)); self.P[use] = sol
        self.perr = float(np.abs(H[:, use] @ sol - dphi).max() / np.abs(dphi).max())
        if pen == 'plain': D2 = np.diff(np.eye(nc), 2, axis=0)       # as invert_cte.py: not zero for a linear v' (end coefficients)
        else:                                                         # second divided differences at the Greville abscissae, times dk^2
            t = np.r_[[0.0] * 4, kin, [D] * 4]; xi = (t[1:nc + 1] + t[2:nc + 2] + t[3:nc + 3]) / 3; D2 = np.zeros((nc - 2, nc))
            for i in range(1, nc - 1):
                hl, hr = xi[i] - xi[i - 1], xi[i + 1] - xi[i]
                D2[i - 1, i - 1:i + 2] = 2 * dk * dk / (hl + hr) * np.array([1 / hl, -1 / hl - 1 / hr, 1 / hr])
        self.R = math.sqrt(lam) * (D2 @ Nsp) * (dk / 1000.0); self.name = f'spl{dk:g}'

    def project(self, vfun):
        z = np.linspace(0.0, self.D, 2001); A = self.phi(z); c = np.linalg.lstsq(A, vfun(z), rcond=None)[0]
        return c, float(np.sqrt(np.mean((A @ c - vfun(z)) ** 2)))


def fit(blk, B, D):
    st0 = []
    for sk in (0.0, 0.5, -0.5, 0.9, -0.9):
        c0, _ = B.project(lambda z, sk=sk: (1 - (2 * z / D - 1) ** 2) * (1 - sk * (2 * z / D - 1)))
        amps = np.geomspace(300.0, 40000.0, 29); fa = [float((lambda r: r @ r)(resid([blk], B, x * c0))) for x in amps]
        st0.append(amps[int(np.argmin(fa))] * c0)
    fits = [lm([blk], B, x) for x in st0]; ib = int(np.argmin([x[1] for x in fits]))
    c, f, J = fits[ib]; zf = np.linspace(0.0, D, 401)
    if (B.phi(zf) @ c)[(zf > 0) & (zf <= 0.15 * D)].mean() < 0: c = -c
    return c, f, ib, [x[1] for x in fits]


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='D1000v10', help='an MC case (D1000v10, pois2000) or a profile shape (pois, skew0.5, blunt3) with --D --vmax')
    ap.add_argument('--D', type=float, default=1000.0); ap.add_argument('--vmax', type=float, default=5000.0)
    ap.add_argument('--data', nargs='+', default=['mc']); ap.add_argument('--lam', type=float, nargs='+', default=[1.0])
    ap.add_argument('--nk', type=int, default=10); ap.add_argument('--zmin', type=float, default=100.0); ap.add_argument('--zmax', type=float, default=None)
    ap.add_argument('--margin', type=float, default=50.0, help='deepest gate centre is D - margin'); ap.add_argument('--eps', type=float, default=0.01)
    ap.add_argument('--NS', type=int, default=48); ap.add_argument('--w', type=float, default=31.5); ap.add_argument('--seeds', type=int, default=20)
    ap.add_argument('--pen', default='greville', choices=['greville', 'plain'], help='smoothness penalty: zero for a linear shear rate (greville) or the plain second differences of invert_cte.py')
    ap.add_argument('--Dfit', type=float, nargs='+', default=None, help='assumed widths in the fit (default: the true one)')
    a = ap.parse_args()
    gs = np.load(f'results_cte/kernel/gates_shallow_N{a.NS}_w{a.w:g}.npz'); par = (float(gs['half']), float(gs['T']), float(gs['S']))
    if a.case in MC: f, D, V, prof = MC[a.case]; d = np.load(f if os.path.exists(f) else '../../../' + f, allow_pickle=True); assert abs(float(d['Dch']) - D) < 1e-6
    else: D, V, prof = a.D, a.vmax, a.case; f = MC['pois2000'][0]; d = np.load(f if os.path.exists(f) else '../../../' + f, allow_pickle=True)
    uu = np.linspace(-1, 1, 20001); nrm = float(shape(uu, prof).max())
    vt = lambda z: np.where((np.asarray(z) > 0) & (np.asarray(z) < D), V * shape(2 * np.asarray(z, float) / D - 1, prof) / nrm, 0.0)
    zhi = min(D - a.margin, gs['Z'][-1]) if a.zmax is None else a.zmax; m = (gs['Z'] >= a.zmin - 1e-6) & (gs['Z'] <= zhi + 1e-6)
    Z = gs['Z'][m]; K = gs['matched900/K'][m]; G0 = gs['matched900/G0'][m]
    q, eq = mc_moments(d, Z, *par)                                    # for a profile without MC: only the relative errors are used
    Bt = WidthBasis(D, a.nk); ct, prms = Bt.project(vt); st = Bt.P @ ct; qt = quad(K, st) / G0
    print(f'{a.case}: D {D:g} um, v_max {V:g} um/s, gates {Z[0]:g}..{Z[-1]:g} um ({len(Z)}), kernel N = {a.NS}; true profile in the basis: rms {100 * prms / V:.3f} % of v_max, '
          f'projection of v\' onto the kernel basis {Bt.perr:.1e}, knots on the kernel grid: {Bt.onknots}')
    if a.case in MC: print('   model at the true profile / MC per gate: ' + ' '.join(f'{x:.3f}' for x in qt / q))
    zf = np.linspace(0.0, D, 401); qb = [(i * D / 4, (i + 1) * D / 4) for i in range(4)]
    def bands(e): return ' | '.join(f'{np.median(e[(zf > lo) & (zf < hi)]):+.1f} ({np.sqrt(np.mean(e[(zf > lo) & (zf < hi)] ** 2)):.1f})' for lo, hi in qb)
    print('   errors: median (rms) of v_est - v_true in % of v_max per quarter of the channel')
    for dk in a.data:
        assert dk == 'mc' and a.case in MC or dk in ('exact', 'noisy'), 'no MC data for this case'
        for Df in (a.Dfit or [D]):
            for lam in a.lam:
                B = WidthBasis(Df, a.nk, lam, pen=a.pen); zz = np.linspace(0.0, max(D, Df), 401)
                if dk == 'noisy':
                    E = []
                    for sd in range(a.seeds):
                        rng = np.random.default_rng(sd); qd = qt * (1 + rng.normal(size=len(Z)) * eq / q)
                        c, f, ib, fs = fit(Moments(Z, qd, qd * eq / q, K, G0, a.eps), B, Df); E.append(100 * (B.phi(zf) @ c - vt(zf)) / V)
                    E = np.array(E); print(f'   noisy  D_fit {Df:6g} lam {lam:5g}: mean error {bands(E.mean(0))}; rms over {a.seeds} seeds per quarter '
                                           + ' / '.join(f'{np.sqrt(np.mean(E[:, (zf > lo) & (zf < hi)] ** 2)):.1f}' for lo, hi in qb))
                    continue
                qd, ed = (q, eq) if dk == 'mc' else (qt, qt * eq / q)
                blk = Moments(Z, qd, ed, K, G0, a.eps); c, f, ib, fs = fit(blk, B, Df)
                rt = blk.resid_s(st); e = 100 * (B.phi(zf) @ c - vt(zf)) / V
                print(f'   {dk:5s}  D_fit {Df:6g} lam {lam:5g}: chi2/n {f / len(Z):6.2f} (true {float(rt @ rt) / len(Z):6.2f}, n {len(Z)}, {B.npar} par)  {bands(e)}  | v_max {(B.phi(zz) @ c).max():.0f}'
                      f'  start {ib}, minima {len({round(math.log10(x + 1e-12), 1) for x in fs})}')
