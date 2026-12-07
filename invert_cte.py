"""Flow profile from the gated MC with the correlation transfer's kernel of <Omega^2>, and with the plain EHF at the
shallowest gates as the alternative (CPU; Claude, 6 Dec 2026; both routes asked by Gijs). Models doc section 12b.

Data per gate bin: the second moment <Omega^2> of the Doppler frequency, from the small-lag curvature of g (two-term fit
of (1 - g) / tau^2 over the lags with 1 - g < 0.08), of the MC smoothed in depth as the kernel is (the Gaussian of the
Laplace inversion) and binned with centred bins; error from the MC's eight groups.
Model: <Omega^2>(Z_g) = s^T K(Z_g) s / G0(Z_g), s the coefficients of the shear rate v' in cte_kernel's basis, K and G0
from cte_kernel.py --stage gates (thin slab for the gates to 750 um, the 2 mm slab below; lateral weight of the beam,
no adjusted parameter). The model is quadratic in the profile, so a fit needs no transport solves. Residuals in the
rms frequency: (sqrt(q_model) - sqrt(q_data)) / sigma, sigma from the MC error and a relative model error --eps of
<Omega^2> (default 1 %, the level of the forward comparison).
<Omega^2> depends on the shear rate only: the sign of v is not determined (as with |g|), and v follows from v' with
v = 0 at the wall(s).

Routes (--routes):
  cte      all gates from 100 um by moments
  ehf      the gates up to --zehf (default 300 um) as whole curves |g(tau)| against the plain EHF (ehf_fast.EHFfast, real
           phase function; single MC gates every 25 um from 25 um; sigma from the groups and the floor --sigfloor), the
           gates below by moments
  deep     moments from the gate at --zehf down only (what the shallow gates add, either way)
Profiles (--basis): param (walls known, v = (1 - u^2)(a0 + a1 u + a2 u^2 + a3 u^3), K = 1..4 in turn, as kernel_param.py)
  or spline (the shear rate v' a clamped cubic B-spline on 0..2 mm with knots every --dknot um, a subspace of the
  kernel's basis; v its integral from the near wall, with the far wall's v = 0 as a linear constraint that is
  eliminated; second-difference penalty --lam on the coefficients of v').
Checks (--data): mc (the gated MC), exact (the kernel model at the true profile, noise-free), noisy (the same with the
  MC's errors as Gaussian noise, --seed); for the route ehf the EHF's own curves at the true profile take the place of
  the shallow MC curves in exact / noisy.
Scores: median (rms) of v_est - v_true in % of v_max per depth band 0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm; chi2 / n of the
fit and of the true profile.

-> results_cte/invert/fit_<profile>_<backdrop>_<data>_<route>_<basis>[_z<zmax>][_<tag>].npz, and with --report
   results_cte/invert/tables_<tag>.md, invert_spline_<tag>.png, invert_param_<tag>.png from the fits on disk with that tag.
Usage: python invert_cte.py --profiles pois skew0.8 skewexp blunt3 --backdrops matched static --routes cte ehf deep
       python invert_cte.py --report --tag n48
"""
import os, sys, glob, math, argparse, time
sys.path.insert(0, os.getcwd())
import numpy as np
from cte_kernel import shear_basis, shear_coef, quad, bspl, DCH, KNOTS

VMAX = 5000.0
BANDS = ((0.0, 500.0), (500.0, 1000.0), (1000.0, 1500.0), (1500.0, 2000.0))
MCF = {('pois', 'matched'): 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz',
       ('skew0.8', 'matched'): 'results_mcG12_cases/mcC_GX_blood_skew0.8_zg6000_cap15.npz',
       ('skewexp', 'matched'): 'results_mcG12_cases/mcC_GX_blood_skewexp_zg6000_cap15.npz',
       ('blunt3', 'matched'): 'results_mcG12_cases/mcC_GX_blood_blunt3_zg6000_cap15.npz',
       ('pois', 'static'): 'results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz',
       ('skewexp', 'static'): 'results_mcG12_cases/mcC_GX_blood_static_skewexp_zg6000_cap15.npz',
       ('blunt3', 'static'): 'results_mcG12_cases/mcC_GX_blood_static_blunt3_zg6000_cap15.npz'}
for _k, _f in MCF.items():                                            # runs made after this branch left master: read them from the main checkout
    if not os.path.exists(_f) and os.path.exists('../../../' + _f): MCF[_k] = '../../../' + _f


def vtrue(z, prof):
    """v(z) (um/s) of the MC's profiles (run_cte_beam.vprime is its derivative; checked in __main__)."""
    z = np.asarray(z, float); x = z / DCH; u = 2 * x - 1
    if prof == 'pois': f = 1 - u * u
    elif prof == 'blunt3': f = 1 - np.abs(u) ** 3
    elif prof == 'skewexp':
        xx = np.linspace(0.0, 1.0, 20001); f = (1 - x) * (1 - np.exp(-x / 0.1)) / float(((1 - xx) * (1 - np.exp(-xx / 0.1))).max())
    elif prof.startswith('skew'):
        sk = float(prof[4:]); uu = np.linspace(-1, 1, 200001); f = (1 - u * u) * (1 - sk * u) / float(((1 - uu * uu) * (1 - sk * uu)).max())
    else: raise KeyError(prof)
    return np.where((z > 0) & (z < DCH), VMAX * f, 0.0)


def fitq(taus, g, lim=0.08, nterm=2):
    """<Omega^2> from the even polynomial fit of (1 - g) / tau^2 over the lags with 1 - g < lim (compare_cte_shallow.fitg)."""
    over = np.nonzero(1 - g >= lim)[0]; n = over[0] if len(over) else len(taus)
    t2 = taus[1:n] ** 2; sc = t2[-1]; A = np.stack([(-t2 / sc) ** j for j in range(nterm)], 1)
    return 2 * np.linalg.lstsq(A, (1 - g[1:n]) / t2, rcond=None)[0][0]


def mc_moments(d, ZZ, half, T, S):
    """<Omega^2> per gate bin of an MC file and its error: G smoothed in depth as the kernel (Gaussian of S / 2 rms with the
    tilt exp(12 / T) of the Laplace inversion), centred trapezoid bins [zc - half, zc + half] (the MC's Z are gate centres)."""
    Z = d['Z']; taus = d['taus']; m = Z <= ZZ[-1] + half + 2.5 * S; Z = Z[m]; G = d['G'].real[m]; Gg = d['Ggroups'].real[:, m]
    dZ = Z[:, None] - Z[None, :]; KZ = np.exp(-0.5 * (2 * dZ / S) ** 2 + 12.0 / T * 2 * dZ); G = KZ @ G; Gg = np.einsum('ij,gjt->git', KZ, Gg)
    q = np.empty(len(ZZ)); eq = np.empty(len(ZZ))
    for i, zc in enumerate(ZZ):
        dz_ = np.abs(Z - zc); wt = np.where(dz_ < half - 1e-6, 1.0, np.where(dz_ < half + 1e-6, 0.5, 0.0))
        def nrm(x): y = wt @ x; return y / y[0]
        q[i] = fitq(taus, nrm(G)); eq[i] = np.std([fitq(taus, nrm(x)) for x in Gg], ddof=1) / math.sqrt(len(Gg))
    return q, eq


class Basis:
    """Linear basis of v(z): Phi(z) (values), P (shear-rate coefficients per basis function), penalty rows R."""
    def __init__(self, kind, K=4, dknot=200.0, lam=1.0):
        self.kind = kind; zf = np.linspace(0.0, DCH, 8001)
        if kind == 'param':
            self.npar = K
            self.phi = lambda z: np.stack([np.where((np.asarray(z) > 0) & (np.asarray(z) < DCH), (1 - (2 * np.asarray(z, float) / DCH - 1) ** 2) * (2 * np.asarray(z, float) / DCH - 1) ** j, 0.0) for j in range(K)], 1)
            u = 2 * zf / DCH - 1; dphi = [(2 / DCH) * (-2 * u * u ** j + (1 - u * u) * (j * u ** (j - 1) if j else 0.0)) for j in range(K)]
            self.R = np.zeros((0, K)); self.name = f'K{K}'
        else:
            kin = np.arange(dknot, DCH - 1e-6, dknot); assert all(np.abs(KNOTS - x).min() < 1e-9 for x in kin), 'knots must be knots of the kernel basis'
            self.kin = kin; nc = len(kin) + 4; self.npar = nc - 1
            wall = bspl(np.array([DCH]), kin, 0.0, DCH, deriv=-1)[:, 0]                     # Int_0^D H_i dz: v(D) = 0 is wall . c' = 0
            Nsp = np.linalg.svd(wall[None, :])[2][1:].T                                     # (nc, nc - 1): null space of the constraint
            self.phi = lambda z: (bspl(z, kin, 0.0, DCH, deriv=-1) * ((np.asarray(z) > 0) & (np.asarray(z) < DCH))[None, :]).T @ Nsp
            dphi = list((bspl(zf, kin, 0.0, DCH).T @ Nsp).T)
            self.R = math.sqrt(lam) * (np.diff(np.eye(nc), 2, axis=0) @ Nsp) * (dknot / 1000.0); self.name = f'spl{dknot:g}'
        pc = [shear_coef(x) for x in dphi]; self.P = np.stack([x[0] for x in pc], 1); self.perr = max(x[1] for x in pc)

    def project(self, vfun):
        """Least-squares coefficients of a profile, and the rms of the projection in % of v_max."""
        z = np.linspace(0.0, DCH, 2001); A = self.phi(z); c = np.linalg.lstsq(A, vfun(z), rcond=None)[0]
        return c, float(np.sqrt(np.mean((A @ c - vfun(z)) ** 2)) / VMAX * 100)


class Moments:
    """Block of second moments: gates Z, data q, relative sigma of sqrt(q), kernel K (ng, nh, nh), G0."""
    def __init__(self, Z, q, eq, K, G0, eps):
        self.Z, self.q, self.eq, self.K, self.G0 = Z, q, eq, K, G0
        self.sig = 0.5 * np.sqrt(q) * np.sqrt((eq / q) ** 2 + eps ** 2); self.n = len(Z)

    def model(self, s): return quad(self.K, s) / self.G0

    def resid_s(self, s, vfun=None): return (np.sqrt(np.maximum(self.model(s), 0.0)) - np.sqrt(self.q)) / self.sig

    def jac(self, B, c):
        s = B.P @ c; qm = np.maximum(self.model(s), 1e-300)
        return ((self.K @ s) @ B.P) / self.G0[:, None] / (np.sqrt(qm) * self.sig)[:, None]


class Curves:
    """Block of whole curves |g(tau)| at single gates against the plain EHF."""
    def __init__(self, Zp, taus, g, sig, nfine=10, gk_alpha=0.49):
        from invert_global import Medium
        self.Zp, self.taus, self.g, self.sig = Zp, taus, g, sig; self.n = g[:, 1:].size
        self.med = Medium('blood', gk_alpha=gk_alpha, zdata=float(Zp.max())); self.M = self.med.model('real'); self.M.nfine = nfine
        self.js = np.round(Zp / self.med.dz).astype(int) - 1; self.nev = 0

    def model(self, vfun):
        self.nev += 1
        return self.M.g1(self.js, vfun(self.med.zc), vfun(self.Zp), self.taus)[0]

    def resid_s(self, s, vfun): return ((self.model(vfun)[:, 1:] - self.g[:, 1:]) / self.sig[:, 1:]).ravel()

    def jac(self, B, c, h=20.0):
        r0 = self.resid_s(None, lambda z: B.phi(z) @ c); J = np.empty((len(r0), len(c)))
        for i in range(len(c)):
            cp = c.copy(); cp[i] += h; J[:, i] = (self.resid_s(None, lambda z: B.phi(z) @ cp) - r0) / h
        return J


def resid(blocks, B, c):
    s = B.P @ c; vf = lambda z: B.phi(z) @ c
    return np.concatenate([b.resid_s(s, vf) for b in blocks] + [B.R @ c])


def lm(blocks, B, c0, maxit=60, verbose=False):
    c = np.array(c0, float); r = resid(blocks, B, c); f = r @ r; mu = 1e-2; J = None
    for it in range(maxit):
        J = np.concatenate([b.jac(B, c) for b in blocks] + [B.R]); A = J.T @ J; gv = J.T @ r; ok = False; rel = 0.0
        for _ in range(10):
            cn = c - np.linalg.solve(A + mu * np.diag(np.diag(A) + 1e-30), gv); rn = resid(blocks, B, cn); fn = rn @ rn
            if fn < f: rel = (f - fn) / f; c, r, f = cn, rn, fn; mu = max(mu / 3, 1e-9); ok = True; break
            mu *= 4
        if verbose: print(f'      it {it}: chi2 {f:.2f}, mu {mu:.1e}', flush=True)
        if not ok or rel < 1e-8: break
    return c, f, J


def bands(z, e):
    return [(float(np.median(e[(z > lo) & (z < hi)])), float(np.sqrt(np.mean(e[(z > lo) & (z < hi)] ** 2)))) for lo, hi in BANDS]


def fmtb(b): return ' | '.join(f'{m:+.1f} ({r:.1f})' for m, r in b)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--profiles', nargs='+', default=['pois'])
    ap.add_argument('--backdrops', nargs='+', default=['matched'])
    ap.add_argument('--routes', nargs='+', default=['cte', 'ehf', 'deep'])
    ap.add_argument('--data', default='mc', choices=('mc', 'exact', 'noisy'))
    ap.add_argument('--basis', nargs='+', default=['param', 'spline'])
    ap.add_argument('--K', type=int, default=4)
    ap.add_argument('--dknot', type=float, default=200.0)
    ap.add_argument('--lam', type=float, default=1.0)
    ap.add_argument('--zmax', type=float, default=5500.0, help='deepest gate used (um); the MC ends at 6 mm and the smoothing of the deepest bins needs 0.35 mm beyond the bin')
    ap.add_argument('--zmin', type=float, default=100.0, help='shallowest moment gate of the route cte (um)')
    ap.add_argument('--zehf', type=float, default=300.0, help='route ehf: curves up to this depth, moments below (um)')
    ap.add_argument('--eps', type=float, default=0.01, help='relative model error of <Omega^2> in the weights')
    ap.add_argument('--sigfloor', type=float, default=0.005, help='floor of the noise of g in the EHF block')
    ap.add_argument('--nfine', type=int, default=10, help='EHF lateral grid (EHFfast nfine)')
    ap.add_argument('--NS', type=int, default=48, help='ordinates of the shallow kernel')
    ap.add_argument('--ND', type=int, default=32, help='ordinates of the deep kernel')
    ap.add_argument('--w', type=float, default=31.5)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--tag', default='')
    ap.add_argument('--out', default='results_cte')
    ap.add_argument('--verbose', action='store_true')
    ap.add_argument('--forward', action='store_true', help='only the model at the true profile against the data, per gate')
    ap.add_argument('--report', action='store_true')
    a = ap.parse_args()
    od = f'{a.out}/invert'; os.makedirs(od, exist_ok=True)

    if not a.report:
        from run_cte_beam import vprime
        zt = np.linspace(1.0, 1999.0, 1999)
        for pr in a.profiles:                                         # the profiles here against the shear rates of the solver
            dv = np.gradient(vtrue(zt, pr), zt); assert np.allclose(dv[2:-2], vprime(zt, pr)[2:-2], rtol=3e-3, atol=2e-2), pr
        gs = np.load(f'{a.out}/kernel/gates_shallow_N{a.NS}_w{a.w:g}.npz'); fd = f'{a.out}/kernel/gates_deep_N{a.ND}_w{a.w:g}.npz'
        gd = np.load(fd) if os.path.exists(fd) and a.zmax > gs['Z'][-1] else None
        if gd is None: print('no deep kernel (or zmax above it): gates of the thin slab only', flush=True)
        zf = np.linspace(0.0, DCH, 401)
        for pr in a.profiles:
            for bd in a.backdrops:
                if (pr, bd) not in MCF: print(f'no MC data for {pr} {bd}'); continue
                d = np.load(MCF[(pr, bd)], allow_pickle=True); taus = d['taus']; rng = np.random.default_rng(a.seed)
                st, _ = shear_coef(lambda z: vprime(z, pr)); vt = lambda z, pr=pr: vtrue(z, pr)
                # moment gates: thin slab (either backdrop), then the 2 mm slab
                parts = [(gs, 'matched900')] + ([(gd, f'{bd}2000')] if gd is not None else [])
                Z = np.concatenate([g['Z'] for g, _ in parts]); Kg = np.concatenate([g[f'{n}/K'] for g, n in parts]); G0 = np.concatenate([g[f'{n}/G0'] for g, n in parts])
                qe = [mc_moments(d, g['Z'], float(g['half']), float(g['T']), float(g['S'])) for g, _ in parts]
                q = np.concatenate([x[0] for x in qe]); eq = np.concatenate([x[1] for x in qe]); m = Z <= a.zmax + 1e-6
                Z, Kg, G0, q, eq = Z[m], Kg[m], G0[m], q[m], eq[m]; qm = quad(Kg, st) / G0
                if a.forward:
                    print(f'{pr} {bd}: model at the true profile / MC, per gate (MC error in %)')
                    for i in range(len(Z)): print(f'   {Z[i]:6.0f}  {qm[i] / q[i]:.4f}  ({100 * eq[i] / q[i]:.2f})')
                    continue
                if a.data != 'mc': q = qm * (1 + (rng.normal(size=len(q)) * eq / q if a.data == 'noisy' else 0.0))
                for route in a.routes:
                    blocks = []; z0 = a.zmin if route == 'cte' else a.zehf + 1e-6; mg = Z >= z0 - 1e-6
                    blocks.append(Moments(Z[mg], q[mg], eq[mg], Kg[mg], G0[mg], a.eps))
                    if route == 'ehf':
                        Zp = np.arange(25.0, a.zehf + 1e-6, 25.0); ii = np.array([int(np.argmin(abs(d['Z'] - z))) for z in Zp]); assert np.allclose(d['Z'][ii], Zp)
                        Ga = np.abs(d['G'][ii]); g = Ga / Ga[:, :1]; gg = np.abs(d['Ggroups'][:, ii]); gg = gg / gg[:, :, :1]
                        sg = np.sqrt((gg.std(0, ddof=1) / math.sqrt(len(gg))) ** 2 + a.sigfloor ** 2)
                        cb = Curves(Zp, taus, g, sg, nfine=a.nfine, gk_alpha=float(d['gk_alpha']))
                        if a.data != 'mc':
                            cb.g = cb.model(vt) + (rng.normal(size=g.shape) * gg.std(0, ddof=1) / math.sqrt(len(gg)) if a.data == 'noisy' else 0.0)
                        blocks.append(cb)
                    n = sum(b.n for b in blocks)
                    rt = np.concatenate([b.resid_s(st, vt) for b in blocks]); chit = float(rt @ rt)
                    for bk in a.basis:
                        seq = [Basis('param', K=K) for K in range(1, a.K + 1)] if bk == 'param' else [Basis('spline', dknot=a.dknot, lam=a.lam)]
                        c = None
                        for B in seq:
                            t0 = time.time()
                            # starts: skewed parabolas (1 - u^2)(1 - sk u), amplitude by a search, and the previous K's solution. The model is
                            # quadratic in the shear rate, so the misfit has several minima (the sign of v' can flip over part of the depth):
                            # each start is first fitted on the moments alone (no transport or EHF solves), the best one then on all blocks
                            st0 = [] if c is None else [np.r_[c, 0.0]]
                            for sk in ((0.0,) if B.npar == 1 else (0.0, 0.5, -0.5, 0.9, -0.9)):
                                c0, _ = B.project(lambda z, sk=sk: (1 - (2 * z / DCH - 1) ** 2) * (1 - sk * (2 * z / DCH - 1)))
                                amps = np.geomspace(300.0, 20000.0, 25); fa = [float((lambda r: r @ r)(resid(blocks[:1], B, x * c0))) for x in amps]
                                st0.append(amps[int(np.argmin(fa))] * c0)
                            fits0 = [lm(blocks[:1], B, x) for x in st0]; ib = int(np.argmin([x[1] for x in fits0])); nmin = len({round(math.log10(x[1] + 1e-12), 1) for x in fits0})
                            c, f, J = fits0[ib] if len(blocks) == 1 else lm(blocks, B, fits0[ib][0], verbose=a.verbose)
                            if (B.phi(zf) @ c)[(zf > 0) & (zf <= 300.0)].mean() < 0: c = -c     # the sign is free: v > 0 below the near wall
                            ve = B.phi(zf) @ c; e = 100 * (ve - vtrue(zf, pr)) / VMAX; bb = bands(zf, e)
                            cov = np.linalg.inv(J.T @ J); sv = np.sqrt(np.einsum('zi,ij,zj->z', B.phi(zf), cov, B.phi(zf)))
                            cp, perr = B.project(vt)
                            name = f'fit_{pr}_{bd}_{a.data}_{route}_{B.name}' + (f'_z{a.zmax:g}' if a.zmax != 5500 else '') + (f'_{a.tag}' if a.tag else '')
                            np.savez(f'{od}/{name}.npz', profile=pr, backdrop=bd, data=a.data, route=route, basis=B.name, z=zf, v_est=ve, v_true=vtrue(zf, pr), sig_v=sv, c=c,
                                     chi2=f, chi2_true=chit, n=n, npar=B.npar, start=ib, chi2_starts=np.array([x[1] for x in fits0]), bands=np.array(bb), proj_rms=perr, Zm=blocks[0].Z, q_data=blocks[0].q, q_fit=blocks[0].model(B.P @ c),
                                     q_true=blocks[0].model(st), sig_rel=2 * blocks[0].sig / np.sqrt(blocks[0].q), zmax=a.zmax, zehf=a.zehf, eps=a.eps, zmin=a.zmin,
                                     nmom=blocks[0].n, ncurve=(blocks[1].n if len(blocks) > 1 else 0), sec=time.time() - t0)
                            print(f'{pr:8s} {bd:7s} {a.data:5s} {route:4s} {B.name:6s} chi2/n {f / n:7.2f} (true {chit / n:7.2f}, n {n})  {fmtb(bb)}  | v_max {ve.max():.0f}  start {ib} of {len(st0)} ({nmin} minima)  {time.time() - t0:.0f} s', flush=True)

    if a.report:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fits = [dict(np.load(f, allow_pickle=True)) | {'file': os.path.basename(f)} for f in sorted(glob.glob(f'{od}/fit_*.npz'))]
        known = ('cte', 'ehf', 'deep'); PO = ['pois', 'skew0.8', 'skewexp', 'blunt3']
        def variant(f):                                               # the tag: what follows the basis name in the file name, without the gate range
            rest = str(f['file'])[:-4].split('_' + str(f['basis']), 1)[1].split('_')
            return '_'.join(t for t in rest if t and not (t[0] == 'z' and t[1:].replace('.', '').isdigit()))
        fits = [f for f in fits if variant(f).startswith(a.tag)]
        key = lambda f: (variant(f), -float(f['zmax']), known.index(str(f['route'])), str(f['basis'])[:1], int(f['npar']), str(f['backdrop']), PO.index(str(f['profile'])))
        out = ['# Fits of the flow profile: second moments against the correlation transfer\'s kernel, and the plain EHF at the shallowest gates (invert_cte.py --report)', '',
               'Errors: median (rms) of v_est - v_true in % of v_max per depth band. chi2 / n of the fit and of the true profile (same weights). Routes: cte = all gates '
               'by moments; ehf = whole curves against the plain EHF up to z_ehf, moments below; deep = moments below z_ehf only. Variant: the tag of the run '
               '(n32 / n48: ordinates of the shallow kernel; zehf, sf: join depth and noise floor of the EHF block; eps: model error in the weights; zmin: first moment gate).', '']
        for data in ('exact', 'noisy', 'mc'):
            sel = sorted([f for f in fits if str(f['data']) == data], key=key)
            if not sel: continue
            out += [f'## Data: {data}', '', '| variant | gates to (mm) | route | basis | profile | backdrop | n (moments + curve points) | chi2 / n | of the true profile | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 | formal sigma of v, median per band (% of v_max) |',
                    '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
            for f in sel:
                sg = ' / '.join(f"{100 * float(np.median(f['sig_v'][(f['z'] > lo) & (f['z'] < hi)])) / VMAX:.2f}" for lo, hi in BANDS)
                out.append(f"| {variant(f)} | {float(f['zmax']) / 1000:g} | {f['route']} | {f['basis']} | {f['profile']} | {f['backdrop']} | {int(f['nmom'])} + {int(f['ncurve'])} | {float(f['chi2']) / int(f['n']):.2f} | "
                           f"{float(f['chi2_true']) / int(f['n']):.2f} | " + fmtb([tuple(x) for x in f['bands']]) + f" | {sg} |")
            out.append('')
        # summary over the cases per data kind, variant, gate range, route and basis: mean |median| and mean rms per band, worst band, chi2
        mc = [f for f in fits if str(f['data']) == 'mc' and float(f['zmax']) == 5500 and variant(f) == a.tag]
        summ = ['## All cases: mean |median error| (mean rms) per band over the cases, in % of v_max', '',
                '| data | variant | gates to (mm) | route | basis | cases | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 | worst band median | chi2 / n of the fit, of the true profile (mean) |', '|---|---|---|---|---|---|---|---|---|---|---|---|']
        grp = {}
        for f in sorted(fits, key=lambda f: (('mc', 'exact', 'noisy').index(str(f['data'])),) + key(f)[:5]):
            grp.setdefault((str(f['data']), variant(f), float(f['zmax']), str(f['route']), str(f['basis'])), []).append(f)
        for (dat, var, zm, r, bname), ss in grp.items():
            if len(ss) < 2: continue
            bb = np.array([f['bands'] for f in ss]); wi = np.unravel_index(np.argmax(np.abs(bb[:, :, 0])), bb[:, :, 0].shape); w = ss[wi[0]]
            summ.append(f'| {dat} | {var} | {zm / 1000:g} | {r} | {bname} | {len(ss)} | ' + ' | '.join(f'{np.abs(bb[:, i, 0]).mean():.1f} ({bb[:, i, 1].mean():.1f})' for i in range(4))
                        + f" | {bb[wi[0], wi[1], 0]:+.1f} ({w['profile']}, {w['backdrop']}, band {wi[1] + 1}) | "
                        + f"{np.mean([float(f['chi2']) / int(f['n']) for f in ss]):.2f}, {np.mean([float(f['chi2_true']) / int(f['n']) for f in ss]):.2f} |")
        out = out[:4] + summ + [''] + out[4:]
        fo = f'{od}/tables' + (f'_{a.tag}' if a.tag else '') + '.md'
        open(fo, 'w', encoding='utf-8').write('\n'.join(out) + '\n'); print('\n'.join(summ))
        cases = sorted({(str(f['profile']), str(f['backdrop'])) for f in mc}, key=lambda x: (x[1], PO.index(x[0])))
        if cases:
            # the EHF route as first run (curves to 300 um, noise floor 0.005) and with a floor that covers its model error (to 200 um, 0.02)
            alt = [f for f in fits if str(f['data']) == 'mc' and float(f['zmax']) == 5500 and variant(f) == a.tag + 'zehf200sf02']
            ST = {'cte': ('#1b64be', '-', 'moments at all gates (CTE)'), 'ehf': ('#f47230', ':', 'EHF curves to 300 um (floor 0.005), moments below'),
                  'ehf2': ('#f47230', '-', 'EHF curves to 200 um (floor 0.02), moments below'), 'deep': ('#2a9d5c', '--', 'moments from 300 um down only')}
            PN = {'pois': 'Poiseuille', 'skew0.8': 'skew 0.8', 'skewexp': 'skewexp', 'blunt3': 'blunt3'}
            for bname, fn in (('spl200', 'invert_spline'), (f'K{a.K}', 'invert_param')):
                fig, ax = plt.subplots(4, 4, figsize=(17, 13.5), squeeze=False, sharex=True, gridspec_kw={'height_ratios': [1.25, 1, 1.25, 1]})
                for A in ax.ravel(): A.set_visible(False)
                for (pr, bd) in cases:
                    r0 = 0 if bd == 'matched' else 2; j = PO.index(pr); A, E = ax[r0, j], ax[r0 + 1, j]; A.set_visible(True); E.set_visible(True); first = True
                    for f, r in [(f, str(f['route'])) for f in sorted(mc, key=key)] + [(f, 'ehf2') for f in alt]:
                        if (str(f['profile']), str(f['backdrop'])) != (pr, bd) or str(f['basis']) != bname: continue
                        z = f['z'] / 1000; col, ls, nm = ST[r]
                        if first: A.plot(z, f['v_true'] / 1000, 'k-', lw=3.5, alpha=0.25, label='true'); first = False
                        A.plot(z, f['v_est'] / 1000, color=col, ls=ls, lw=1.8, label=nm)
                        if r in ('cte', 'ehf2'): E.fill_between(z, -100 * f['sig_v'] / VMAX, 100 * f['sig_v'] / VMAX, color=col, alpha=0.10, lw=0)
                        E.plot(z, 100 * (f['v_est'] - f['v_true']) / VMAX, color=col, ls=ls, lw=1.8)
                    A.set_title(f'{PN[pr]}, {bd} backdrop'); A.grid(alpha=0.3); E.grid(alpha=0.3); E.axhline(0, color='k', lw=0.6); E.set_ylim(-12, 12); E.set_xlabel('depth z (mm)'); E.tick_params(labelbottom=True)
                    if j == 0: A.set_ylabel('v (mm/s)'); E.set_ylabel('v_est - v_true (% of v_max)')
                    if (pr, bd) == cases[0]: A.legend(fontsize=7.5, frameon=False, loc='lower center')
                fig.tight_layout(); fig.savefig(f'{od}/{fn}' + (f'_{a.tag}' if a.tag else '') + '.png', dpi=120); plt.close(fig); print('saved', fn)
