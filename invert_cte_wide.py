"""Flow profile for any channel width from one kernel (CPU; Claude, 8 Dec 2026). Models doc section 12b.

One kernel of the second moment, computed for a blood slab of 3.5 mm on a depth basis that does not know the channel
(cte_kernel.py, sets wshallow: gates 100..850 um, and wide: gates 800..3300 um, used from 900 um; basis 'uni'), serves every channel
width D from 0.5 to 3 mm: the channel is a profile with v = 0 at 0 and D and v' = 0 beyond D. Gates above the far wall
do not see what lies below it; gates below the wall are those of blood at rest below the channel, used to D + `below`
(default 300 um) when the data have such a backdrop and to D - `margin` otherwise.

    python invert_cte_wide.py --stage forward [--cases ..]      kernel at the true profiles against the gated MC, per gate
    python invert_cte_wide.py --stage fit [--cases ..] [--lam 1] [--nk 20] [--below 300] [--Dfit ..] [--data mc exact]
    python invert_cte_wide.py --stage fit --cases syn:500:5000:pois:blood syn:3000:5000:skew0.5:none --data exact noisy
A case syn:D:v_max:profile:below has no MC: data are the kernel's own moments at that profile (exact), or these with the
relative noise per gate of the 2 mm Poiseuille MC with blood at rest below (noisy; mean and rms over --seeds seeds).
Errors: median (rms) of v_est - v_true in % of v_max per quarter of the channel.
"""
import os, sys, math, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
from cte_kernel import shear_basis, quad, bspl, BASES
from invert_cte import Moments, resid, lm, mc_moments

HI = BASES['uni'][0]
R1, R2 = 'results_mcG12/', 'results_mcG12_cases/'
# gated MC runs: file, channel width (um), v_max (um/s), profile, what lies below the channel ('none' or 'blood': blood at rest, 35 /mm)
MC = {'pois': (R1 + 'mcC_GX_blood_zg6000_cap15.npz', 2000.0, 5000.0, 'pois', 'none'),
      'skew0.8': (R2 + 'mcC_GX_blood_skew0.8_zg6000_cap15.npz', 2000.0, 5000.0, 'skew0.8', 'none'),
      'skewexp': (R2 + 'mcC_GX_blood_skewexp_zg6000_cap15.npz', 2000.0, 5000.0, 'skewexp', 'none'),
      'blunt3': (R2 + 'mcC_GX_blood_blunt3_zg6000_cap15.npz', 2000.0, 5000.0, 'blunt3', 'none'),
      'pois_static': (R2 + 'mcC_GX_blood_static_zg6000_cap15.npz', 2000.0, 5000.0, 'pois', 'blood'),
      'skewexp_static': (R2 + 'mcC_GX_blood_static_skewexp_zg6000_cap15.npz', 2000.0, 5000.0, 'skewexp', 'blood'),
      'blunt3_static': (R2 + 'mcC_GX_blood_static_blunt3_zg6000_cap15.npz', 2000.0, 5000.0, 'blunt3', 'blood'),
      'D1000v10': (R2 + 'mcC_GX_blood_D1000_v10_zg6000_cap15.npz', 1000.0, 10000.0, 'pois', 'none')}
# wrong-backdrop tests, by name only (not in the default list): data with another backdrop than the kernel's blood at rest of 35 /mm, fitted as if it were that
MCX = {'pois_static17.5': (R2 + 'mcC_GX_blood_static_musb17.5_zg6000_cap15.npz', 2000.0, 5000.0, 'pois', 'blood'),
       'pois_asblood': (R1 + 'mcC_GX_blood_zg6000_cap15.npz', 2000.0, 5000.0, 'pois', 'blood')}


def shape(x, prof):
    """Profile shape on x = z / D (formulas continued outside 0..1; not normalised)."""
    u = 2 * x - 1
    if prof == 'pois': return 1 - u * u
    if prof == 'blunt3': return 1 - np.abs(u) ** 3
    if prof == 'skewexp': return (1 - x) * (1 - np.exp(-x / 0.1))
    if prof.startswith('skew'): return (1 - u * u) * (1 - float(prof[4:]) * u)
    raise KeyError(prof)


def profile(D, V, prof):
    """v(z) and v'(z) (zero outside the channel) of a named profile with maximum V in a channel of width D."""
    nrm = float(shape(np.linspace(0.0, 1.0, 200001), prof).max()); f = lambda z: V * shape(np.asarray(z, float) / D, prof) / nrm
    v = lambda z: np.where((np.asarray(z) > 0) & (np.asarray(z) < D), f(z), 0.0)
    dv = lambda z, h=1e-3: np.where((np.asarray(z) >= 0) & (np.asarray(z) <= D), (f(np.asarray(z, float) + h) - f(np.asarray(z, float) - h)) / (2 * h), 0.0)
    return v, dv


def uni_coef(dv, nfine=70001):
    """Coefficients of a shear rate (function of z, zero beyond the wall) in the kernel's basis 'uni', by least squares."""
    z = np.linspace(0.0, HI, nfine); return np.linalg.lstsq(shear_basis(z, 'uni').T, dv(z), rcond=None)[0]


def load_kernel(out='results_cte', NS=48, NW=32, w=31.5, overlap=False):
    """Per-gate kernels of the two sets: list of dicts Z, K, G0, par = (half, T, S); overlap: keep the gates that both
    sets hold (800, 850 um) in both."""
    sets = []
    for st, N, grp in (('wshallow', NS, 'matched900'), ('wide', NW, 'matched3500')):
        f = f'{out}/kernel/gates_{st}_N{N}_w{w:g}.npz'
        if not os.path.exists(f): print('(no kernel file', f, ': set skipped)'); continue
        g = np.load(f); assert str(g['basis']) == 'uni'
        sets.append(dict(name=st, Z=g['Z'], K=g[grp + '/K'], G0=g[grp + '/G0'], par=(float(g['half']), float(g['T']), float(g['S']))))
    if len(sets) == 2 and not overlap:                                # the thin slab's gates first; the 3.5 mm slab from the next gate on
        m = sets[1]['Z'] > sets[0]['Z'][-1] + 1e-6
        for k in ('Z', 'K', 'G0'): sets[1][k] = sets[1][k][m]
    return sets


class WideBasis:
    """Spline of v' on [0, D] (nk intervals), v by integration with v(D) = 0 eliminated; P: coefficients of v' (zero
    beyond D) in the kernel's basis; penalty: second divided differences at the Greville abscissae (zero for a linear
    shear rate), weight as invert_cte_width.py."""
    def __init__(self, D, nk=10, lam=1.0):
        self.D = D; dk = D / nk; kin = np.arange(1, nk) * dk; nc = len(kin) + 4; self.npar = nc - 1
        wall = bspl(np.array([D]), kin, 0.0, D, deriv=-1)[:, 0]; Nsp = np.linalg.svd(wall[None, :])[2][1:].T
        self.phi = lambda z: (bspl(z, kin, 0.0, D, deriv=-1) * ((np.asarray(z) > 0) & (np.asarray(z) < D))[None, :]).T @ Nsp
        zp = np.linspace(0.0, HI, 70001); H = shear_basis(zp, 'uni').T
        dphi = (bspl(zp, kin, 0.0, D).T @ Nsp) * (zp <= D)[:, None]
        self.P = np.linalg.lstsq(H, dphi, rcond=None)[0]
        t = np.r_[[0.0] * 4, kin, [D] * 4]; xi = (t[1:nc + 1] + t[2:nc + 2] + t[3:nc + 3]) / 3; D2 = np.zeros((nc - 2, nc))
        for i in range(1, nc - 1):
            hl, hr = xi[i] - xi[i - 1], xi[i + 1] - xi[i]
            D2[i - 1, i - 1:i + 2] = 2 * dk * dk / (hl + hr) * np.array([1 / hl, -1 / hl - 1 / hr, 1 / hr])
        self.R = math.sqrt(lam) * (D2 @ Nsp) * (dk / 1000.0); self.name = f'spl{dk:g}'

    def project(self, vfun):
        z = np.linspace(0.0, self.D, 2001); A = self.phi(z); c = np.linalg.lstsq(A, vfun(z), rcond=None)[0]
        return c, float(np.sqrt(np.mean((A @ c - vfun(z)) ** 2)))


def fit(blk, B, D):
    """Multi-start (skewed parabolas, amplitude scan) Levenberg-Marquardt fit; sign fixed by v > 0 near the first wall."""
    st0 = []
    for sk in (0.0, 0.5, -0.5, 0.9, -0.9):
        c0, _ = B.project(lambda z, sk=sk: (1 - (2 * z / D - 1) ** 2) * (1 - sk * (2 * z / D - 1)))
        amps = np.geomspace(300.0, 40000.0, 29); fa = [float((lambda r: r @ r)(resid([blk], B, x * c0))) for x in amps]
        st0.append(amps[int(np.argmin(fa))] * c0)
    fits = [lm([blk], B, x) for x in st0]; ib = int(np.argmin([x[1] for x in fits]))
    c, f, J = fits[ib]; zf = np.linspace(0.0, D, 401)
    if (B.phi(zf) @ c)[(zf > 0) & (zf <= 0.15 * D)].mean() < 0: c = -c
    return c, f, ib, [x[1] for x in fits]


def gates_for(sets, d, D, below, margin, blw, zmin=100.0):
    """Gates used for a channel of width D: to D + blw with blood at rest below, to D - margin otherwise; data moments
    (when an MC file d is given) with each set's own smoothing and bins."""
    zhi = D + blw if below == 'blood' else D - margin; Z, K, G0, q, eq = [], [], [], [], []
    for s in sets:
        m = (s['Z'] >= zmin - 1e-6) & (s['Z'] <= zhi + 1e-6)
        if not m.any(): continue
        Z.append(s['Z'][m]); K.append(s['K'][m]); G0.append(s['G0'][m])
        if d is not None: a, b = mc_moments(d, s['Z'][m], *s['par']); q.append(a); eq.append(b)
    cat = np.concatenate
    return cat(Z), cat(K), cat(G0), (cat(q) if q else None), (cat(eq) if eq else None)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', default='forward'); ap.add_argument('--cases', nargs='+', default=list(MC))
    ap.add_argument('--data', nargs='+', default=['mc']); ap.add_argument('--lam', type=float, nargs='+', default=[1.0]); ap.add_argument('--nk', type=int, default=10)
    ap.add_argument('--below', type=float, default=300.0, help='gates used below the far wall when blood at rest lies there (um)')
    ap.add_argument('--margin', type=float, default=50.0, help='without such a backdrop the deepest gate centre is D - margin')
    ap.add_argument('--eps', type=float, default=0.01); ap.add_argument('--zmin', type=float, default=100.0)
    ap.add_argument('--Dfit', type=float, nargs='+', default=None, help='assumed widths in the fit, as offsets from the true one (um)')
    ap.add_argument('--NS', type=int, default=48); ap.add_argument('--NW', type=int, default=32); ap.add_argument('--w', type=float, default=31.5)
    ap.add_argument('--out', default='results_cte'); ap.add_argument('--tag', default=''); ap.add_argument('--seeds', type=int, default=20)
    a = ap.parse_args()
    os.makedirs(f'{a.out}/wide', exist_ok=True)
    sets = load_kernel(a.out, a.NS, a.NW, a.w); L = []
    def say(x=''): L.append(x); print(x, flush=True)

    def load(case):
        if case.startswith('syn:'):
            _, D, V, prof, below = case.split(':'); D, V = float(D), float(V); f = MC['pois_static'][0]
            return np.load(f if os.path.exists(f) else '../../../' + f, allow_pickle=True), D, V, prof, below
        f, D, V, prof, below = (MC[case] if case in MC else MCX[case]); d = np.load(f if os.path.exists(f) else '../../../' + f, allow_pickle=True); assert abs(float(d['Dch']) - D) < 1e-6
        return d, D, V, prof, below

    if a.stage == 'forward':
        say(f'# One kernel for any channel width: <Omega^2> at the true profile against the gated MC (invert_cte_wide.py --stage forward)\n')
        say(f'Kernel: ' + ', '.join(f"{s['name']} gates {s['Z'][0]:g}-{s['Z'][-1]:g} um" for s in sets) + f' (900 um slab N = {a.NS}; 3.5 mm slab N = {a.NW}), basis uni, w = {a.w:g} um. Entries: kernel / MC - 1 in % (MC standard error in %).')
        say('Gates below the far wall only where blood at rest lies there; without backdrop the gates stop 50 um above the wall.\n')
        show = [100, 150, 200, 300, 400, 500, 600, 750, 800, 900, 1000, 1200, 1500, 1800, 1950, 2000, 2050, 2100, 2200, 2300, 2500, 2800, 3100, 3300]
        say('| case | ' + ' | '.join(str(z) for z in show) + ' | mean abs, largest |'); say('|---' * (len(show) + 2) + '|')
        for case in a.cases:
            d, D, V, prof, below = load(case); Z, K, G0, q, eq = gates_for(sets, d, D, below, a.margin, HI, a.zmin)
            Z, K, G0, q, eq = (x[Z <= 3300.0 + 1e-6] for x in (Z, K, G0, q, eq))
            st = uni_coef(profile(D, V, prof)[1]); e = 100 * (quad(K, st) / G0 / q - 1)
            row = [(f'{e[np.argmin(abs(Z - z))]:+.2f} ({100 * (eq / q)[np.argmin(abs(Z - z))]:.2f})' if abs(Z - z).min() < 1e-6 else '') for z in show]
            say(f'| {case} | ' + ' | '.join(row) + f' | {np.abs(e).mean():.2f}, {np.abs(e).max():.2f} at {Z[np.argmax(np.abs(e))]:g} |')
            np.savez(f'{a.out}/wide/forward_{case}.npz', Z=Z, q_mc=q, eq=eq, q_model=quad(K, st) / G0)

        so = load_kernel(a.out, a.NS, a.NW, a.w, overlap=True)
        if len(so) == 2:
            zo = [z for z in so[0]['Z'] if abs(so[1]['Z'] - z).min() < 1e-6]
            say(f'\nGates held by both sets ({", ".join(f"{z:g}" for z in zo)} um): <Omega^2> of the 3.5 mm slab (N = {a.NW}, k to 0.08 /um, T = 16000) over that of the thin slab (N = {a.NS}, k to 0.16 /um, T = 8000), minus 1, in %.')
            say('The two differ in the tilt of the smoothing window too (0.9 against 1.9 um of depth), which the MC moments of each set include.\n')
            say('| case | ' + ' | '.join(f'{z:g}' for z in zo) + ' | the same against the MC: thin slab | 3.5 mm slab |'); say('|---' * (len(zo) + 3) + '|')
            for case in a.cases:
                d, D, V, prof, below = load(case)
                if D < zo[-1] + 100: continue
                st = uni_coef(profile(D, V, prof)[1]); qq = []; em = []
                for s in so:
                    i = [int(np.argmin(abs(s['Z'] - z))) for z in zo]; qm = quad(s['K'][i], st) / s['G0'][i]; qq.append(qm)
                    em.append(100 * (qm / mc_moments(d, s['Z'][i], *s['par'])[0] - 1))
                say(f'| {case} | ' + ' | '.join(f'{100 * (y / x - 1):+.2f}' for x, y in zip(*qq)) + ' | ' + ' / '.join(f'{x:+.2f}' for x in em[0]) + ' | ' + ' / '.join(f'{x:+.2f}' for x in em[1]) + ' |')

    if a.stage == 'fit':
        say(f'# Fits with the one kernel, channel width as an input (invert_cte_wide.py --stage fit)\n')
        say(f'Spline of v\' on [0, D] with {a.nk} knot intervals; gates from {a.zmin:g} um to D + {a.below:g} um (blood at rest below) or D - {a.margin:g} um (no backdrop); eps {a.eps:g}.')
        say('Errors: median (rms) of v_est - v_true in % of v_max per quarter of the channel.\n')
        say('| case | data | D_fit - D (um) | lam | gates | chi2 / n | of the true profile | 0-0.25 D | 0.25-0.5 D | 0.5-0.75 D | 0.75-1 D | v_max est / true |'); say('|---' * 12 + '|')
        for case in a.cases:
            d, D, V, prof, below = load(case); vt, dvt = profile(D, V, prof); st = uni_coef(dvt)
            zf = np.linspace(0.0, D, 401); qb = [(i * D / 4, (i + 1) * D / 4) for i in range(4)]
            def bands(e): return ' | '.join(f'{np.median(e[(zf > lo) & (zf < hi)]):+.1f} ({np.sqrt(np.mean(e[(zf > lo) & (zf < hi)] ** 2)):.1f})' for lo, hi in qb)
            for dk in a.data:
                for off in (a.Dfit or [0.0]):
                    Df = D + off; Z, K, G0, q, eq = gates_for(sets, d, Df, below, a.margin, a.below, a.zmin); qt = quad(K, st) / G0
                    assert dk in ('exact', 'noisy') or not case.startswith('syn:'), 'no MC for a synthetic case'
                    qd, ed = (q, eq) if dk == 'mc' else (qt, qt * eq / q)
                    for lam in a.lam:
                        if dk == 'noisy':
                            B = WideBasis(Df, a.nk, lam); E = []; F = []
                            for sd in range(a.seeds):
                                qn = qt * (1 + np.random.default_rng(sd).normal(size=len(Z)) * eq / q)
                                c, f, ib, fs = fit(Moments(Z, qn, qn * eq / q, K, G0, a.eps), B, Df); E.append(100 * (B.phi(zf) @ c - vt(zf)) / V); F.append(f / len(Z))
                            E = np.array(E)
                            say(f'| {case} | noisy, {a.seeds} seeds | {off:+g} | {lam:g} | {Z[0]:g}-{Z[-1]:g} ({len(Z)}) | {np.mean(F):.2f} | | ' + ' | '.join(f'{np.median(E.mean(0)[(zf > lo) & (zf < hi)]):+.1f} ({np.sqrt(np.mean(E[:, (zf > lo) & (zf < hi)] ** 2)):.1f})' for lo, hi in qb) + ' | |')
                            continue
                        B = WideBasis(Df, a.nk, lam); blk = Moments(Z, qd, ed, K, G0, a.eps); c, f, ib, fs = fit(blk, B, Df)
                        rt = blk.resid_s(st); zz = np.linspace(0.0, max(D, Df), 801); e = 100 * (B.phi(zf) @ c - vt(zf)) / V
                        say(f'| {case} | {dk} | {off:+g} | {lam:g} | {Z[0]:g}-{Z[-1]:g} ({len(Z)}) | {f / len(Z):.2f} | {float(rt @ rt) / len(Z):.2f} | {bands(e)} | {(B.phi(zz) @ c).max() / V:.3f} |')
                        np.savez(f'{a.out}/wide/fit_{case.replace(':', '_')}_{dk}_off{off:g}_lam{lam:g}{a.tag}.npz', z=zz, v_est=B.phi(zz) @ c, v_true=vt(zz), c=c, s=B.P @ c, Z=Z, q=qd, eq=ed, q_fit=quad(K, B.P @ c) / G0, q_true=qt, D=D, Dfit=Df)
    open(f'{a.out}/wide/{a.stage}{a.tag}.md', 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
