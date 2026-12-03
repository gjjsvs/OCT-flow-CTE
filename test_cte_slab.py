"""Checks of cte_slab.py (CPU, a few minutes; Claude, 3 Dec 2026). Log: results_cte/test_cte_slab.log.

1. Angular operator: P_m W Y_l^m = g_l Y_l^m; decorrelation coefficient of free walkers in uniform shear,
   Sum w a (1 - P_1 W)^-1 a = (4/15) / (1 - g_2) (the diffusing-wave shear result with l2 = 1 / (mu_s (1 - g_2))).
2. Path-length inversion on analytic transform pairs.
3. Isotropic scattering, semi-infinite, absorbing: reflectance 1 - sqrt(1 - w) H(1) (Chandrasekhar's H function,
   computed here from its integral equation and checked by its zeroth moment).
4. Conservation in a slab without absorption: reflected + transmitted (diffuse and unscattered) = 1.
5. Exactly two collisions (flights without scattering in the operator): G0, M2 and M4 against direct quadrature of the
   two-event integral with the phase accumulated on the one leg between the collisions, real and complex p.
6. All orders: total <Omega^2> and <Omega^4> of the detected light against a small Monte Carlo (same walk as
   results_modelD/checks/slab_doppler_mc.py), both detections (exit leg without / with phase), both backdrops.
Usage: python test_cte_slab.py [--quick]
"""
import sys, math, argparse, time
import numpy as np
from scipy.special import exp1
from phasefn import HG, _TH
from cte_slab import SlabCTE, legendre_moments, ylm, pgrid, to_path, K0

ap = argparse.ArgumentParser(); ap.add_argument('--quick', action='store_true'); arg = ap.parse_args()
t00 = time.time()


def say(*a):
    print(*a, flush=True)


def gauss(n, lo, hi):
    x, w = np.polynomial.legendre.leggauss(n)
    return lo + 0.5 * (hi - lo) * (x + 1), 0.5 * (hi - lo) * w


# ---------------------------------------------------------------------- 1
say('1. angular operator')
gl = legendre_moments(HG(0.9).pdf(_TH), 300)
say(f'   HG(0.9) moments against g^l: max error {abs(gl[:200] - 0.9 ** np.arange(200)).max():.1e}')
for N in (32, 64):
    M = SlabCTE(0.03, gl, N=N, D=100.0, dz=1.0)
    for m in (0, 1, 2):
        Y = ylm(m, M.L, M.mu); PW = M.kernel(m) * M.wt[None, :]
        err = [abs(PW @ Y[:, l - m] - M.gl[l] * Y[:, l - m]).max() / abs(Y[:, l - m]).max() for l in range(m, m + 12)]
        say(f'   N {N} m {m}: P W Y_l = g_l Y_l for l = m..m+11, max relative error {max(err):.1e}')
    PW = M.kernel(1) * M.wt[None, :]
    val = (M.wt * M.a) @ np.linalg.solve(np.eye(2 * N) - PW, M.a)
    say(f'   N {N}: Sum w a (1 - P_1 W)^-1 a / [(4/15) / (1 - g_2)] = {val / (4 / 15 / (1 - M.gl[2])):.8f}')

# ---------------------------------------------------------------------- 2
say('2. path-length inversion')
T, s = 24000.0, 40.0; p, win = pgrid(T, s); al = 1 / 800.0
l, F1 = to_path(1 / (p + al), win, T); _, F2 = to_path(1 / (p + al) ** 2, win, T)
for lv in (1000.0, 4000.0, 8000.0, 12000.0):
    i = np.argmin(abs(l - lv)); be = al + p[0].real; sm = math.exp(0.5 * (be * s) ** 2)   # the window smooths F exp(-sigma l)
    say(f'   l {l[i]:7.1f}: exp(-al l) {F1[i] / (math.exp(-al * l[i]) * sm):.8f}, '
        f'l exp(-al l) {F2[i] / ((l[i] - be * s * s) * math.exp(-al * l[i]) * sm):.8f} (ratio to the smoothed exact)')
say(f'   {len(p)} points on the Bromwich line, sigma {p[0].real:.2e} /um')

# ---------------------------------------------------------------------- 3
say('3. isotropic, semi-infinite, absorbing: reflectance against 1 - sqrt(1 - w) H(1)')
giso = np.zeros(400); giso[0] = 1.0


def hfun(w, n=400):
    x, wx = gauss(n, 0.0, 1.0); H = np.ones(n)
    for _ in range(2000):
        Hn = 1 / (math.sqrt(1 - w) + 0.5 * w * ((wx * x * H)[None, :] / (x[:, None] + x[None, :])).sum(1))
        if abs(Hn - H).max() < 1e-14: break
        H = Hn
    h1 = 1 / (math.sqrt(1 - w) + 0.5 * w * (wx * x * H / (1 + x)).sum())
    return h1, (wx * H).sum() / (2 / w * (1 - math.sqrt(1 - w)))


for w in (0.5, 0.9, 0.99, 0.999):
    h1, chk = hfun(w); ref = 1 - math.sqrt(1 - w) * h1; mus = 0.03; pa = mus * (1 - w) / w
    row = []
    for N in (16, 32, 64):
        M = SlabCTE(mus, giso, N=N, D=200.0, dz=2.0, bottom='static')
        row.append(M.moments(np.array([pa]), np.zeros(M.nz + 1), order=2)['G0'][0].real)
    say(f'   albedo {w}: H(1) {h1:.6f} (moment check {chk:.8f}), exact {ref:.7f}, N 16 / 32 / 64: '
        + ' / '.join(f'{r:.7f}' for r in row) + f'  (N 64: {row[-1] / ref - 1:+.1e})')

# ---------------------------------------------------------------------- 4
say('4. conservation, slab without absorption (p = 1e-9 /um): R + T_diffuse + T_unscattered')
for g in (0.0, 0.9, 0.96):
    glg = legendre_moments(HG(g).pdf(_TH), 300) if g > 0 else giso
    for N in (32, 64):
        M = SlabCTE(0.035, glg, N=N, D=300.0, dz=2.0)
        pp = np.array([1e-9 + 0j]); sy = M.modes(pp, 0); c = M.mus + pp
        qb = np.broadcast_to((M.mus * M.beam())[None, :, None], (1, 2 * N, 1))
        f0, _ = M.solve_exp(sy, qb, c[:, None])
        R = M.flux_top(f0)[0].real; Td = (f0[0, :N, -1] * M.wp * M.mup).sum().real; Tu = math.exp(-M.mus * M.D)
        Rx = (M.detect(sy, f0, None, c) + M.detect_beam(c))[0].real
        say(f'   g {g} N {N} (delta-M fraction {M.fdm:.1e}): R {R:.6f} + T_d {Td:.6f} + T_u {Tu:.6f} = {R + Td + Tu:.8f}; '
            f'R from the last collisions / R {Rx / R:.8f}')

# ---------------------------------------------------------------------- 5
say('5. exactly two collisions against direct quadrature (slab 100 um, mu_s 0.03 /um, Poiseuille 5 mm/s)')
D5, mus5, vmax = 100.0, 0.03, 5000.0
v5 = lambda z: vmax * (1 - (2 * z / D5 - 1) ** 2)
vp5 = lambda z: -4 * vmax * (2 * z / D5 - 1) / D5


def two_event(c, glp, nz=96, nm=96, nr=96, nmp=240):
    """G0 with two collisions, and M2, M4 of the leg between them, by quadrature (matched slab)."""
    lm = len(glp) - 1
    z1, wz = gauss(nz, 0.0, D5); xm, wm = gauss(nm, 0.0, 1.0); mu = np.r_[xm, -xm]; wmu = np.r_[wm, wm]
    t, wt_ = gauss(nmp, 0.0, 1.0); mp = t * t; wmp = 2 * t * wt_                 # exit cosines, mu' = t^2
    Ym = ylm(0, lm, mu); Y1 = ylm(0, lm, np.array([1.0]))[0]; Yp = ylm(0, lm, -mp)
    pb = (Ym * glp) @ Y1                                                         # beam -> mu
    pe = (Yp * glp) @ Ym.T                                                       # mu -> exit (nmp, 2 nm)
    iso = lm == 0
    out = np.zeros(3, complex)
    for i in range(nz):
        for j in range(2 * nm):
            rmax = (D5 - z1[i]) / mu[j] if mu[j] > 0 else z1[i] / -mu[j]
            r, wr = gauss(nr, 0.0, min(rmax, 60.0 / c.real)); z2 = z1[i] + mu[j] * r
            if iso:
                x = c * z2; ex = 0.5 * (np.exp(-x) - x * exp1(x))
            else:
                ex = (wmp[:, None] * pe[:, j][:, None] * np.exp(-c * z2[None, :] / mp[:, None])).sum(0)
            base = wz[i] * wmu[j] * mus5 * np.exp(-c * z1[i]) * pb[j] * (wr * mus5 * np.exp(-c * r) * ex)
            X2 = (1 - mu[j] ** 2) * (v5(z2) - v5(z1[i])) ** 2
            out += [base.sum(), (base * K0 ** 2 * 0.5 * X2).sum(), (base * K0 ** 4 * 0.375 * X2 ** 2).sum()]
    return out


def one_event(c, glp, nmp=400):
    lm = len(glp) - 1; t, wt_ = gauss(nmp, 0.0, 1.0); mp = t * t; wmp = 2 * t * wt_
    pb = (ylm(0, lm, -mp) * glp) @ ylm(0, lm, np.array([1.0]))[0]; k = c * (1 + 1 / mp)
    return mus5 * (wmp * pb * (-np.expm1(-k * D5)) / k).sum()


cases = [('isotropic', giso[:1], giso), ('HG 0.5', 0.5 ** np.arange(81), 0.5 ** np.arange(400))]
for name, glq, gls in cases:
    for pv in ((0.002 + 0j,) if arg.quick else (0.002 + 0j, 0.002 + 0.02j)):
        c = mus5 + pv; ref = two_event(c, glq, *((48, 48, 48, 120) if arg.quick else ())); r1 = one_event(c, glq)
        say(f'   {name}, p = {pv:.3g}: quadrature G0(1) {r1:.6e}, G0(2) {ref[0]:.6e}, M2(2) {ref[1]:.6e}, M4(2) {ref[2]:.6e}')
        for N, dz in ((32, 2.0), (64, 1.0), (128, 0.5)) if not arg.quick else ((32, 2.0), (64, 1.0)):
            M = SlabCTE(mus5, gls, N=N, D=D5, dz=dz, scatter=False, L=min(2 * N - 1, 80))
            o = M.moments(np.array([pv]), vp5(M.z))
            e = [abs(o['G0'][0] / r1 - 1), abs((o['G0x'][0] - r1) / ref[0] - 1), abs(o['M2x'][0] / ref[1] - 1),
                 abs(o['M4x'][0] / ref[2] - 1)]
            say(f'      N {N:3d} dz {dz}: |solver / quadrature - 1|: G0(1) {e[0]:.1e}, G0(2) {e[1]:.1e}, M2(2) {e[2]:.1e}, M4(2) {e[3]:.1e}')

# ---------------------------------------------------------------------- 6
say('6. all orders against a small Monte Carlo (slab 300 um, mu_s 0.03 /um, HG 0.8, Poiseuille, weights exp(-p l))')
D6, mus6, g6, p6 = 300.0, 0.03, 0.8, 0.001
v6 = lambda z: np.where((z > 0) & (z < D6), vmax * (1 - (2 * z / D6 - 1) ** 2), 0.0)
vp6 = lambda z: -4 * vmax * (2 * z / D6 - 1) / D6
pf = HG(g6); gl6 = legendre_moments(pf.pdf(_TH), 300)


def rotate(s, ct, ph):
    st = np.sqrt(np.clip(1 - ct * ct, 0, None)); ux, uy, uz = s.T
    den = np.sqrt(np.clip(1 - uz * uz, 1e-12, None))
    nx = st * (ux * uz * np.cos(ph) - uy * np.sin(ph)) / den + ux * ct
    ny = st * (uy * uz * np.cos(ph) + ux * np.sin(ph)) / den + uy * ct
    nz = -st * np.cos(ph) * den + uz * ct
    o = np.stack([nx, ny, nz], 1); return o / np.linalg.norm(o, axis=1, keepdims=True)


def mc(bottom, n, seed):
    """Sums over detected photons of w, w Om^2, w Om^4 (exit leg without phase: x; with: i), w = exp(-p l), and the
    sums of squares for the errors, in batches."""
    rs = np.random.RandomState(seed); tot = []
    for b0 in range(0, n, 100000):
        N = min(100000, n - b0)
        s = np.tile([math.sin(1e-3), 0.0, math.cos(1e-3)], (N, 1)); z = np.zeros(N); L = np.zeros(N); Om = np.zeros(N)
        alive = np.ones(N, bool); acc = np.zeros(5)                   # tilt 1e-3: rotate() needs s_z < 1
        ell = -np.log1p(-rs.random_sample(N)) / mus6; z += ell * s[:, 2]; L += ell
        if bottom == 'matched': alive &= z <= D6
        while alive.any():
            k = np.nonzero(alive)[0]
            s[k] = rotate(s[k], pf.sample_ct(rs, len(k), np), 2 * math.pi * rs.random_sample(len(k)))
            ell = -np.log1p(-rs.random_sample(len(k))) / mus6
            z0 = z[k]; z1 = z0 + ell * s[k, 2]; out = z1 < 0
            lt = np.where(out, z0 / np.maximum(-s[k, 2], 1e-12), ell); L[k] += lt
            ex = k[out]
            if len(ex):
                w = np.exp(-p6 * L[ex]); ox = Om[ex]; oi = ox + K0 * s[ex, 0] * v6(z0[out])
                acc += [w.sum(), (w * ox ** 2).sum(), (w * ox ** 4).sum(), (w * oi ** 2).sum(), (w * oi ** 4).sum()]
            Om[k] = np.where(out, Om[k], Om[k] - K0 * s[k, 0] * (v6(z1) - v6(z0))); z[k] = z1
            alive[k] = ~out & (L[k] < 40000.0) & ((z1 <= D6) if bottom == 'matched' else True)
        tot.append(acc / N)
    tot = np.array(tot); return tot.mean(0), tot.std(0, ddof=1) / math.sqrt(len(tot))


nmc = 200000 if arg.quick else 1000000
for bottom in ('matched', 'static'):
    m, e = mc(bottom, nmc, 5 if bottom == 'matched' else 6)
    say(f'   {bottom}: MC ({nmc} photons) G0 {m[0]:.5f} +- {e[0]:.5f}; M2x {m[1]:.4e} +- {e[1] / m[1] * 100:.2f} %, '
        f'M4x {m[2]:.4e} +- {e[2] / m[2] * 100:.2f} %, M2i {m[3]:.4e} +- {e[3] / m[3] * 100:.2f} %, M4i {m[4]:.4e} +- {e[4] / m[4] * 100:.2f} %')
    for N, dz in ((32, 4.0), (64, 2.0)) if arg.quick else ((32, 4.0), (64, 2.0), (96, 1.0)):
        M = SlabCTE(mus6, gl6, N=N, D=D6, dz=dz, bottom=bottom)
        o = M.moments(np.array([p6 + 0j]), vp6(M.z))
        r = [o[k][0].real / m[i] for i, k in enumerate(('G0', 'M2x', 'M4x', 'M2i', 'M4i'))]
        say(f'      N {N:3d} dz {dz}: solver / MC: G0 {r[0]:.5f}, M2x {r[1]:.4f}, M4x {r[2]:.4f}, M2i {r[3]:.4f}, M4i {r[4]:.4f}; '
            f'G0x / G0 {o["G0x"][0].real / o["G0"][0].real:.6f}, imaginary parts {max(abs(o[k][0].imag / o[k][0].real) for k in o):.1e}')
say(f'done in {time.time() - t00:.0f} s')
