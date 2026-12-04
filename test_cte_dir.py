"""Checks of the detection resolved in the exit direction of cte_slab.py (moments(muo=..), detect_dir; CPU, a few
minutes; Claude, 4 Dec 2026). Log: results_cte/test_cte_dir.log.

9.  Identities at the ordinates: Sum_up w detect_dir(mu_up) = detect (G0, M2, M4), and for the light itself the
    last-collision integral per direction against the solver's own radiance at the top, mu f_0(z = 0, -mu).
    The truncated Legendre series of the phase function at single backward angles against the exact one (blood):
    why the backward scattering into single directions takes the exact phase function (moments(pdf=..), rows_dir).
    Where the series has converged (HG 0.8) the two give the same.
10. Exit cones about the normal against a small Monte Carlo (the walk of test 6 of test_cte_slab.py with tallies for
    the photons leaving with direction cosine above 0.9 and 0.98): G0, <Omega^2>, <Omega^4> of the cone from
    detect_dir at Gauss nodes between the cone's edge and the normal.
11. Exit along the normal (muo = 1): continuity from muo < 1 and convergence with the number of ordinates.
Usage: python test_cte_dir.py [--quick]
"""
import sys, math, argparse, time
import numpy as np
from phasefn import HG, GK, _TH
from cte_slab import SlabCTE, legendre_moments, phase_mu, ylm, K0

ap = argparse.ArgumentParser(); ap.add_argument('--quick', action='store_true'); arg = ap.parse_args()
t00 = time.time(); vmax = 5000.0


def say(*a):
    print(*a, flush=True)


def gauss(n, lo, hi):
    x, w = np.polynomial.legendre.leggauss(n)
    return lo + 0.5 * (hi - lo) * (x + 1), 0.5 * (hi - lo) * w


D6, mus6, g6, p6 = 300.0, 0.03, 0.8, 0.001
v6 = lambda z: np.where((z > 0) & (z < D6), vmax * (1 - (2 * z / D6 - 1) ** 2), 0.0)
vp6 = lambda z: -4 * vmax * (2 * z / D6 - 1) / D6
pf = HG(g6); pdf6 = pf.pdf(_TH); gl6 = legendre_moments(pdf6, 300)

# ---------------------------------------------------------------------- 9
say('9. identities at the ordinates (slab 300 um, mu_s 0.03 /um, HG 0.8, Poiseuille)')
pp = np.array([p6 + 0j, p6 + 0.004j])
for bottom in ('matched', 'static'):
    for N in (32, 64):
        M = SlabCTE(mus6, gl6, N=N, D=D6, dz=2.0, bottom=bottom)
        o = M.moments(pp, vp6(M.z), muo=M.mup, fields=True)
        e = [abs((o[k + 'd'] * M.wp[None, :]).sum(1) / o[k + 'x'] - 1).max() for k in ('G0', 'M2', 'M4')]
        r = abs(o['G0d'] / (M.mup[None, :] * o['f0'][:, N:, 0]) - 1); hi = M.mup > 0.5
        ox = M.moments(pp, vp6(M.z), muo=M.mup, pdf=pdf6)
        ee = max(abs(ox[k] / o[k] - 1).max() for k in ('G0d', 'M2d', 'M4d'))
        say(f'   {bottom} N {N}: |Sum w detect_dir / detect - 1|: G0 {e[0]:.1e}, M2 {e[1]:.1e}, M4 {e[2]:.1e}; '
            f'|G0d / (mu f_0(0, -mu)) - 1|: ordinates with cosine above 0.5 {r[:, hi].max():.1e}, all {r.max():.1e}; '
            f'exact backward phase function against the series: {ee:.1e}')
say('   (static: the last-collision integral of the light itself neglects first collisions of the beam below D,'
    f' exp(-mu_s D) = {math.exp(-mus6 * D6):.1e} here; the moments have no such term)')
pfb = GK.matched(0.49, 0.96); pdfb = pfb.pdf(_TH); glb = legendre_moments(pdfb, 300)
say('   blood (GK alpha 0.49, g 0.96): truncated series of the phase function / exact, at the backward cosines -1, -0.999, -0.99, -0.9')
mub = np.array([1.0, 0.999, 0.99, 0.9]); ex = phase_mu(pdfb, -mub)
for N in (32, 64, 96, 128):
    L = 2 * N - 1; f = glb[L + 1]; g = (glb[:L + 1] - f) / (1 - f)
    ser = (ylm(0, L, -mub) * g) @ ylm(0, L, np.array([1.0]))[0]
    say(f'      N {N:3d} (delta-M fraction {f:.1e}): ' + '  '.join(f'{x:.4f}' for x in ser / (ex / (1 - f))))


# ---------------------------------------------------------------------- 10
def rotate(s, ct, ph):
    st = np.sqrt(np.clip(1 - ct * ct, 0, None)); ux, uy, uz = s.T
    den = np.sqrt(np.clip(1 - uz * uz, 1e-12, None))
    nx = st * (ux * uz * np.cos(ph) - uy * np.sin(ph)) / den + ux * ct
    ny = st * (uy * uz * np.cos(ph) + ux * np.sin(ph)) / den + uy * ct
    nz = -st * np.cos(ph) * den + uz * ct
    o = np.stack([nx, ny, nz], 1); return o / np.linalg.norm(o, axis=1, keepdims=True)


CONES = (0.0, 0.9, 0.98)                                              # 0: all exit directions


def mc(bottom, n, seed):
    """Per cone: sums over detected photons of w, w Om^2, w Om^4 (exit leg without phase), w = exp(-p l), per incident
    photon; mean and standard error over batches. The walk of test 6 of test_cte_slab.py."""
    rs = np.random.RandomState(seed); tot = []
    for b0 in range(0, n, 100000):
        N = min(100000, n - b0)
        s = np.tile([math.sin(1e-3), 0.0, math.cos(1e-3)], (N, 1)); z = np.zeros(N); L = np.zeros(N); Om = np.zeros(N)
        alive = np.ones(N, bool); acc = np.zeros((len(CONES), 3))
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
                w = np.exp(-p6 * L[ex]); ox = Om[ex]; mo = -s[ex, 2]
                for ic, mc_ in enumerate(CONES):
                    c = mo > mc_; acc[ic] += [w[c].sum(), (w[c] * ox[c] ** 2).sum(), (w[c] * ox[c] ** 4).sum()]
            Om[k] = np.where(out, Om[k], Om[k] - K0 * s[k, 0] * (v6(z1) - v6(z0))); z[k] = z1
            alive[k] = ~out & (L[k] < 40000.0) & ((z1 <= D6) if bottom == 'matched' else True)
        tot.append(acc / N)
    tot = np.array(tot); return tot.mean(0), tot.std(0, ddof=1) / math.sqrt(len(tot))


say('10. exit cones against a small Monte Carlo (same slab; weights exp(-p l), p = 0.001 /um)')
nmc = 500000 if arg.quick else 4000000
for bottom in ('matched', 'static'):
    m, e = mc(bottom, nmc, 15 if bottom == 'matched' else 16)
    for ic, mc_ in enumerate(CONES):
        say(f'   {bottom}, direction cosine > {mc_}: MC ({nmc} photons) G0 {m[ic, 0]:.5f} +- {e[ic, 0] / m[ic, 0] * 100:.2f} %, '
            f'M2 {m[ic, 1]:.4e} +- {e[ic, 1] / m[ic, 1] * 100:.2f} %, M4 {m[ic, 2]:.4e} +- {e[ic, 2] / m[ic, 2] * 100:.2f} %')
    for N, dz in ((32, 4.0), (64, 2.0)):
        M = SlabCTE(mus6, gl6, N=N, D=D6, dz=dz, bottom=bottom)
        nodes = [gauss(12, mc_, 1.0) for mc_ in CONES]
        muo = np.concatenate([x for x, _ in nodes] + [[1.0]])
        o = M.moments(np.array([p6 + 0j]), vp6(M.z), muo=muo, pdf=pdf6)
        for ic, mc_ in enumerate(CONES):
            sl = slice(12 * ic, 12 * ic + 12); w = nodes[ic][1]
            r = [(o[k][0, sl].real * w).sum() / m[ic, i] for i, k in enumerate(('G0d', 'M2d', 'M4d'))]
            say(f'      N {N:3d} dz {dz}, cosine > {mc_}: solver / MC: G0 {r[0]:.4f}, M2 {r[1]:.4f}, M4 {r[2]:.4f}'
                f'  (deviation in standard errors: {(r[0] - 1) * m[ic, 0] / e[ic, 0]:+.1f}, {(r[1] - 1) * m[ic, 1] / e[ic, 1]:+.1f}, {(r[2] - 1) * m[ic, 2] / e[ic, 2]:+.1f})')
        q = [(o['M2d'][0, sl].real * nodes[ic][1]).sum() / (o['G0d'][0, sl].real * nodes[ic][1]).sum()
             for ic, sl in enumerate(slice(12 * i, 12 * i + 12) for i in range(len(CONES)))]
        say(f'      N {N:3d}: <Omega^2> of the cones {q[0]:.4e}, {q[1]:.4e}, {q[2]:.4e}; along the normal {o["M2d"][0, -1].real / o["G0d"][0, -1].real:.4e} (rad/s)^2')

# ---------------------------------------------------------------------- 11
say('11. exit along the normal')
M = SlabCTE(mus6, gl6, N=64, D=D6, dz=2.0)
muo = np.array([1.0, 1 - 1e-6, 1 - 1e-4, 0.999, 0.99])
o = M.moments(pp, vp6(M.z), muo=muo, pdf=pdf6)
for k in ('G0d', 'M2d', 'M4d'):
    say(f'   HG slab, {k}(muo) / {k}(1) - 1 at muo = 1 - 1e-6, 1 - 1e-4, 0.999, 0.99: '
        + '  '.join(f'{abs(x):.1e}' for x in (o[k][0, 1:] / o[k][0, 0] - 1)))
say('   blood slab (mu_s 35/mm, 2 mm Poiseuille, 5 mm/s, matched), p = 3.75e-4 + i k 1.96e-4 /um, k = 0, 20, 100: the values at muo = 1')
Db = 2000.0; vpb = lambda z: -4 * vmax * (2 * z / Db - 1) / Db
pb = 12 / 32000.0 + 1j * 2 * math.pi / 32000.0 * np.array([0, 20, 100]); ref = None
for N in (32, 48) if arg.quick else (32, 48, 64, 96):
    M = SlabCTE(0.035, glb, N=N, D=Db, dz=10.0)
    o = M.moments(pb, vpb(M.z), muo=np.array([1.0]), pdf=pdfb)
    val = np.array([o['G0d'][:, 0], o['M2d'][:, 0] / o['G0d'][:, 0], o['M4d'][:, 0] / o['G0d'][:, 0]])
    say(f'      N {N:3d}: G0d ' + ' '.join(f'{abs(x):.5e}' for x in val[0]) + ';  |M2d / G0d| ' + ' '.join(f'{abs(x):.5e}' for x in val[1])
        + ('' if ref is None else ';  change from the previous N: G0d ' + ' '.join(f'{abs(x):.1e}' for x in (val[0] / ref[0] - 1))
           + ', M2d / G0d ' + ' '.join(f'{abs(x):.1e}' for x in (val[1] / ref[1] - 1)) + ', M4d / G0d ' + ' '.join(f'{abs(x):.1e}' for x in (val[2] / ref[2] - 1))))
    ref = val
say(f'done in {time.time() - t00:.0f} s')
