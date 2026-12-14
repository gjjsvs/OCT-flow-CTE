"""Model R (deterministic): thin vessel above a static plane, second moments plus the double-passage rule.

Same geometry and parameters as retina_field.py (Claude, 7 Dec 2026). For a Gaussian phase screen phi = sigma(x) psi(r)
with correlation b, the coherent field and the second moment at the plane (distance h below the screen) are

    c(rho)          = P_h[ U_i exp(-sigma^2 / 2) ](rho)
    Gamma(rho; d)   = sum_n (1/n!) IFT{ FT[ |f_n|^2 ](kappa) * b(d y - h kappa / k)^n },
    f_n             = P_h[ U_i sigma^n exp(-sigma^2 / 2) ]

(P_h = paraxial propagation over h; expansion of exp(sigma_1 sigma_2 b) in powers, each power of b written as a
superposition of tilts, and a tilt shifts the propagated beam by h q / k). At h = 0 this is |U_i|^2 exp(-sigma^2 (1 - b(d))),
the EHF's Markov factor. The static plane's signal follows from the circular Gaussian double-passage rule

    G(d) = int [ 2 Gamma(rho; d)^2 - |c(rho)|^4 ] d^2rho           (shared paths)
    G_EHF(d) = int Gamma(rho; d)^2 d^2rho                           (independent legs)

Kernel gk (Gegenbauer phase function cut at theta_c, retina_kernel.py): the screen has phase variance f_in sigma^2
and the radial b of retina_kernel; the scattering beyond theta_c is loss, in exp(-sigma^2 / 2) with the full sigma^2.
Discrete cells (retina_field.py --screen rbc) enter as the continuum with the cells' own kernel and the same scattering
per um of vessel: mus = lam sigma_s / (pi a^2).

Static tissue (14 Dec 2026; retina_field.py --tis-*): statistically uniform static screens i with phase variance s_i^2
and correlation b_t, the same in both acquisitions. Write Gamma0[x'] and c0[x'] for the vessel-only quantities above
with the vessel at x' from the beam axis, and tau for the sum of s_i^2 over a layer.

  Below the vessel (screens at z_i < h): they multiply the second moment in kappa space,
      FT Gamma(kappa) = M_B(kappa) FT Gamma0(kappa),   M_B = exp(-sum_i s_i^2 [1 - b_t(kappa (h - z_i) / k)]),
      c = exp(-tau_B / 2) c0.
  Above the vessel (screens at zeta_i above it): each scattering there tilts the beam by q and shifts it by q zeta / k
  at the vessel, so the vessel sees an incoherent mixture of shifted, tilted beams. A beam shifted by s meets the vessel
  at x_v - s_x, and its light lands displaced by Delta = s + q h / k on the plane:
      FT Gamma(kappa) = M_B(kappa) [ exp(-tau_A) FT Gamma0[x_v] + sum_j w_j(kappa) FT Gamma0[x_v - s_j] ],
      w_j(kappa) = int over the bin of s_j of  int dkappa' / (2 pi) exp(i kappa' s) M_A_sc(kappa + kappa' x, -kappa h / k),
      M_A(kappa, rho_d) = exp(-sum_i s_i^2 [1 - b_t(rho_d - kappa zeta_i / k)]),  M_A_sc = M_A - exp(-tau_A),
      c = exp(-(tau_A + tau_B) / 2) c0[x_v].
  The shift bins s_j = j ds (--ds); Gamma0 is taken at the bin centre. Offsets at which the vessel is outside the beam
  use the free beam |P_h U_i|^2. Gamma0[-x'] is the mirror image of Gamma0[x'].
  Non-circular term (G_pi in the output; G_rule stays the circular rule): a static screen at distance z from the plane
  leaves Pi = <U^2> = c^2 exp(-s_i^2 beta(z)), beta(z) = <exp(-i q^2 z / k)> over the screen's angular spectrum
  (beta = 1 at z = 0, where the screen is a pure phase factor on U; beta -> 0 beyond the Fresnel distance of its
  correlation length), so G_pi = int [2 Gamma^2 + |Pi|^2 - 2 |c|^4] = G_rule - (1 - exp(-2 sum_i s_i^2 Re beta_i)) int |c|^4.

    python retina_model_r.py --like results_retina/field_cap_gauss --out results_retina/modelr_cap_gauss
"""
import argparse, json, math, os, time
import numpy as np
import scipy.fft as sfft

p = argparse.ArgumentParser()
p.add_argument('--like', required=True, help='retina_field.py output (without .npz): take its parameters, compare with it')
p.add_argument('--out', required=True)
p.add_argument('--workers', type=int, default=2)
p.add_argument('--dmin', type=float, default=12.0, help='P = mean of 1 - |g| over d >= dmin (um)')
p.add_argument('--ds', type=float, default=1.0, help='static layer above: width of the beam-shift bins (um); x_v must be multiples of it')
p.add_argument('--ns', type=int, default=0, help='static layer above: number of shift bins (0 = automatic)')
p.add_argument('--near', type=float, default=2.7, help='static layer above: the vessel counts as outside the beam beyond a + near * w (w = beam radius at the vessel)')
p.add_argument('--xv', type=float, nargs='+', default=None, help='beam offsets (um; default: those of the field run)')
p.add_argument('--gpu', action='store_true', help='CuPy on the GPU (double precision)')
a = p.parse_args()
R = np.load(a.like + '.npz', allow_pickle=True)
A = json.loads(str(R['args']))
if a.gpu:
    import cupy as xp
    fft2 = lambda U: xp.fft.fft2(U, axes=(-2, -1))
    ifft2 = lambda U: xp.fft.ifft2(U, axes=(-2, -1))
    asnp = lambda v: xp.asnumpy(v)
else:
    xp = np
    fft2 = lambda U: sfft.fft2(U, workers=a.workers)
    ifft2 = lambda U: sfft.ifft2(U, workers=a.workers)
    asnp = lambda v: v

k = 2 * math.pi * A['n'] / A['lam0']
N, dx = A['N'], A['dx']
L = N * dx; dA = dx * dx
x = (np.arange(N) - N / 2) * dx
X, Y = np.meshgrid(x, x, indexing='ij')
q = 2 * math.pi * np.fft.fftfreq(N, dx)
QX, QY = np.meshgrid(q, q, indexing='ij')
Q2 = QX ** 2 + QY ** 2
D, H = R['d'], R['h']
XV = R['xv'] if a.xv is None else np.array(a.xv, float)
rho0 = 2 / (k * math.sqrt(2 * (1 - A['g'])))

Ui = np.fft.ifft2(np.fft.fft2(np.exp(-(X ** 2 + Y ** 2) / A['w0'] ** 2)) * np.exp(1j * Q2 * A['zf'] / (2 * k)))
Ui /= math.sqrt((np.abs(Ui) ** 2).sum() * dA)

# kernel b(v): Gaussian-Born, or the cells' normalised autocorrelation (tabulated on the grid, bilinear interpolation)
fcell = np.exp(1j * A['phi0'] * np.exp(-(np.sqrt(X ** 2 + Y ** 2) / A['s']) ** A['m'])) - 1
sig_s = float((np.abs(fcell) ** 2).sum() * dA)
use_cell = A['screen'] == 'rbc' or A['kernel'] == 'cell'
use_gk = A['screen'] == 'gauss' and A['kernel'] == 'gk'
fin = 1.0                    # gk: fraction of mus within theta_c (the screen); the rest is loss (retina_kernel.py)
if use_cell:
    Bt = np.real(np.fft.fftshift(np.fft.ifft2(np.abs(np.fft.fft2(fcell)) ** 2))); Bt /= Bt.max()   # centred at index N/2
    Bt = xp.asarray(Bt)
if use_gk:
    from retina_kernel import gk_screen
    GKs = gk_screen(A['alpha'], A['g'], k, A['thc'])
    fin = GKs['fin']
    gk_rho, gk_b = xp.asarray(GKs['rho']), xp.asarray(GKs['b'])
    print(f"{GKs['pf'].name}, cut {A['thc']:g} deg: f_in {fin:.4f}", flush=True)


def bfun(vx, vy):
    if use_gk:
        return xp.interp(xp.sqrt(vx ** 2 + vy ** 2), gk_rho, gk_b, right=0.0)
    if not use_cell:
        return xp.exp(-(vx ** 2 + vy ** 2) / rho0 ** 2)
    fx = vx / dx + N / 2; fy = vy / dx + N / 2
    i0 = xp.floor(fx).astype(int); j0 = xp.floor(fy).astype(int); tx = fx - i0; ty = fy - j0
    out = xp.zeros_like(vx)
    ok = (i0 >= 0) & (j0 >= 0) & (i0 < N - 1) & (j0 < N - 1)
    i0, j0, tx, ty = i0[ok], j0[ok], tx[ok], ty[ok]
    out[ok] = ((1 - tx) * (1 - ty) * Bt[i0, j0] + tx * (1 - ty) * Bt[i0 + 1, j0]
               + (1 - tx) * ty * Bt[i0, j0 + 1] + tx * ty * Bt[i0 + 1, j0 + 1])
    return out


# static tissue (same screens as retina_field.py)
tisA = A.get('tis_mus_a', 0) > 0 and A.get('tis_ta', 0) > 0
tisB = A.get('tis_mus_b', 0) > 0 and H.max() > 0
if tisA or tisB:
    from retina_kernel import gk_screen, tissue_layout
    GKt = gk_screen(A['tis_alpha'], A['tis_g'], k, A['tis_thc'])
    fin_t = GKt['fin']
    t_rho, t_b = xp.asarray(GKt['rho']), xp.asarray(GKt['b'])
    bt = lambda r: xp.interp(r, t_rho, t_b, right=0.0)
    (zetaA, tzA), (zB, tzB) = tissue_layout(H, A['tis_ta'] if tisA else 0.0, A['tis_dz'])
    s2A = A['tis_mus_a'] * 1e-3 * fin_t * tzA
    s2B = A['tis_mus_b'] * 1e-3 * fin_t * tzB if tisB else np.zeros(0)
    if not tisB:
        zB = np.zeros(0)
    tauA = float(s2A.sum())
    from phasefn import _TH
    _tz = getattr(np, 'trapezoid', None) or getattr(np, 'trapz')
    _th = _TH[_TH <= math.radians(A['tis_thc'])]; _w = GKt['pf'].pdf(_th) * np.sin(_th)
    rebeta = lambda z: float(_tz(_w * np.cos(k * z * np.sin(_th) ** 2), _th) / _tz(_w, _th))
    print(f"tissue {GKt['pf'].name}, cut {A['tis_thc']:g} deg: f_in {fin_t:.4f}; above {len(s2A)} screens (tau {tauA:.3f}), "
          f"below {len(s2B)} screens (tau {float(s2B.sum()):.3f} to h = {H.max():g} um)", flush=True)

mus = A['mus'] if A['screen'] == 'gauss' else A['lam'] * sig_s / (math.pi * A['a'] ** 2) * 1e3
print(f"model R like {os.path.basename(a.like)}: screen {A['screen']}, kernel {'cell' if use_cell else 'gauss'}, "
      f"mus {mus:.1f}/mm, a {A['a']:g} um", flush=True)
t0 = time.time()
nh, nd = len(H), len(D)
Ui_d = xp.asarray(Ui); X_d = xp.asarray(X); Q2_d = xp.asarray(Q2); QX_d = xp.asarray(QX); QY_d = xp.asarray(QY)
prop = lambda U, z: ifft2(fft2(U) * xp.exp(-1j * Q2_d * z / (2 * k)))


def gamma0(xv, h, Bd):
    """Vessel only, at xv from the beam axis: FT over rho of Gamma0(rho; d) for all d (nd, N, N), and c0 (N, N)."""
    ell = 2 * xp.sqrt(xp.clip(A['a'] ** 2 - (X_d - xv) ** 2, 0, None)); s2 = mus * 1e-3 * ell
    An = Ui_d * xp.exp(-s2 / 2)                     # extinction by all of mus (screen and loss beyond theta_c)
    s2 = fin * s2                                   # phase variance of the screen (fin = 1 except for gk)
    s2max = float(s2.max()); nmax = int(math.ceil(s2max + 8 * math.sqrt(s2max) + 10))
    Bp = xp.ones_like(Bd)
    acc = xp.zeros((nd, N, N), complex)
    An_n = An.copy(); fact = 1.0
    for n in range(nmax + 1):
        if n > 0:
            An_n = An_n * xp.sqrt(s2); fact *= n; Bp *= Bd
        f = prop(An_n, h)
        if n == 0:
            c = f
        acc += fft2(xp.abs(f) ** 2)[None] * Bp / fact
    return acc, c, nmax


mirror = (-np.arange(N)) % N                        # kappa_x -> -kappa_x (and x -> -x) on the grid
if tisA:
    ds = a.ds
    assert np.allclose(XV / ds, np.round(XV / ds)), 'x_v must be multiples of --ds'
    wv = 2 * math.sqrt(float((X ** 2 * np.abs(Ui) ** 2).sum() * dA))             # beam radius (field 1/e) at the vessel plane
    J = int(math.ceil((A['a'] + a.near * wv) / ds))                               # offsets |x'| <= J ds: vessel in the beam
    smax = float(zetaA.max()) * math.tan(math.radians(A['tis_thc']))              # largest shift by one scattering
    need = max(2 * (np.abs(XV).max() + J * ds), smax + np.abs(XV).max() + J * ds) / ds + 2
    ns = a.ns or int(2 ** math.ceil(math.log2(need)))
    assert ns >= need, f'--ns {ns} too small (need {need:.0f})'
    kp = 2 * math.pi * np.fft.fftfreq(ns, ds)                                     # kappa' conjugate to the shift
    snc = np.sinc(np.fft.fftfreq(ns)).astype(np.float32)                          # bin average: sin(kappa' ds / 2) / (kappa' ds / 2)
    print(f'layer above: beam radius at the vessel {wv:.2f} um, offsets to +-{J * ds:g} um, {ns} shift bins of {ds:g} um', flush=True)

Gc = np.zeros((len(XV), nh, nd), complex); Gi = np.zeros((len(XV), nh, nd), complex); Gb = np.zeros((len(XV), nh))
epi = np.zeros(nh)                                  # sum_i s_i^2 Re beta_i of the static screens, per plane
for ih, h in enumerate(H):
    Bd = xp.stack([bfun(-h * QX_d / k, d - h * QY_d / k) for d in D])            # b(d y - h kappa / k) on the kappa grid
    MB = None; tauB = 0.0
    if tisB and (zB < h).any():
        e = xp.zeros((N, N))
        for z, s2 in zip(zB[zB < h], s2B[zB < h]):
            e += s2 * (1 - bt(xp.sqrt(Q2_d) * (h - z) / k))
        MB = xp.exp(-e); tauB = float(s2B[zB < h].sum())
        epi[ih] += sum(s2 * rebeta(h - z) for z, s2 in zip(zB[zB < h], s2B[zB < h]))
    if tisA:
        epi[ih] += sum(s2 * rebeta(h + zt) for zt, s2 in zip(zetaA, s2A))
    if not tisA:
        for iv, xv in enumerate(XV):
            acc, c, nmax = gamma0(xv, h, Bd)
            if MB is not None:
                acc *= MB[None]; c = c * math.exp(-tauB / 2)
            Gam = xp.stack([ifft2(acc[j]) for j in range(nd)])
            Gi[iv, ih] = asnp((Gam ** 2).sum(axis=(-2, -1))) * dA
            Gb[iv, ih] = float((xp.abs(c) ** 4).sum() * dA)
            Gc[iv, ih] = 2 * Gi[iv, ih] - Gb[iv, ih]
        print(f'h {h:g} done ({nmax} orders), {time.time() - t0:.0f} s', flush=True)
        continue
    # layer above: weights of the shift bins, w[j] for s_j = ds * (j if j < ns / 2 else j - ns)
    W = xp.zeros((ns, N, N), np.complex64)
    for m in range(ns):
        e = xp.zeros((N, N))
        for zt, s2 in zip(zetaA, s2A):
            e += s2 * (1 - bt(xp.sqrt((QX_d * (h + zt) + kp[m] * zt) ** 2 + (QY_d * (h + zt)) ** 2) / k))
        W[m] = ((xp.exp(-e) - math.exp(-tauA)) * snc[m]).astype(np.complex64)
    Msc0 = W[0].real.astype(float)                                               # all scattered light (snc[0] = 1)
    W = xp.fft.ifft(W, axis=0)
    accT = [xp.zeros((nd, N, N), complex) for _ in XV]
    wnear = [xp.zeros((N, N), complex) for _ in XV]
    cdir = [None] * len(XV)
    for mo in range(J + 1):
        acc0, c0, nmax = gamma0(mo * ds, h, Bd)
        for sgn in ((1,) if mo == 0 else (1, -1)):
            accs = acc0 if sgn > 0 else acc0[:, mirror, :]
            for iv, xv in enumerate(XV):
                j = int(round((xv - sgn * mo * ds) / ds))                        # shift bin that puts the vessel at sgn * mo * ds
                w = W[j % ns].astype(complex)
                accT[iv] += w[None] * accs; wnear[iv] += w
                if j == 0:
                    accT[iv] += math.exp(-tauA) * accs
                    cdir[iv] = c0 if sgn > 0 else c0[mirror, :]
    cfree = prop(Ui_d, h); accF = fft2(xp.abs(cfree) ** 2)
    for iv, xv in enumerate(XV):
        accT[iv] += ((Msc0 - wnear[iv]) * accF)[None]                            # shifts that put the vessel outside the beam
        if cdir[iv] is None:                                                     # beam itself far from the vessel
            accT[iv] += (math.exp(-tauA) * accF)[None]; cdir[iv] = cfree
        if MB is not None:
            accT[iv] *= MB[None]
        c = cdir[iv] * math.exp(-(tauA + tauB) / 2)
        Gam = xp.stack([ifft2(accT[iv][j]) for j in range(nd)])
        Gi[iv, ih] = asnp((Gam ** 2).sum(axis=(-2, -1))) * dA
        Gb[iv, ih] = float((xp.abs(c) ** 4).sum() * dA)
        Gc[iv, ih] = 2 * Gi[iv, ih] - Gb[iv, ih]
    del W, accT
    print(f'h {h:g} done ({J + 1} offsets, {nmax} orders), {time.time() - t0:.0f} s', flush=True)

if tisA or tisB:
    Gp = Gc + (Gb * (np.exp(-2 * epi) - 1)[None, :])[:, :, None]
    np.savez(a.out + '.npz', d=D, h=H, xv=XV, G_rule=Gc, G_ind=Gi, G_bal=Gb, G_pi=Gp, epi=epi, mus=mus, like=a.like, args=json.dumps(A))
else:
    np.savez(a.out + '.npz', d=D, h=H, xv=XV, G_rule=Gc, G_ind=Gi, G_bal=Gb, mus=mus, like=a.like, args=json.dumps(A))
# comparison with the field simulation
big = D >= a.dmin
o = open(a.out + '.md', 'w', encoding='utf-8')
tis = ''
if tisA or tisB:
    tis = (f" Static tissue: {GKt['pf'].name} cut at {A['tis_thc']:g} deg, mus above {A['tis_mus_a'] if tisA else 0:g}/mm over "
           f"{A['tis_ta'] if tisA else 0:g} um, below {A['tis_mus_b'] if tisB else 0:g}/mm, screens at most {A['tis_dz']:g} um apart"
           + (f', shift bins {a.ds:g} um' if tisA else '') + '.')
o.write(f"# Model R against the field simulation: {os.path.basename(a.like)}\n\nProduced by retina_model_r.py. "
        f"P = 1 - |g| averaged over d >= {a.dmin:g} um; model R = deterministic c and Gamma with the circular double-passage rule; "
        f"EHF = independent legs. Field: exact shared-path signal from {A['nreal']} realisations. Max |dg| = largest "
        f"difference in |g| over all displacements, model R against the field.{tis}\n\n"
        '| x_v (um) | h (um) | P field (exact) | P model R | P EHF (model) | max abs dg, model R - field |'
        + (' P model R with Pi | max abs dg with Pi |' if tis else '') + '\n|---|---|---|---|---|---|' + ('---|---|' if tis else '') + '\n')
fxv = list(R['xv'])
for iv, xv in enumerate(XV):
    if xv not in fxv:
        continue
    jv = fxv.index(xv)
    for ih, h in enumerate(H):
        gf = np.abs(R['G_ex'][jv, ih]) / abs(R['G_ex'][jv, ih, 0])
        gm = np.abs(Gc[iv, ih]) / abs(Gc[iv, ih, 0]); ge = np.abs(Gi[iv, ih]) / abs(Gi[iv, ih, 0])
        o.write(f'| {xv:g} | {h:g} | {np.mean(1 - gf[big]):.3f} | {np.mean(1 - gm[big]):.3f} | {np.mean(1 - ge[big]):.3f} | '
                f'{np.max(np.abs(gm - gf)):.3f} |')
        if tis:
            gp = np.abs(Gp[iv, ih]) / abs(Gp[iv, ih, 0])
            o.write(f' {np.mean(1 - gp[big]):.3f} | {np.max(np.abs(gp - gf)):.3f} |')
        o.write('\n')
o.close()
print('done', f'{time.time() - t0:.0f} s')
