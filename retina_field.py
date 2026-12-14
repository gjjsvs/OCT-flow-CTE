"""Model R reference: field simulation of a thin vessel above a static diffuse layer (3D, paraxial, scalar).

Geometry (retina regime, Claude 7 Dec 2026): a Gaussian beam (waist w0, field 1/e radius, focus zf below the vessel
plane) crosses a vessel lying along y at lateral offset x_v from the beam axis. The vessel is a thin random phase screen
that moves along y (displacement d = u T between two acquisitions; plug flow, so g depends on u and T only through d).
Below it, at distance h, lies a static, delta-correlated backscattering plane. By default the tissue above and between
does not scatter. Static forward-scattering tissue (14 Dec 2026): --tis-mus-a / --tis-ta put a static layer of thickness
ta above the vessel (retina: the vascular layer is sandwiched), --tis-mus-b fills the space between the vessel and each
plane (retina and brain). Each layer is a stack of thin Gaussian phase screens (retina_kernel.tissue_layout, spacing at
most --tis-dz), the same realisation in both acquisitions and for all displacements, with the small-angle part
(theta < --tis-thc) of a Gegenbauer-kernel phase function (--tis-alpha; 0.5 = Henyey-Greenstein) of mean cosine --tis-g.
Tissue scattering beyond the cut is a uniform loss; it scales G at a plane by exp(-2 (1 - f_in) mus (ta + h)) (stored
as tis_loss, not applied) and leaves g unchanged.

The OCT signal of the plane at acquisition time t is E(t) = int s(rho) U(rho, t)^2 d^2rho (reciprocity: the return path
crosses the same realisation of the vessel), so averaged over the static plane

    G(d) = int < U(rho, 0)^2 U*(rho, d)^2 > d^2rho                         (shared paths, exact for this model)

The script also estimates, from the same realisations, the per-point moments
    c = <U>,  Gamma(rho; d) = <U(rho, 0) U*(rho, d)>,  Pi = <U^2>
and forms
    G_indep = int Gamma^2                      (independent in and out legs: the project's EHF assumption)
    G_rule  = int [2 Gamma^2 + |Pi|^2 - 2 |c|^4]   (Isserlis rule for a Gaussian, not necessarily circular, field)

Vessel screens:
  gauss  phi = sigma(x) psi(r), psi a unit Gaussian random field with correlation b(rho): exp(-rho^2/rho0^2),
         rho0 = 2 / (k sqrt(2 (1 - g))) (Gaussian-Born kernel, --kernel gauss) or the normalised autocorrelation of one
         cell's scattered field (--kernel cell), or the small-angle part (theta < --thc) of a Gegenbauer-kernel phase
         function with mean cosine --g (--kernel gk, --alpha; retina_kernel.py: the part beyond theta_c is loss);
         sigma(x)^2 = mus l(x), l(x) the chord of the vessel
  rbc    discrete red cells, single file along the vessel axis: Poisson positions with line density lam (1/um), each a
         phase profile phi0 exp(-(|r - p| / s)^m); phases of overlapping cells add (thin object)

Check: at h = 0, U = U_i exp(i phi), so G(d) = int |U_i|^4 <exp(2 i (phi - phi'))>; for the gauss screen this is
int |U_i|^4 exp(-4 sigma(x)^2 (1 - b(d))) (printed against the simulation).

    python retina_field.py --gpu --screen gauss --a 3 --mus 80 --xv 0 8 16 --h 0 25 75 150 --nreal 400 --out results_retina/field
"""
import argparse, json, math, os, time
import numpy as np
import scipy.fft as sfft

p = argparse.ArgumentParser()
p.add_argument('--screen', choices=['gauss', 'rbc'], default='gauss')
p.add_argument('--lam0', type=float, default=0.84, help='vacuum wavelength (um)')
p.add_argument('--n', type=float, default=1.38, help='refractive index of the tissue')
p.add_argument('--w0', type=float, default=8.0, help='beam waist, field 1/e radius (um)')
p.add_argument('--zf', type=float, default=0.0, help='focus depth below the vessel plane (um)')
p.add_argument('--a', type=float, default=3.0, help='vessel radius (um)')
p.add_argument('--mus', type=float, default=80.0, help='gauss: scattering coefficient of the blood (1/mm)')
p.add_argument('--g', type=float, default=0.98, help='gauss: anisotropy of the Gaussian-Born kernel')
p.add_argument('--kernel', choices=['gauss', 'cell', 'gk'], default='gauss',
               help="gauss screen: correlation exp(-rho^2/rho0^2) from --g, or 'cell': the normalised autocorrelation of "
                    "one cell's scattered field exp(i phi_cell) - 1 (--phi0, --s, --m), i.e. the continuum with the cells' kernel, "
                    "or 'gk': Gegenbauer-kernel phase function (--alpha, mean cosine --g) cut at --thc (retina_kernel.py)")
p.add_argument('--alpha', type=float, default=1.7, help='gk: Gegenbauer alpha (1.7 Friebel et al. 2006; 0.49 Hammer et al. 2001)')
p.add_argument('--thc', type=float, default=30.0, help='gk: cut angle (deg); scattering beyond it is loss')
p.add_argument('--lam', type=float, default=1 / 12, help='rbc: cells per um along the vessel')
p.add_argument('--phi0', type=float, default=1.0, help='rbc: peak phase of a cell (rad)')
p.add_argument('--s', type=float, default=3.5, help='rbc: radius scale of the cell phase profile (um)')
p.add_argument('--m', type=float, default=8.0, help='cell profile exp(-(r/s)^m): 2 = Gaussian bump, 8 = disc with soft edge')
p.add_argument('--tis-mus-a', type=float, default=0.0, help='static tissue above the vessel: scattering coefficient (1/mm); 0 = none')
p.add_argument('--tis-ta', type=float, default=0.0, help='thickness of the static layer above the vessel (um)')
p.add_argument('--tis-mus-b', type=float, default=0.0, help='static tissue between the vessel and the planes: scattering coefficient (1/mm); 0 = none')
p.add_argument('--tis-g', type=float, default=0.9, help='tissue: mean cosine of the phase function')
p.add_argument('--tis-alpha', type=float, default=0.5, help='tissue: Gegenbauer alpha (0.5 = Henyey-Greenstein)')
p.add_argument('--tis-thc', type=float, default=30.0, help='tissue: cut angle (deg); scattering beyond it is a uniform loss')
p.add_argument('--tis-dz', type=float, default=12.5, help='tissue: largest spacing of the static screens (um)')
p.add_argument('--xv', type=float, nargs='+', default=[0.0], help='vessel offsets from the beam axis (um)')
p.add_argument('--h', type=float, nargs='+', default=[0.0, 25.0, 75.0, 150.0], help='depths of the static plane below the vessel (um)')
p.add_argument('--d', type=float, nargs='+', default=[0, 0.5, 1, 2, 3, 4, 6, 8, 12, 16, 24],
               help='displacements u T of the vessel content between the two acquisitions (um)')
p.add_argument('--N', type=int, default=384)
p.add_argument('--dx', type=float, default=0.5)
p.add_argument('--nreal', type=int, default=400)
p.add_argument('--gpu', action='store_true', help='CuPy on the GPU (fields in complex64, sums in complex128)')
p.add_argument('--workers', type=int, default=2, help='CPU: FFT threads')
p.add_argument('--seed', type=int, default=1)
p.add_argument('--out', default='results_retina/field')
a = p.parse_args()
os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)

if a.gpu:
    import cupy as xp
    fft2 = lambda U: xp.fft.fft2(U, axes=(-2, -1))
    ifft2 = lambda U: xp.fft.ifft2(U, axes=(-2, -1))
    cplx = np.complex64
    asnp = lambda v: xp.asnumpy(v)
else:
    xp = np
    fft2 = lambda U: sfft.fft2(U, axes=(-2, -1), workers=a.workers)
    ifft2 = lambda U: sfft.ifft2(U, axes=(-2, -1), workers=a.workers)
    cplx = np.complex128
    asnp = lambda v: v

k = 2 * math.pi * a.n / a.lam0
N, dx = a.N, a.dx
L = N * dx
x = (np.arange(N) - N / 2) * dx
X, Y = np.meshgrid(x, x, indexing='ij')                       # axis 0 = x (across the vessel), axis 1 = y (along)
q = 2 * math.pi * np.fft.fftfreq(N, dx)
QX, QY = np.meshgrid(q, q, indexing='ij')
Q2 = QX ** 2 + QY ** 2
dA = dx * dx
D = np.array(a.d, float); nd = len(D)
H = np.array(a.h, float); nh = len(H)
rho0 = 2 / (k * math.sqrt(2 * (1 - a.g)))
cell = lambda X0, Y0, m=xp: a.phi0 * m.exp(-(m.sqrt(X0 ** 2 + Y0 ** 2) / a.s) ** a.m)

# incident field at the vessel plane: the waist field propagated back from the focus (numpy, once)
Ui = np.fft.ifft2(np.fft.fft2(np.exp(-(X ** 2 + Y ** 2) / a.w0 ** 2)) * np.exp(1j * Q2 * a.zf / (2 * k)))
Ui /= math.sqrt((np.abs(Ui) ** 2).sum() * dA)
fcell = np.exp(1j * cell(X, Y, np)) - 1
Scell = np.abs(np.fft.fft2(fcell)) ** 2
sig_s = float((np.abs(fcell) ** 2).sum() * dA)                         # cross-section of one cell (um^2)
g_cell = float((Scell * (1 - Q2 / (2 * k ** 2))).sum() / Scell.sum())
print(f'k {k:.3f}/um, rho0 {rho0:.3f} um; cell: sigma_s {sig_s:.2f} um^2, g {g_cell:.4f}, lam sigma_s {a.lam * sig_s:.3f} um; '
      f'continuum mus with the same scattering per um of vessel: {a.lam * sig_s / (math.pi * a.a ** 2) * 1e3:.1f} /mm', flush=True)
fin = 1.0                                                              # fraction of mus within the screen (gk)
if a.kernel == 'gk':
    from retina_kernel import gk_screen
    GKs = gk_screen(a.alpha, a.g, k, a.thc)
    fin, S = GKs['fin'], GKs['S'](Q2)
    brad = lambda d: float(np.interp(abs(d), GKs['rho'], GKs['b'], right=0.0))
    print(f"{GKs['pf'].name}: fraction within {a.thc:g} deg {fin:.4f}; spectrum on the grid up to sin(theta) = "
          f"{math.pi / dx / k:.2f}", flush=True)
else:
    S = np.exp(-Q2 * rho0 ** 2 / 4) if a.kernel == 'gauss' else Scell
bfun = lambda d: float((S * np.cos(QY * d)).sum() / S.sum())           # correlation b(d y-hat) of the unit field
edge = (np.abs(X) > 0.4 * L) | (np.abs(Y) > 0.4 * L)
if a.kernel == 'gk':
    print('b(d) grid    ', ' '.join(f'{bfun(d):.4f}' for d in D))
    print('b(d) radial  ', ' '.join(f'{brad(d):.4f}' for d in D), flush=True)

# static tissue (thin screens above the vessel and between the vessel and the planes)
tisA = a.tis_mus_a > 0 and a.tis_ta > 0
tisB = a.tis_mus_b > 0 and H.max() > 0
fin_t = 1.0
if tisA or tisB:
    from retina_kernel import gk_screen, tissue_layout
    GKt = gk_screen(a.tis_alpha, a.tis_g, k, a.tis_thc)
    fin_t, St = GKt['fin'], GKt['S'](Q2)
    (zetaA, tzA), (zB, tzB) = tissue_layout(H, a.tis_ta if tisA else 0.0, a.tis_dz)
    sA = np.sqrt(a.tis_mus_a * 1e-3 * fin_t * tzA)                    # rms phase of each screen above
    sB = np.sqrt(a.tis_mus_b * 1e-3 * fin_t * tzB) if tisB else np.zeros(0)
    if not tisB:
        zB = np.zeros(0)
    btg = lambda d: float((St * np.cos(QY * d)).sum() / St.sum())
    print(f"tissue {GKt['pf'].name}, cut {a.tis_thc:g} deg: f_in {fin_t:.4f}; b_t(0.25, 0.5, 1, 2 um) grid "
          + ' '.join(f'{btg(d):.4f}' for d in (0.25, 0.5, 1, 2)) + ' radial '
          + ' '.join(f"{float(np.interp(d, GKt['rho'], GKt['b'])):.4f}" for d in (0.25, 0.5, 1, 2)), flush=True)
    print(f'tissue above: {len(sA)} screens, optical depth within the cut {float((sA ** 2).sum()):.3f}; below: {len(sB)} screens to '
          f'h = {H.max():g} um, optical depth within the cut {float((sB ** 2).sum()):.3f}', flush=True)
    HfT = xp.asarray(np.sqrt(St / St.mean()).astype(np.float32 if a.gpu else float))
    trng = xp.random.default_rng(a.seed + 1000)                        # the vessel's random numbers stay as without tissue
    pz = lambda z: xp.asarray(np.exp(-1j * Q2 * z / (2 * k)).astype(cplx))
    PZ = {}

    def step(z):
        key = round(float(z), 6)
        if key not in PZ:
            PZ[key] = pz(key)
        return PZ[key]

    def tscreens(n):
        """n static unit-variance screens (real and imaginary part of one filtered complex noise field each pair)."""
        out = []
        for _ in range((n + 1) // 2):
            w = trng.standard_normal((N, N)) + 1j * trng.standard_normal((N, N))
            f = ifft2(fft2(w.astype(cplx)) * HfT)
            out += [f.real, f.imag]
        return out[:n]

    # events below the vessel in order of depth: screens ('s', index) and planes ('p', index)
    EV = sorted([(float(z), 0, 's', j) for j, z in enumerate(zB)] + [(float(h), 1, 'p', j) for j, h in enumerate(H)])
    # layer above: top of the layer, screens from the top down, then the vessel plane
    if tisA:
        Utop = xp.asarray(np.fft.ifft2(np.fft.fft2(Ui) * np.exp(1j * Q2 * a.tis_ta / (2 * k))).astype(cplx))
        orderA = np.argsort(-zetaA)

# device arrays
Ui_d = xp.asarray(Ui.astype(cplx))
Ph = xp.asarray(np.exp(-1j * Q2[None] * H[:, None, None] / (2 * k)).astype(cplx))   # (nh, N, N)
Hf = xp.asarray(np.sqrt(S / S.mean()).astype(np.float32 if a.gpu else float))      # |Hf|^2 = spectrum, mean 1
SH = xp.asarray(np.exp(-1j * QY[None] * D[:, None, None]).astype(cplx))            # psi(x, y - d)
Xd, Yd = xp.asarray(X), xp.asarray(Y)


def screens(rng, xv):
    """Phase screens phi(r; d) for all displacements, shape (nd, N, N)."""
    if a.screen == 'gauss':
        ell = 2 * np.sqrt(np.clip(a.a ** 2 - (x - xv) ** 2, 0, None))
        sig = xp.asarray(np.sqrt(a.mus * 1e-3 * ell * fin))[None, :, None]
        w = xp.asarray(rng.standard_normal((N, N)))
        psi = xp.real(ifft2((fft2(w) * Hf)[None] * SH))
        return sig * psi
    ncell = rng.poisson(a.lam * L)
    py = rng.uniform(-L / 2, L / 2, ncell)
    phi = xp.zeros((nd, N, N))
    for j, d in enumerate(D):
        for y0 in (py + d + L / 2) % L - L / 2:
            phi[j] += cell(Xd - xv, (Yd - y0 + L / 2) % L - L / 2)       # minimum image along y
    return phi


rng = np.random.default_rng(a.seed)
res = {}
t0 = time.time()
for xv in a.xv:
    S1 = xp.zeros((nh, N, N), np.complex128); S2 = xp.zeros((nh, N, N), np.complex128)
    SG = xp.zeros((nh, nd, N, N), np.complex128); GX = xp.zeros((nh, nd), np.complex128)
    edge_frac = np.zeros(nh)
    if a.kernel == 'gk' and a.screen == 'gauss':                       # loss by scattering beyond theta_c
        ellx = 2 * np.sqrt(np.clip(a.a ** 2 - (x - xv) ** 2, 0, None))
        lossv = xp.asarray(np.exp(-(1 - fin) * a.mus * 1e-3 * ellx / 2)[:, None].astype(np.float32 if a.gpu else float))
        UiA = Ui_d * lossv
    else:
        UiA = Ui_d; lossv = None

    def score(ih, U, r):
        U0 = U[0]
        S1[ih] += U0; S2[ih] += U0 ** 2
        SG[ih] += U0[None] * xp.conj(U)
        GX[ih] += (U0[None] ** 2 * xp.conj(U) ** 2).sum(axis=(-2, -1)).astype(np.complex128) * dA
        if r == 0:
            I0 = asnp(xp.abs(U0) ** 2); edge_frac[ih] = I0[edge].sum() / I0.sum()

    for r in range(a.nreal):
        phi = screens(rng, xv)
        if tisA:                                                        # beam through the static layer above
            Uin = Utop; zc = a.tis_ta
            for j, psi in zip(orderA, tscreens(len(orderA))):
                Uin = ifft2(fft2(Uin) * step(zc - zetaA[j])) * xp.exp(1j * float(sA[j]) * psi).astype(cplx); zc = zetaA[j]
            Uin = ifft2(fft2(Uin) * step(zc))
            if lossv is not None:
                Uin = Uin * lossv
        else:
            Uin = UiA
        F = fft2(Uin[None] * xp.exp(1j * phi).astype(cplx))
        if not tisB:
            for ih in range(nh):
                score(ih, ifft2(F * Ph[ih][None]), r)                   # (nd, N, N)
        else:
            psiB = tscreens(len(zB)); zc = 0.0
            for z, _, kind, j in EV:
                U = ifft2(F * step(z - zc)[None]) if z > zc else ifft2(F)
                if kind == 'p':
                    score(j, U, r)
                else:
                    F = fft2(U * xp.exp(1j * float(sB[j]) * psiB[j]).astype(cplx)[None]); zc = z
        if (r + 1) % 100 == 0:
            print(f'xv {xv:g}: {r + 1}/{a.nreal}  {time.time() - t0:.0f} s', flush=True)
    nr = a.nreal
    c = asnp(S1) / nr; Pi = asnp(S2) / nr; Gam = asnp(SG) / nr
    G_ex = asnp(GX) / nr
    G_ind = (Gam ** 2).sum(axis=(-2, -1)) * dA
    G_rule = (2 * Gam ** 2 + (np.abs(Pi) ** 2)[:, None] - 2 * (np.abs(c) ** 4)[:, None]).sum(axis=(-2, -1)) * dA
    G_bal = (np.abs(c) ** 4).sum(axis=(-2, -1)) * dA
    res[xv] = dict(G_ex=G_ex, G_ind=G_ind, G_rule=G_rule, G_bal=G_bal, edge_frac=edge_frac)
    ihz = np.nonzero(H == 0)[0]
    if len(ihz) and a.screen == 'gauss' and not tisA:
        ell = 2 * np.sqrt(np.clip(a.a ** 2 - (X - xv) ** 2, 0, None)); s2 = a.mus * 1e-3 * ell
        I4 = np.abs(Ui) ** 4 * np.exp(-2 * (1 - fin) * s2); s2 = fin * s2       # fin = 1 except for gk
        Gan = np.array([(I4 * np.exp(-4 * s2 * (1 - bfun(d)))).sum() * dA for d in D])
        if a.kernel == 'gk':
            Gar = np.array([(I4 * np.exp(-4 * s2 * (1 - brad(d)))).sum() * dA for d in D])
            print(f'check h = 0, xv {xv:g}: |g| analytic with the continuum (radial) b', np.round(Gar / Gar[0], 4))
        gs = np.abs(G_ex[ihz[0]]) / abs(G_ex[ihz[0], 0])
        print(f'check h = 0, xv {xv:g}: |g| sim', np.round(gs, 4), '\n                analytic', np.round(Gan / Gan[0], 4), flush=True)
    for ih, h in enumerate(H):
        gx, gi, gr = (np.abs(G[ih]) / abs(G[ih, 0]) for G in (G_ex, G_ind, G_rule))
        print(f'xv {xv:g} h {h:g}: P_ind/P_ex {abs(G_ind[ih, 0] / G_ex[ih, 0]):.3f}  P_rule/P_ex {abs(G_rule[ih, 0] / G_ex[ih, 0]):.3f}'
              f'  P_bal/P_ex {abs(G_bal[ih] / G_ex[ih, 0]):.3f}  edge {edge_frac[ih]:.1e}\n   |g| ex   ' + ' '.join(f'{v:.3f}' for v in gx)
              + '\n   |g| ind  ' + ' '.join(f'{v:.3f}' for v in gi) + '\n   |g| rule ' + ' '.join(f'{v:.3f}' for v in gr), flush=True)
tis_loss = np.exp(-2 * (1 - fin_t) * 1e-3 * (a.tis_mus_a * a.tis_ta * tisA + a.tis_mus_b * H * tisB))
np.savez(a.out + '.npz', d=D, h=H, xv=np.array(a.xv), rho0=rho0, k=k, sig_s=sig_s, g_cell=g_cell, fin=fin, fin_t=fin_t, tis_loss=tis_loss,
         G_ex=np.array([res[v]['G_ex'] for v in a.xv]), G_ind=np.array([res[v]['G_ind'] for v in a.xv]),
         G_rule=np.array([res[v]['G_rule'] for v in a.xv]), G_bal=np.array([res[v]['G_bal'] for v in a.xv]),
         edge_frac=np.array([res[v]['edge_frac'] for v in a.xv]), args=json.dumps(vars(a)))
print('done', f'{time.time() - t0:.0f} s')
