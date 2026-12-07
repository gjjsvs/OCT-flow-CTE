"""Model R reference: field simulation of a thin vessel above a static diffuse layer (3D, paraxial, scalar).

Geometry (retina regime, Claude 7 Dec 2026): a Gaussian beam (waist w0, field 1/e radius, focus zf below the vessel
plane) crosses a vessel lying along y at lateral offset x_v from the beam axis. The vessel is a thin random phase screen
that moves along y (displacement d = u T between two acquisitions; plug flow, so g depends on u and T only through d).
Below it, at distance h, lies a static, delta-correlated backscattering plane. The tissue above and between does not
scatter here (static forward scattering is a later step).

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
         cell's scattered field (--kernel cell); sigma(x)^2 = mus l(x), l(x) the chord of the vessel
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
p.add_argument('--kernel', choices=['gauss', 'cell'], default='gauss',
               help="gauss screen: correlation exp(-rho^2/rho0^2) from --g, or 'cell': the normalised autocorrelation of "
                    "one cell's scattered field exp(i phi_cell) - 1 (--phi0, --s, --m), i.e. the continuum with the cells' kernel")
p.add_argument('--lam', type=float, default=1 / 12, help='rbc: cells per um along the vessel')
p.add_argument('--phi0', type=float, default=1.0, help='rbc: peak phase of a cell (rad)')
p.add_argument('--s', type=float, default=3.5, help='rbc: radius scale of the cell phase profile (um)')
p.add_argument('--m', type=float, default=8.0, help='cell profile exp(-(r/s)^m): 2 = Gaussian bump, 8 = disc with soft edge')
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
S = np.exp(-Q2 * rho0 ** 2 / 4) if a.kernel == 'gauss' else Scell
bfun = lambda d: float((S * np.cos(QY * d)).sum() / S.sum())           # correlation b(d y-hat) of the unit field
edge = (np.abs(X) > 0.4 * L) | (np.abs(Y) > 0.4 * L)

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
        sig = xp.asarray(np.sqrt(a.mus * 1e-3 * ell))[None, :, None]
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
    for r in range(a.nreal):
        phi = screens(rng, xv)
        F = fft2(Ui_d[None] * xp.exp(1j * phi).astype(cplx))
        for ih in range(nh):
            U = ifft2(F * Ph[ih][None])                                 # (nd, N, N)
            U0 = U[0]
            S1[ih] += U0; S2[ih] += U0 ** 2
            SG[ih] += U0[None] * xp.conj(U)
            GX[ih] += (U0[None] ** 2 * xp.conj(U) ** 2).sum(axis=(-2, -1)).astype(np.complex128) * dA
            if r == 0:
                I0 = asnp(xp.abs(U0) ** 2); edge_frac[ih] = I0[edge].sum() / I0.sum()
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
    if len(ihz) and a.screen == 'gauss':
        ell = 2 * np.sqrt(np.clip(a.a ** 2 - (X - xv) ** 2, 0, None)); s2 = a.mus * 1e-3 * ell
        I4 = np.abs(Ui) ** 4
        Gan = np.array([(I4 * np.exp(-4 * s2 * (1 - bfun(d)))).sum() * dA for d in D])
        gs = np.abs(G_ex[ihz[0]]) / abs(G_ex[ihz[0], 0])
        print(f'check h = 0, xv {xv:g}: |g| sim', np.round(gs, 4), '\n                analytic', np.round(Gan / Gan[0], 4), flush=True)
    for ih, h in enumerate(H):
        gx, gi, gr = (np.abs(G[ih]) / abs(G[ih, 0]) for G in (G_ex, G_ind, G_rule))
        print(f'xv {xv:g} h {h:g}: P_ind/P_ex {abs(G_ind[ih, 0] / G_ex[ih, 0]):.3f}  P_rule/P_ex {abs(G_rule[ih, 0] / G_ex[ih, 0]):.3f}'
              f'  P_bal/P_ex {abs(G_bal[ih] / G_ex[ih, 0]):.3f}  edge {edge_frac[ih]:.1e}\n   |g| ex   ' + ' '.join(f'{v:.3f}' for v in gx)
              + '\n   |g| ind  ' + ' '.join(f'{v:.3f}' for v in gi) + '\n   |g| rule ' + ' '.join(f'{v:.3f}' for v in gr), flush=True)
np.savez(a.out + '.npz', d=D, h=H, xv=np.array(a.xv), rho0=rho0, k=k, sig_s=sig_s, g_cell=g_cell,
         G_ex=np.array([res[v]['G_ex'] for v in a.xv]), G_ind=np.array([res[v]['G_ind'] for v in a.xv]),
         G_rule=np.array([res[v]['G_rule'] for v in a.xv]), G_bal=np.array([res[v]['G_bal'] for v in a.xv]),
         edge_frac=np.array([res[v]['edge_frac'] for v in a.xv]), args=json.dumps(vars(a)))
print('done', f'{time.time() - t0:.0f} s')
