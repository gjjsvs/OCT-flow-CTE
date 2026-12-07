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
a = p.parse_args()
R = np.load(a.like + '.npz', allow_pickle=True)
A = json.loads(str(R['args']))
fft2 = lambda U: sfft.fft2(U, workers=a.workers)
ifft2 = lambda U: sfft.ifft2(U, workers=a.workers)

k = 2 * math.pi * A['n'] / A['lam0']
N, dx = A['N'], A['dx']
L = N * dx; dA = dx * dx
x = (np.arange(N) - N / 2) * dx
X, Y = np.meshgrid(x, x, indexing='ij')
q = 2 * math.pi * np.fft.fftfreq(N, dx)
QX, QY = np.meshgrid(q, q, indexing='ij')
Q2 = QX ** 2 + QY ** 2
D, H, XV = R['d'], R['h'], R['xv']
rho0 = 2 / (k * math.sqrt(2 * (1 - A['g'])))
prop = lambda U, z: ifft2(fft2(U) * np.exp(-1j * Q2 * z / (2 * k)))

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
if use_gk:
    from retina_kernel import gk_screen
    GKs = gk_screen(A['alpha'], A['g'], k, A['thc'])
    fin = GKs['fin']
    print(f"{GKs['pf'].name}, cut {A['thc']:g} deg: f_in {fin:.4f}", flush=True)


def bfun(vx, vy):
    if use_gk:
        return np.interp(np.sqrt(vx ** 2 + vy ** 2), GKs['rho'], GKs['b'], right=0.0)
    if not use_cell:
        return np.exp(-(vx ** 2 + vy ** 2) / rho0 ** 2)
    fx = vx / dx + N / 2; fy = vy / dx + N / 2
    i0 = np.floor(fx).astype(int); j0 = np.floor(fy).astype(int); tx = fx - i0; ty = fy - j0
    out = np.zeros_like(vx)
    ok = (i0 >= 0) & (j0 >= 0) & (i0 < N - 1) & (j0 < N - 1)
    i0, j0, tx, ty = i0[ok], j0[ok], tx[ok], ty[ok]
    out[ok] = ((1 - tx) * (1 - ty) * Bt[i0, j0] + tx * (1 - ty) * Bt[i0 + 1, j0]
               + (1 - tx) * ty * Bt[i0, j0 + 1] + tx * ty * Bt[i0 + 1, j0 + 1])
    return out


mus = A['mus'] if A['screen'] == 'gauss' else A['lam'] * sig_s / (math.pi * A['a'] ** 2) * 1e3
print(f"model R like {os.path.basename(a.like)}: screen {A['screen']}, kernel {'cell' if use_cell else 'gauss'}, "
      f"mus {mus:.1f}/mm, a {A['a']:g} um", flush=True)
t0 = time.time()
nh, nd = len(H), len(D)
Gc = np.zeros((len(XV), nh, nd), complex); Gi = np.zeros((len(XV), nh, nd), complex); Gb = np.zeros((len(XV), nh))
for iv, xv in enumerate(XV):
    ell = 2 * np.sqrt(np.clip(A['a'] ** 2 - (X - xv) ** 2, 0, None)); s2 = mus * 1e-3 * ell
    An = Ui * np.exp(-s2 / 2)                       # extinction by all of mus (screen and loss beyond theta_c)
    s2 = fin * s2                                   # phase variance of the screen (fin = 1 except for gk)
    s2max = float(s2.max()); nmax = int(math.ceil(s2max + 8 * math.sqrt(s2max) + 10))
    for ih, h in enumerate(H):
        Bd = np.array([bfun(-h * QX / k, d - h * QY / k) for d in D])          # b(d y - h kappa / k) on the kappa grid
        Bp = np.ones_like(Bd)
        acc = np.zeros((nd, N, N), complex)
        An_n = An.copy(); fact = 1.0
        for n in range(nmax + 1):
            if n > 0:
                An_n = An_n * np.sqrt(s2); fact *= n; Bp *= Bd
            f = prop(An_n, h)
            if n == 0:
                c = f
            acc += fft2(np.abs(f) ** 2)[None] * Bp / fact
        Gam = np.array([ifft2(acc[j]) for j in range(nd)])
        Gi[iv, ih] = (Gam ** 2).sum(axis=(-2, -1)) * dA
        Gb[iv, ih] = float((np.abs(c) ** 4).sum() * dA)
        Gc[iv, ih] = 2 * Gi[iv, ih] - Gb[iv, ih]
    print(f'xv {xv:g} done ({nmax} orders), {time.time() - t0:.0f} s', flush=True)

np.savez(a.out + '.npz', d=D, h=H, xv=XV, G_rule=Gc, G_ind=Gi, G_bal=Gb, mus=mus, like=a.like, args=json.dumps(A))
# comparison with the field simulation
big = D >= a.dmin
o = open(a.out + '.md', 'w', encoding='utf-8')
o.write(f"# Model R against the field simulation: {os.path.basename(a.like)}\n\nProduced by retina_model_r.py. "
        f"P = 1 - |g| averaged over d >= {a.dmin:g} um; model R = deterministic c and Gamma with the circular double-passage rule; "
        f"EHF = independent legs. Field: exact shared-path signal from {A['nreal']} realisations. Max |dg| = largest "
        f"difference in |g| over all displacements, model R against the field.\n\n"
        '| x_v (um) | h (um) | P field (exact) | P model R | P EHF (model) | max abs dg, model R - field |\n|---|---|---|---|---|---|\n')
for iv, xv in enumerate(XV):
    for ih, h in enumerate(H):
        gf = np.abs(R['G_ex'][iv, ih]) / abs(R['G_ex'][iv, ih, 0])
        gm = np.abs(Gc[iv, ih]) / abs(Gc[iv, ih, 0]); ge = np.abs(Gi[iv, ih]) / abs(Gi[iv, ih, 0])
        o.write(f'| {xv:g} | {h:g} | {np.mean(1 - gf[big]):.3f} | {np.mean(1 - gm[big]):.3f} | {np.mean(1 - ge[big]):.3f} | '
                f'{np.max(np.abs(gm - gf)):.3f} |\n')
o.close()
print('done', f'{time.time() - t0:.0f} s')
