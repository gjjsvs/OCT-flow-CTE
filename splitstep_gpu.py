"""
Split-step phase-screen simulation of OCT temporal decorrelation in flow
(2D geometry: x transverse, z depth; transverse flow along x).

Independent forward model: propagates random field realisations through moving
Gaussian phase screens, forms the confocal OCT signal via reciprocity
(i = sum_x U_in U_R eta), and accumulates <A(0) A*(tau)> per depth pixel.

Modes
  --pair corr   : same screens on the in and return path (shower curtain included)
  --pair indep  : independent screen realisation for the return path
  --nk 1        : monochromatic, ideal coherence gate (signal per layer)
  --nk 96       : spectral mode, Gaussian source spectrum, A-scan by synthesis
                  over k -> includes axial blur from excess path length

Runs on GPU with CuPy if available (pip install cupy-cuda12x), else NumPy.

Example (GPU machine):
  python splitstep_gpu.py --mus 1 2.5 5 10 --pair corr indep --nk 1  --nreal 400 --batch 64
  python splitstep_gpu.py --mus 5          --pair corr indep --nk 96 --nreal 200 --batch 4
"""
import argparse, os, time, json
import numpy as onp
try:
    import cupy as xp
    GPU = True
except Exception:
    xp = onp
    GPU = False

p = argparse.ArgumentParser()
p.add_argument('--mus', type=float, nargs='+', default=[5.0], help='scattering coeff (1/mm)')
p.add_argument('--g', type=float, default=0.98)
p.add_argument('--pair', nargs='+', default=['corr', 'indep'])
p.add_argument('--nk', type=int, default=1, help='number of wavenumbers (1 = monochromatic)')
p.add_argument('--lc', type=float, default=10.0, help='coherence length FWHM in medium (um)')
p.add_argument('--nreal', type=int, default=400)
p.add_argument('--batch', type=int, default=32)
p.add_argument('--N', type=int, default=8192)
p.add_argument('--Lx', type=float, default=4096.0)
p.add_argument('--dz', type=float, default=10.0)
p.add_argument('--Dch', type=float, default=2000.0)
p.add_argument('--vmax', type=float, default=5e3, help='um/s')
p.add_argument('--w0', type=float, default=30.0)
p.add_argument('--zf', type=float, default=1000.0)
p.add_argument('--blur_back', type=float, default=400.0, help='um of shallower layers summed into a gate (spectral)')
p.add_argument('--ntau', type=int, default=26)
p.add_argument('--taumin', type=float, default=2e-6)
p.add_argument('--taumax', type=float, default=2e-2)
p.add_argument('--thcut', type=float, nargs='+', default=[0.0], help='angular absorber cutoff(s) in rad; 0 = none')
p.add_argument('--thtaper', type=float, default=0.05, help='width of the absorber taper (rad)')
p.add_argument('--prop', choices=['parax', 'wide'], default='parax', help='paraxial (Fresnel) or exact angular-spectrum propagator')
p.add_argument('--focus', choices=['virtual', 'true'], default='virtual',
               help="'true': waist w0 at z = +zf in the medium; 'virtual' (original runs): beam diverging from a waist at z = -zf")
p.add_argument('--zmax', type=float, default=0.0, help='simulate layers down to this depth (um); 0 = whole channel')
p.add_argument('--seed', type=int, default=1)
p.add_argument('--out', default='results')
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)

c64, f32 = onp.complex64, onp.float32
lam0, n = 1.31, 1.326
k0 = 2 * onp.pi * n / lam0
th2 = 2 * (1 - a.g)
N, Lx, dz = a.N, a.Lx, a.dz
dx = Lx / N
nz = int(round((a.zmax if a.zmax > 0 else a.Dch) / dz))
x = ((onp.arange(N) - N / 2) * dx).astype(f32)
kx = (2 * onp.pi * onp.fft.fftfreq(N, dx)).astype(f32)
zc = (onp.arange(nz) + 0.5) * dz
vz = a.vmax * (1 - (2 * zc / a.Dch - 1) ** 2)
taus = onp.concatenate([[0], onp.logspace(onp.log10(a.taumin), onp.log10(a.taumax), a.ntau)])
T = len(taus)

# wavenumbers and source amplitude spectrum (|A(z)|^2 FWHM = lc)
if a.nk == 1:
    ks = onp.array([k0]); Sk = onp.array([1.0])
else:
    sk = onp.sqrt(onp.log(2)) / a.lc
    ks = k0 + onp.linspace(-3.5 * sk, 3.5 * sk, a.nk)
    Sk = onp.exp(-(ks - k0) ** 2 / (2 * sk ** 2))
    zamb = onp.pi / (ks[1] - ks[0])
    print(f'spectral mode: nk={a.nk}, unambiguous depth window {zamb:.0f} um, blur window {a.blur_back:.0f} um')
    assert zamb > a.blur_back + 5 * a.lc, 'increase --nk: depth window too small for blur window'
K = len(ks)
rho0 = 2 / (k0 * onp.sqrt(th2))           # screen coherence length at k0
zR = onp.pi * a.w0 ** 2 * n / lam0

# device arrays
X = xp.asarray(x); KX = xp.asarray(kx)
KS = xp.asarray(ks.astype(f32))[:, None]                                   # (K,1)
if a.prop == 'wide':
    # exact angular-spectrum half step: exp(i (kz - k) dz/2), kz = sqrt(k^2 - kx^2);
    # |kx| > k is evanescent and decays as exp(-sqrt(kx^2 - k^2) dz/2) (physical cutoff at kx = k)
    kzm = xp.sqrt((KS ** 2 - KX[None, :] ** 2).astype(onp.complex128))
    Phalf0 = xp.exp(1j * (kzm - KS) * (dz / 2)).astype(c64)               # (K,N)
    print(f'wide-angle propagator; grid kx_max/k = {onp.pi / dx / ks.max():.2f}')
    assert onp.pi / dx > 1.05 * ks.max(), 'grid too coarse to resolve kx = k: increase --N'
else:
    Phalf0 = xp.exp(-1j * KX[None, :] ** 2 / (2 * KS) * (dz / 2)).astype(c64)  # (K,N) paraxial

def absorber(thc):
    # smooth k-space absorber: removes propagation angles |kx/k| > thc (applied every half step)
    if thc <= 0: return Phalf0
    th = xp.abs(KX[None, :] / KS)
    m = xp.exp(-(xp.clip(th - thc, 0, None) / a.thtaper) ** 2)
    return (Phalf0 * m).astype(c64)
# U0 = exp(-i k x^2/(2 q0)) with this propagator convention: q0 = zf + i zR converges to a waist at z = +zf;
# q0 = -zf + i zR (original runs) diverges from a virtual waist at z = -zf
q0 = (a.zf + 1j * zR) if a.focus == 'true' else ((0 - a.zf) + 1j * zR)
U0 = xp.exp(-1j * KS * X[None, :] ** 2 / (2 * q0)).astype(c64)
U0 /= xp.sqrt((xp.abs(U0) ** 2).sum(axis=1, keepdims=True) * dx)
win = onp.ones(N, f32); e = onp.abs(x) > 0.8 * Lx / 2
win[e] = onp.exp(-((onp.abs(x[e]) - 0.8 * Lx / 2) / 60.0) ** 2)
WIN = xp.asarray(win)
TAUS = xp.asarray(taus.astype(f32))
scale = (KS / k0).astype(f32)                                              # phase scales with k
carrier = xp.exp(2j * xp.asarray(ks)[None, :] * xp.asarray(zc)[:, None]).astype(c64)  # (nz,K)

# gate synthesis matrix M[g,j,k] (spectral mode)
if K > 1:
    nb = int(round(a.blur_back / dz)); nf = int(onp.ceil(3 * a.lc / dz))
    jj = onp.arange(nz)
    mask = ((jj[None, :] >= jj[:, None] - nb) & (jj[None, :] <= jj[:, None] + nf)).astype(f32)
    M = (Sk[None, None, :] * onp.exp(-2j * ks[None, None, :] * zc[:, None, None])) * mask[:, :, None]
    M = xp.asarray(M.astype(c64))                                          # (nz,nz,K)


def run_batch(rng, B, mus_um, indep, Phalf):
    sig2 = mus_um * dz
    # Gaussian-correlated screen spectrum, <phi^2> = sig2, corr exp(-s^2/rho0^2)
    amp = xp.asarray(onp.sqrt(sig2 * onp.sqrt(onp.pi) * rho0 / dx * onp.exp(-(kx * rho0) ** 2 / 4)).astype(f32))
    def screen():
        w = (rng.standard_normal((B, N), dtype=f32) + 1j * rng.standard_normal((B, N), dtype=f32)) * onp.sqrt(N)   # real part then has variance sig2
        return xp.asarray(w.astype(c64)) * amp
    Ua = xp.broadcast_to(U0, (B, T, K, N)).copy()
    Ub = Ua.copy() if indep else None
    s = xp.zeros((B, nz, T, K), c64)
    for j in range(nz):
        sh = xp.exp(-1j * xp.outer(TAUS * float(vz[j]), KX)).astype(c64)  # (T,N) translation x -> x - v tau
        A = screen()
        pa = xp.real(xp.fft.ifft(A[:, None, :] * sh[None], axis=-1)).astype(f32)   # (B,T,N)
        eta = xp.asarray(((rng.standard_normal((B, N), dtype=f32) + 1j * rng.standard_normal((B, N), dtype=f32))).astype(c64))
        et = xp.fft.ifft(xp.fft.fft(eta, axis=-1)[:, None, :] * sh[None], axis=-1)  # (B,T,N)
        Ua = xp.fft.ifft(xp.fft.fft(Ua, axis=-1) * Phalf, axis=-1)
        Ua *= xp.exp(1j * scale[None, None] * pa[:, :, None, :])
        Ua = xp.fft.ifft(xp.fft.fft(Ua, axis=-1) * Phalf, axis=-1) * WIN
        if indep:
            assert Ub is not None
            Bs = screen()
            pb = xp.real(xp.fft.ifft(Bs[:, None, :] * sh[None], axis=-1)).astype(f32)
            Ub = xp.fft.ifft(xp.fft.fft(Ub, axis=-1) * Phalf, axis=-1)
            Ub *= xp.exp(1j * scale[None, None] * pb[:, :, None, :])
            Ub = xp.fft.ifft(xp.fft.fft(Ub, axis=-1) * Phalf, axis=-1) * WIN
            prod = Ua * Ub
        else:
            prod = Ua * Ua
        s[:, j] = (prod * et[:, :, None, :]).sum(axis=-1) * dx * carrier[j][None, None, :]
    if K == 1:
        return s[..., 0]                                                    # (B,nz,T): ideal gate
    return xp.einsum('bjtk,gjk->bgt', s, M)                                 # (B,nz,T): synthesised A-scan


for thc, mus, pair in [(t, m, q) for t in a.thcut for m in a.mus for q in a.pair]:
        Phalf = absorber(thc)
        indep = pair == 'indep'
        tag = f'mus{mus:g}_{pair}_nk{K}' + (f'_th{thc:g}_N{N}' if thc > 0 or N != 8192 else '') + ('_wide' if a.prop == 'wide' else '') + ('_ftrue' if a.focus == 'true' else '')
        rng = onp.random.default_rng(a.seed + int(mus * 100) + (7 if indep else 0) + K)
        acc = xp.zeros((nz, T), c64); p0 = xp.zeros(nz, f32); done = 0; t0 = time.time()
        while done < a.nreal:
            B = min(a.batch, a.nreal - done)
            Ab = run_batch(rng, B, mus * 1e-3, indep, Phalf)
            acc += (Ab[:, :, :1] * Ab.conj()).sum(axis=0)
            p0 += (xp.abs(Ab[:, :, 0]) ** 2).sum(axis=0)
            done += B
            print(f'{tag}: {done}/{a.nreal}  {time.time() - t0:.0f} s', flush=True)
        get = (lambda v: v.get()) if GPU else (lambda v: v)
        onp.savez(os.path.join(a.out, tag + '.npz'), acc=get(acc), p0=get(p0), taus=taus, zc=zc, vz=vz,
                  rho0=rho0, mus=mus, g=a.g, nk=K, lc=a.lc, nreal=a.nreal, thcut=thc, N=N, dx=dx, prop=a.prop,
                  focus=a.focus, dz=dz, w0=a.w0, zf=a.zf, Dch=a.Dch, vmax=a.vmax, Lx=Lx)
        json.dump(vars(a), open(os.path.join(a.out, 'run_args.json'), 'w'), indent=1)
print('done; GPU =', GPU)
