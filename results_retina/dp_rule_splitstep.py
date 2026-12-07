"""Double-passage rule against the 2D split-step runs (results/mus*_{corr,indep}_nk1.npz, 16 Oct 2026).

Rule (circular-Gaussian scattered field, deterministic coherent part c):
    <U(x,0)^2 U*(x',tau)^2> = 2 Gamma(x,x';tau)^2 - c(x)^2 c*(x')^2
so the shared-path (corr) signal is G_corr = 2 G_indep - G_bal, with G_indep the independent-leg signal (the EHF's
quantity) and G_bal the ballistic round trip. Both runs are Monte Carlo over the same screen statistics with different
seeds. G_bal is computed here by free propagation of the runs' beam with the same grid, propagator and window,
attenuated by the screens' mean field exp(-mus dz / 2) per screen.

    python results_retina/dp_rule_splitstep.py results_retina/dp_rule_splitstep.md
"""
import os, sys; sys.path.insert(0, os.getcwd())
import numpy as np
from ehf_core import rate

o = open(sys.argv[1], 'w', encoding='utf-8')
lam0, n = 1.31, 1.326
k0 = 2 * np.pi * n / lam0
rows = []
for mus in (1, 2.5, 5, 10):
    C = np.load(f'results/mus{mus:g}_corr_nk1.npz', allow_pickle=True)
    I = np.load(f'results/mus{mus:g}_indep_nk1.npz', allow_pickle=True)
    get = lambda key, dflt: C[key].item() if key in C.files else dflt   # the Oct runs predate these keys: CLI defaults then
    N, Lx, dz, w0, zf = int(get('N', 8192)), float(get('Lx', 4096.0)), float(get('dz', 10.0)), float(get('w0', 30.0)), float(get('zf', 1000.0))
    focus, prop = str(get('focus', 'virtual')), str(get('prop', 'parax'))
    assert np.allclose(np.diff(C['zc']), dz)
    assert prop == 'parax'
    taus, zc, vz = C['taus'], C['zc'], C['vz']
    dx = Lx / N
    x = (np.arange(N) - N / 2) * dx
    kx = 2 * np.pi * np.fft.fftfreq(N, dx)
    zR = np.pi * w0 ** 2 * n / lam0
    q0 = (zf + 1j * zR) if focus == 'true' else (-zf + 1j * zR)
    U = np.exp(-1j * k0 * x ** 2 / (2 * q0)); U /= np.sqrt((np.abs(U) ** 2).sum() * dx)
    Ph = np.exp(-1j * kx ** 2 / (2 * k0) * (dz / 2))
    win = np.ones(N); e = np.abs(x) > 0.8 * Lx / 2
    win[e] = np.exp(-((np.abs(x[e]) - 0.8 * Lx / 2) / 60.0) ** 2)
    nz = len(zc)
    Gb = np.zeros((nz, len(taus)), complex)
    for j in range(nz):
        U = np.fft.ifft(np.fft.fft(U) * Ph); U = np.fft.ifft(np.fft.fft(U) * Ph) * win
        c = U * np.exp(-(j + 1) * mus * 1e-3 * dz / 2)
        q = c ** 2; Q = np.fft.fft(q)
        for it, t in enumerate(taus):
            qs = np.fft.ifft(Q * np.exp(1j * kx * vz[j] * t))          # q(x + v tau)
            Gb[j, it] = 2 * dx ** 2 * np.sum(q * np.conj(qs))
    Gc = C['acc'] / float(C['nreal']); Gi = I['acc'] / float(I['nreal'])
    Gr = 2 * Gi - Gb
    print(f'mus {mus:g}: P_bal / P_indep at the first planes', np.round(np.real(Gb[:3, 0] / Gi[:3, 0]), 4),
          ' expected about exp(-mus z) share of ballistic light', flush=True)
    for j in range(nz):
        if (j + 1) % 10 and j not in (0, 2, 4):
            continue
        gc, gi, gr = (np.abs(G[j]) / np.abs(G[j, 0]) for G in (Gc, Gi, Gr))
        rc, ri, rr = (rate(gg[None], taus)[0] for gg in (gc, gi, gr))
        rows.append((mus, zc[j], mus * zc[j] / 1000, float(np.real(Gb[j, 0] / Gi[j, 0])),
                     float(np.real(Gc[j, 0] / Gi[j, 0])), float(np.real(Gr[j, 0] / Gi[j, 0])), ri, rc, rr,
                     float(np.max(np.abs(gr - gc)))))
o.write('# Double-passage rule against the 2D split-step (shared vs independent screens)\n\n'
        'Produced by dp_rule_splitstep.py. Split-step runs of 16 Oct 2026 (results/, monochromatic, Gaussian phase '
        'screens, g = 0.98, Poiseuille flow in a 2 mm channel, all layers moving). Rule: G_corr = 2 G_indep - G_bal. '
        'Powers are relative to the independent-leg run at tau = 0; rates are 1/e rates (1/s).\n\n'
        '| mus (1/mm) | Z (um) | mus Z | P_bal / P_indep | P_corr / P_indep (run) | P_rule / P_indep | rate indep | '
        'rate corr (run) | rate rule | max abs(g_rule - g_corr) |\n|' + '---|' * 10 + '\n')
for r in rows:
    o.write(f'| {r[0]:g} | {r[1]:.0f} | {r[2]:.2f} | {r[3]:.3f} | {r[4]:.3f} | {r[5]:.3f} | {r[6]:.0f} | {r[7]:.0f} | '
            f'{r[8]:.0f} | {r[9]:.3f} |\n')
o.close()
print('done')
