"""Figure: the jitter of the thin-slab gates from the wavenumber grid of the lateral weight (CPU, a minute; Claude, 9 Dec 2026).

Raw solves of cte_kernel.py (set pshallow, N = 48; Poiseuille, 2 mm channel, 5 mm/s) at GK alpha 0.49 and 1.7 on the standard
grid (3 wavenumbers per octave) and with the extra sets A and B (uniform steps, spacing 0.001 /um from 0.006 to 0.031 /um).
Sliding gate bins of +-25 um every 5 um (the tables hold the gates every 50 um); no noise floor (cte_kernel's gate stage has
one at 1e-4; the difference is below 0.1 %).
-> results_cte/pf/kgrid_jitter.png"""
import os, sys, glob, math
sys.path.insert(0, os.getcwd())
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline
from cte_slab import pgrid
from cte_beam import lateral_weight

T, S, W, NF, HALF = 8000.0, 50.0, 31.5, 16384, 25.0
BLUE, ORANGE, INK, GREY = '#257de0', '#f47230', '#191919', '#666666'
CASES = (('GK alpha 0.49', 'k_pshallow_N48_dz10_k0.16', BLUE), ('GK alpha 1.7', 'k_pshallow_gk1.7_mu35_N48_dz10_k0.16', ORANGE))
p, win = pgrid(T, S); LL = np.arange(NF) * T / NF; ZC = np.arange(300.0, 850.1, 5.0); ZK = 700.0


def load(stem, extra):
    fs = [f for f in sorted(glob.glob(f'results_cte/kernel/{stem}_i*.npz')) if ('_kx' in f) == extra]
    kk = np.unique(np.concatenate([np.load(f)['KK'] for f in fs])); G = np.zeros((len(p), len(kk)), complex); K = np.zeros_like(G); have = np.zeros(G.shape, bool)
    for f in fs:
        d = np.load(f); ik = np.array([int(np.argmin(abs(kk - x))) for x in d['KK']])
        G[np.ix_(d['ip'], ik)] = d['matched900/G0d']; K[np.ix_(d['ip'], ik)] = d['matched900/K'][:, :, 0, 0]; have[np.ix_(d['ip'], ik)] = True
    assert have.all(), stem
    return kk, G, K


def path(X):
    Y = np.zeros((NF // 2 + 1, X.shape[1]), complex); Y[:len(p)] = X * win[:, None]
    return NF / T * np.fft.irfft(Y, n=NF, axis=0) * np.exp(12.0 / T * LL)[:, None]


def binned(F):
    return np.stack([F[(LL > 2 * (z - HALF)) & (LL <= 2 * (z + HALF))].mean(0) for z in ZC])


res = {}
for name, stem, col in CASES:
    k0, G0, K0 = load(stem, False); k1, G1, K1 = load(stem, True)
    ka = np.r_[k0, k1]; o = np.argsort(ka); ka = ka[o]; Fg = [binned(path(G0)), binned(path(np.c_[G0, G1][:, o]))]; Fk = [binned(path(K0)), binned(path(np.c_[K0, K1][:, o]))]
    r = {}
    for tag, kk, fg, fk in (('coarse', k0, Fg[0], Fk[0]), ('fine', ka, Fg[1], Fk[1])):
        g = np.real(lateral_weight(kk, fg.T, W)[0]); m = np.real(lateral_weight(kk, fk.T, W)[0]); r[tag] = dict(kk=kk, G=g, q=m / g, Gk=fg)
    res[name] = r
    print(name, len(k0), len(ka), 'wavenumbers; largest |coarse / fine - 1|: <Omega^2>', f"{100 * np.abs(r['coarse']['q'] / r['fine']['q'] - 1).max():.2f} %, signal {100 * np.abs(r['coarse']['G'] / r['fine']['G'] - 1).max():.2f} %", flush=True)

plt.rcParams.update({'font.size': 9, 'axes.edgecolor': GREY, 'axes.labelcolor': INK, 'xtick.color': GREY, 'ytick.color': GREY, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.color': '#e6e6e6', 'grid.linewidth': 0.6, 'legend.frameon': False})
fig, ax = plt.subplots(2, 2, figsize=(10.5, 7.4)); (a1, a2), (a3, a4) = ax
for name, stem, col in CASES:
    r = res[name]
    a1.plot(ZC, 1e-7 * r['fine']['q'], color=col, lw=2, label=f'{name}, refined grid'); a1.plot(ZC, 1e-7 * r['coarse']['q'], color=col, lw=1.2, ls=(0, (4, 2)), label=f'{name}, standard grid')
    a2.plot(ZC, 100 * (r['coarse']['q'] / r['fine']['q'] - 1), color=col, lw=2, label=name)
    a3.plot(ZC, 100 * (r['coarse']['G'] / r['fine']['G'] - 1), color=col, lw=2, label=name)
    iz = int(np.argmin(abs(ZC - ZK))); kf = np.linspace(0.0, 0.03, 1500); wk = 0.5 * W * W * kf * np.exp(-(kf * W / 2) ** 2)
    for tag, ls, lw in (('fine', '-', 2), ('coarse', (0, (4, 2)), 1.2)):
        kk = r[tag]['kk']; gk = r[tag]['Gk'][iz]; sp = CubicSpline(kk, gk / gk[0], bc_type=((1, 0.0), 'not-a-knot'))
        a4.plot(1e3 * kf, 1e3 * wk * sp(kf), color=col, lw=lw, ls=ls)
        if tag == 'coarse':
            m = kk <= 0.03; a4.plot(1e3 * kk[m], 1e3 * 0.5 * W * W * kk[m] * np.exp(-(kk[m] * W / 2) ** 2) * (gk[m] / gk[0]), 'o', ms=4.5, mfc='white', mec=col, mew=1.2)
a1.set_ylabel(r'$\langle\Omega^2\rangle$ of the gate ($10^7$ s$^{-2}$)'); a1.set_title('Doppler second moment per gate (Poiseuille, 5 mm/s)', loc='left', color=INK, fontsize=9.5)
a1.legend(fontsize=8, loc='upper left')
a2.set_ylabel('standard grid / refined grid - 1 (%)'); a2.set_title(r'Error of $\langle\Omega^2\rangle$ on the standard grid', loc='left', color=INK, fontsize=9.5); a2.legend(fontsize=8, loc='upper left')
a3.set_ylabel('standard grid / refined grid - 1 (%)'); a3.set_title('Error of the gate signal G(Z, 0) on the standard grid', loc='left', color=INK, fontsize=9.5)
for a in (a1, a2, a3): a.set_xlabel('gate depth Z_g (um)'); a.set_xlim(300, 850)
for a in (a2, a3): a.axhline(0.0, color=GREY, lw=0.8); a.set_ylim(-6.5, 6.5)
a4.axhline(0.0, color=GREY, lw=0.8); a4.set_xlim(0, 30); a4.set_xlabel('transverse wavenumber k (1/mm)')
a4.set_ylabel(r'integrand of the lateral weight ($10^{-3}$ um)')
a4.set_title(f'Why: the wavenumber integrand at the {ZK:g} um gate', loc='left', color=INK, fontsize=9.5)
a4.plot([], [], color=GREY, lw=2, label='spline through the refined grid'); a4.plot([], [], color=GREY, lw=1.2, ls=(0, (4, 2)), label='spline through the standard grid')
a4.plot([], [], 'o', ms=4.5, mfc='white', mec=GREY, mew=1.2, label='standard grid points (3 per octave)'); a4.legend(fontsize=8, loc='upper right')
fig.suptitle('Wavenumber grid of the lateral weight: gate-to-gate jitter of the thin-slab results (w = 31.5 um, N = 48)', x=0.012, ha='left', color=INK, fontsize=10.5)
fig.tight_layout(rect=(0, 0, 1, 0.965)); os.makedirs('results_cte/pf', exist_ok=True); fig.savefig('results_cte/pf/kgrid_jitter.png', dpi=170); print('saved results_cte/pf/kgrid_jitter.png')
