"""Model D (correlation diffusion) against the gated MC and model C at the true profile (CPU; Claude, 1 Dec 2026).

Cases: blood with the matched backdrop (MC and model C to 6 mm), static backdrop and skewed profile (MC to 6 mm,
model C to 3 mm). Per gate: decorrelation rate (1/e point of |g|) of model D and model C divided by the MC's, band means
(geometric); the shape of the signal G(Z_g, 0) of model D against the MC power P0 (model D has no absolute scale: one
factor, fitted over 3-4 mm, matched case); and |g(tau)| at four depths. Writes <out>.png and <out>.md.
Usage: python compare_model_d.py [--out results_modelD/compare_d]
"""
import os, sys, math, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ehf_core import rate
from model_d import CorrDiff
from run_model_c import _medium
from invert_global import vprof

INK, GRID = '#191919', '#666666'
CMC, CC, CD = '#191919', '#1b64be', '#f47230'
p = argparse.ArgumentParser()
p.add_argument('--out', default='results_modelD/compare_d')
p.add_argument('--sigma-min', type=float, default=None)
a = p.parse_args()
os.makedirs(os.path.dirname(a.out), exist_ok=True)
pdf, med = _medium('blood', 0.49, 2000.0)
CASES = [('matched', 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz', 'results_modelC/deep6_blood/modelC_blood_th20_n26.npz',
          'matched', 0.0),
         ('static', 'results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz',
          'results_modelC/case_static/modelC_blood_th20_n26.npz', 'static', 0.0),
         ('skew 0.8', 'results_mcG12_cases/mcC_GX_blood_skew0.8_zg6000_cap15.npz',
          'results_modelC/deep_skew/modelC_blood_th20_n26.npz', 'matched', 0.8)]
BANDS = [(1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000), (3000, 4000), (4000, 5000), (5000, 6000)]


def g_of(G):
    G = np.abs(G); return G / G[:, :1]


def bandmean(Z, r):
    out = []
    for b0, b1 in BANDS:
        m = (Z > b0) & (Z <= b1) & np.isfinite(r)
        out.append(math.exp(np.mean(np.log(r[m]))) if m.sum() > 2 else np.nan)
    return out


L = ['# Model D (correlation diffusion) and model C against the gated MC, true profile\n',
     'Rate = 1/e point of |g(tau)|; ratio model / MC, geometric band means over the gates (50 um). Model C: theta_c 20, '
     '2^26 chains (seed 2); to 6 mm only for the matched case. Model D: no fitted parameter.\n',
     '| case | model | ' + ' | '.join(f'{b0 / 1e3:g}-{b1 / 1e3:g} mm' for b0, b1 in BANDS) + ' |',
     '|---|---|' + '---|' * len(BANDS)]
fig, ax = plt.subplots(2, 2, figsize=(13, 9))
res = {}
for name, fmc, fc, bottom, skew in CASES:
    o = np.load(fmc, allow_pickle=True); taus = o['taus']
    Zm = o['Z']; sel = np.arange(9, len(Zm), 10)                          # every 50 um
    Z = Zm[sel]; gm = g_of(o['G'][sel]); rm = rate(gm, taus)
    vf = (lambda z, s=skew: vprof(z, skew=s))
    M = CorrDiff(med.mus, pdf, vf, bottom=bottom, sigma_min=a.sigma_min)
    GD = M.G(Z, taus); gd = g_of(GD); rd = rate(gd, taus)
    C = np.load(fc, allow_pickle=True); Zc = C['Zg']; gc = g_of(C['G']); rc = rate(gc, C['taus'])
    rci = np.interp(Z, Zc, rc, right=np.nan)
    res[name] = (Z, rm, rd, rci, gm, gd, Zc, gc, GD, np.real(o['P0'])[sel], taus)
    L.append(f'| {name} | model D | ' + ' | '.join(f'{x:.3f}' for x in bandmean(Z, rd / rm)) + ' |')
    L.append(f'| {name} | model C | ' + ' | '.join(f'{x:.3f}' if np.isfinite(x) else '-' for x in bandmean(Z, rci / rm)) + ' |')
    print(name, 'done', flush=True)
# panel (a): rate ratios
cols = {'matched': '-', 'static': '--', 'skew 0.8': ':'}
for name in res:
    Z, rm, rd, rci = res[name][:4]
    ax[0, 0].plot(Z / 1e3, rd / rm, color=CD, ls=cols[name], lw=1.5, label=f'model D, {name}')
    ax[0, 0].plot(Z / 1e3, rci / rm, color=CC, ls=cols[name], lw=1.2, label=f'model C, {name}')
ax[0, 0].axhline(1, color=GRID, lw=0.8); ax[0, 0].set_ylim(0.5, 1.6); ax[0, 0].set_xlim(0, 6)
ax[0, 0].set_ylabel('rate model / MC'); ax[0, 0].set_title('(a) decorrelation rate, model / MC', loc='left', fontsize=10)
ax[0, 0].legend(fontsize=7.5, frameon=False, ncol=2, loc='upper right')
# panel (b): absolute rates
for name in res:
    Z, rm, rd = res[name][:3]
    ax[0, 1].plot(Z / 1e3, rm / 1e3, color=CMC, ls=cols[name], lw=1.2, label=f'MC, {name}')
    ax[0, 1].plot(Z / 1e3, rd / 1e3, color=CD, ls=cols[name], lw=1.5, label=f'model D, {name}')
ax[0, 1].set_ylabel('rate (1/ms)'); ax[0, 1].set_xlim(0, 6)
ax[0, 1].set_title('(b) decorrelation rate', loc='left', fontsize=10); ax[0, 1].legend(fontsize=7.5, frameon=False, ncol=2)
# panel (c): signal shape, scale fitted over 3-4 mm in the matched case
Z, _, _, _, _, _, _, _, GD, P0 = res['matched'][:10]
m = (Z > 3000) & (Z <= 4000)
k = math.exp(np.mean(np.log(P0[m] / np.abs(GD[m, 0]))))
for name in res:
    Z, GD, P0 = res[name][0], res[name][8], res[name][9]
    ax[1, 0].semilogy(Z / 1e3, P0, color=CMC, ls=cols[name], lw=1.2, label=f'MC, {name}')
    ax[1, 0].semilogy(Z / 1e3, k * np.abs(GD[:, 0]), color=CD, ls=cols[name], lw=1.5, label=f'model D x {k:.3g}, {name}')
ax[1, 0].set_xlim(0, 6); ax[1, 0].set_ylabel('G(Z_g, 0)')
ax[1, 0].set_title('(c) signal; model D scaled once (matched, 3-4 mm)', loc='left', fontsize=10)
ax[1, 0].legend(fontsize=7.5, frameon=False, ncol=2)
L += ['', 'Signal shape: model D G(Z_g, 0) times one factor (fitted over 3-4 mm, matched case) / MC P0, band means:', '',
      '| case | ' + ' | '.join(f'{b0 / 1e3:g}-{b1 / 1e3:g} mm' for b0, b1 in BANDS) + ' |', '|---|' + '---|' * len(BANDS)]
for name in res:
    Z, GD, P0 = res[name][0], res[name][8], res[name][9]
    L.append(f'| {name} | ' + ' | '.join(f'{x:.3f}' for x in bandmean(Z, k * np.abs(GD[:, 0]) / P0)) + ' |')
# panel (d): |g(tau)| at four depths, matched case
Z, rm, rd, rci, gm, gd, Zc, gc, GD, P0, taus = res['matched']
for zz, lw in ((1500, 0.9), (2500, 1.2), (4000, 1.5), (5500, 1.8)):
    i = np.argmin(abs(Z - zz)); j = np.argmin(abs(Zc - zz))
    ax[1, 1].semilogx(taus[1:] * 1e3, gm[i, 1:], color=CMC, lw=lw)
    ax[1, 1].semilogx(taus[1:] * 1e3, gd[i, 1:], color=CD, lw=lw, ls='--')
    ax[1, 1].semilogx(taus[1:] * 1e3, gc[j, 1:], color=CC, lw=lw, ls=':')
ax[1, 1].plot([], [], color=CMC, label='MC'); ax[1, 1].plot([], [], color=CD, ls='--', label='model D')
ax[1, 1].plot([], [], color=CC, ls=':', label='model C')
ax[1, 1].set_xlabel('tau (ms)'); ax[1, 1].set_ylabel('|g(tau)|'); ax[1, 1].set_xlim(1e-3, 1)
ax[1, 1].set_title('(d) |g(tau)|, matched, Z_g = 1.5 / 2.5 / 4 / 5.5 mm (thin to thick)', loc='left', fontsize=10)
ax[1, 1].legend(fontsize=8, frameon=False)
for x in ax.ravel():
    x.grid(alpha=0.25, lw=0.6)
    for sp in ('top', 'right'):
        x.spines[sp].set_visible(False)
for x in (ax[0, 0], ax[0, 1], ax[1, 0]):
    x.set_xlabel('gate depth Z_g (mm)'); x.axvline(2.0, color=GRID, lw=0.8, ls=':')
fig.tight_layout(); fig.savefig(a.out + '.png', dpi=130)
open(a.out + '.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('\n'.join(L))
