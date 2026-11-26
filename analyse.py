"""
Analyse splitstep_gpu.py results.
  python analyse.py results          -> figures in results/
Figures
  rates_vs_depth.png   : 1/tau_c vs depth for every mus (corr solid, indep dashed), closed-form quadratic dotted
  ratio_vs_musz.png    : corr/indep rate ratio and sim/closed-form ratio vs optical depth mus*z
  blur_effect.png      : spectral (axial blur) vs monochromatic rates, if nk>1 files exist
"""
import sys, glob, os, re
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

d = sys.argv[1] if len(sys.argv) > 1 else 'results'
files = sorted(glob.glob(os.path.join(d, 'mus*_*_nk*.npz')))
R = {}
for f in files:
    m = re.search(r'mus([\d.]+)_(corr|indep)_nk(\d+)', f)
    assert m is not None, f
    R[(float(m.group(1)), m.group(2), int(m.group(3)))] = np.load(f)


def rate(z):
    G = np.abs(z['acc'] / z['p0'][:, None]); t = z['taus']; r = np.full(len(G), np.nan)
    for j, g in enumerate(G):
        i = np.where(g < np.exp(-1))[0]
        if len(i) == 0 or i[0] == 0: continue
        i = i[0]; y1, y2 = np.log(-np.log(min(g[i - 1], 0.999))), np.log(-np.log(g[i]))
        x1, x2 = np.log(t[i - 1]), np.log(t[i])
        r[j] = 1 / np.exp(x1 + (0 - y1) * (x2 - x1) / (y2 - y1)) if y2 != y1 else 1 / t[i]
    return r


def closed_form(z, mus_mm, P):
    zc, vz, rho0 = z['zc'], z['vz'], float(z['rho0']); mus = mus_mm * 1e-3; dz = zc[1] - zc[0]; out = []
    for b in range(len(zc)):
        if b == 0: out.append(0); continue
        s = zc[b] - zc[:b + 1]; y = vz[:b + 1] - vz[b]; w = np.full(b + 1, dz); w[-1] /= 2
        c = np.sum(w * y * s) / np.sum(w * s * s); out.append(mus * np.sum(w * (y - c * s) ** 2))
    return np.sqrt(P * np.array(out) / rho0 ** 2)


sm = lambda a, m=5: np.convolve(np.nan_to_num(a), np.ones(m) / m, 'same')
mus_list = sorted({k[0] for k in R})
cols = {m: f'C{i}' for i, m in enumerate(mus_list)}

# 1. rates vs depth (monochromatic)
fig, ax = plt.subplots(figsize=(8, 5.6))
for m in mus_list:
    for pair, ls in [('corr', '-'), ('indep', '--')]:
        if (m, pair, 1) in R:
            z = R[(m, pair, 1)]; ax.semilogy(z['zc'] / 1e3, sm(rate(z)), color=cols[m], ls=ls,
                                             label=f'µs={m:g}/mm, {"shared" if pair=="corr" else "independent"} screens')
    if 5/m*1e3 < 2000: ax.axvline(5/m, color=cols[m], lw=.8, alpha=.6)
    if (m, 'indep', 1) in R:
        z = R[(m, 'indep', 1)]; ax.semilogy(z['zc'] / 1e3, closed_form(z, m, 4), color=cols[m], ls=':', lw=1)
ax.set_xlabel('depth z (mm)'); ax.set_ylabel('1/τ_c (s⁻¹)'); ax.set_xlim(0, 2); ax.set_ylim(10, 1e5)
ax.set_title('Split-step decorrelation rate (dotted: closed form, independent paths;\nthin vertical lines: µs z = 5, paraxial limit for g = 0.98)', fontsize=10)
ax.legend(fontsize=7, ncol=2, loc='upper center', bbox_to_anchor=(0.5, -0.12)); fig.tight_layout()
fig.savefig(os.path.join(d, 'rates_vs_depth.png'), dpi=150)

# 2. ratios vs mus*z
fig, ax = plt.subplots(1, 2, figsize=(11, 4.8))
for m in mus_list:
    if (m, 'corr', 1) in R and (m, 'indep', 1) in R:
        zc = R[(m, 'corr', 1)]['zc']; rc, ri = sm(rate(R[(m, 'corr', 1)])), sm(rate(R[(m, 'indep', 1)]))
        with np.errstate(all='ignore'):
            ax[0].plot(m * zc / 1e3, rc / ri, color=cols[m], label=f'µs={m:g}/mm')
            ax[1].plot(m * zc / 1e3, ri / closed_form(R[(m, 'indep', 1)], m, 4), color=cols[m], label=f'µs={m:g}/mm')
[x_.axvspan(5,20,color='0.9',zorder=0) for x_ in ax]; ax[0].text(5.3,2.7,'paraxial limit\n2µs(1-g)z > 0.2',fontsize=8,color='0.35'); ax[0].axhline(1, color='0.5', lw=.8); ax[0].set_ylim(0, 3); ax[0].set_xlabel('µs z'); ax[0].set_ylabel('rate ratio shared / independent')
ax[1].axhline(1, color='0.5', lw=.8); ax[1].set_ylim(0, 3); ax[1].set_xlabel('µs z'); ax[1].set_ylabel('simulation / closed form (independent)')
for x_ in ax: x_.legend(fontsize=8); x_.set_xscale('log'); x_.set_xlim(0.1, 20)
fig.tight_layout(); fig.savefig(os.path.join(d, 'ratio_vs_musz.png'), dpi=150)

# 3. axial blur
spec = [k for k in R if k[2] > 1]
if spec:
    fig, ax = plt.subplots(figsize=(8, 5))
    for (m, pair, nk) in spec:
        z = R[(m, pair, nk)]; ax.semilogy(z['zc'] / 1e3, sm(rate(z)), color=cols[m], ls='-' if pair == 'corr' else '--',
                                          label=f'µs={m:g}, {pair}, spectral (nk={nk})')
        if (m, pair, 1) in R:
            z1 = R[(m, pair, 1)]; ax.semilogy(z1['zc'] / 1e3, sm(rate(z1)), color='0.5', ls='-' if pair == 'corr' else '--', lw=1,
                                              label=f'µs={m:g}, {pair}, monochromatic')
    ax.set_xlabel('gate depth z (mm)'); ax.set_ylabel('1/τ_c (s⁻¹)'); ax.set_xlim(0, 2)
    ax.set_title('Effect of axial blur (spectral synthesis) on decorrelation rate', fontsize=10)
    ax.legend(fontsize=7.5); fig.tight_layout(); fig.savefig(os.path.join(d, 'blur_effect.png'), dpi=150)

for k, z in sorted(R.items()):
    r = rate(z); zc = z['zc']
    print(k, ' '.join(f'{np.nanmedian(r[(zc > lo) & (zc <= hi)]):7.0f}' for lo, hi in [(0, 250), (250, 500), (500, 1000), (1000, 1500), (1500, 2000)]))
