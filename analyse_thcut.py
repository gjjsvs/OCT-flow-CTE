"""Analyse the angular-absorber sweep (run_thcut.bat).
Plots 1/tau_c vs depth for each cutoff, ungated (nk=1) and gated (nk=96), and the ratio to the 0.5 rad case."""
import sys, os, glob, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

d = sys.argv[1] if len(sys.argv) > 1 else 'results_thcut'

def rate(z):
    G = np.abs(z['acc'] / z['p0'][:, None]); t = z['taus']; r = np.full(len(G), np.nan)
    for j, g in enumerate(G):
        i = np.where(g < np.exp(-1))[0]
        if len(i) == 0 or i[0] == 0: continue
        i = i[0]; y1, y2 = np.log(-np.log(min(g[i - 1], 0.999))), np.log(-np.log(g[i]))
        x1, x2 = np.log(t[i - 1]), np.log(t[i])
        r[j] = 1 / np.exp(x1 + (0 - y1) * (x2 - x1) / (y2 - y1)) if y2 != y1 else 1 / t[i]
    return r

R = {}
for f in glob.glob(os.path.join(d, '*.npz')):
    z = np.load(f)
    R[(float(z['mus']), int(z['nk']), float(z['thcut']))] = (z['zc'], rate(z), z['p0'])
mus_l = sorted({k[0] for k in R}); th_l = sorted({k[2] for k in R})
cm = plt.get_cmap('viridis'); col = {t: cm(i / max(1, len(th_l) - 1)) for i, t in enumerate(th_l)}
lab = lambda t: 'no cut' if t == 0 else f'{t:g} rad'
ref = lambda m, nk: R.get((m, nk, 0.5)) or R.get((m, nk, 0.0))

fig, ax = plt.subplots(2, len(mus_l), figsize=(6 * len(mus_l), 8), squeeze=False)
lines = ['# Angular-absorber sweep: median 1/tau_c (1/s) per depth band\n']
bands = [(0.1, 0.5), (0.5, 1.0), (1.0, 1.5), (1.5, 1.9)]
for c, m in enumerate(mus_l):
    for nk, ls in [(1, '--'), (96, '-')]:
        rf = ref(m, nk)
        for t in th_l:
            if (m, nk, t) not in R: continue
            zc, r, p0 = R[(m, nk, t)]
            ax[0, c].semilogy(zc / 1e3, r, ls, color=col[t], label=f'{"gated" if nk > 1 else "ungated"}, {lab(t)}')
            if rf is not None: ax[1, c].plot(zc / 1e3, r / rf[1], ls, color=col[t])
            lines.append(f'mus={m:g} nk={nk} {lab(t)}: ' + '  '.join(
                f'{a}-{b} mm: {np.nanmedian(r[(zc/1e3 >= a) & (zc/1e3 < b)]):.0f}' for a, b in bands))
    zl = 5 / m
    for a_ in ax[:, c]:
        if zl < 2: a_.axvspan(zl, 2, color='0.92', zorder=0)
        a_.set_xlim(0, 2); a_.set_xlabel('depth z (mm)')
    ax[0, c].set_title(f'µs = {m:g}/mm, g = 0.98 (shaded: µs z > 5)'); ax[0, c].set_ylabel('1/τ_c (s⁻¹)')
    ax[0, c].set_ylim(10, 1e5); ax[0, c].legend(fontsize=7, ncol=2)
    ax[1, c].axhline(1, color='0.5', lw=.8); ax[1, c].set_ylim(0.5, 1.5)
    ax[1, c].set_ylabel('rate / rate(0.5 rad)'); ax[1, c].set_title('solid: gated, dashed: ungated')
fig.tight_layout(); fig.savefig(os.path.join(d, 'thcut_rates.png'), dpi=130)
open(os.path.join(d, 'SUMMARY_thcut.md'), 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
