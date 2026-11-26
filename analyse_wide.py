"""Compare paraxial (no cutoff) and wide-angle (physical cutoff kx = k) split-step runs.
Usage: python analyse_wide.py results_wide [results_thcut]"""
import sys, os, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

d = sys.argv[1] if len(sys.argv) > 1 else 'results_wide'
dt = sys.argv[2] if len(sys.argv) > 2 else 'results_thcut'


def rate(z):
    G = np.abs(z['acc'] / z['p0'][:, None]); t = z['taus']; r = np.full(len(G), np.nan)
    for j, g in enumerate(G):
        i = np.where(g < np.exp(-1))[0]
        if len(i) == 0 or i[0] == 0: continue
        i = i[0]; y1, y2 = np.log(-np.log(min(g[i - 1], 0.999))), np.log(-np.log(g[i]))
        x1, x2 = np.log(t[i - 1]), np.log(t[i])
        r[j] = 1 / np.exp(x1 + (0 - y1) * (x2 - x1) / (y2 - y1)) if y2 != y1 else 1 / t[i]
    return r


runs = [('paraxial, no cutoff', os.path.join(d, 'mus5_corr_nk1_th0_N16384.npz'), 'C0', '-'),
        ('wide-angle, cutoff at kx = k', os.path.join(d, 'mus5_corr_nk1_th0_N16384_wide.npz'), 'C3', '-'),
        ('paraxial, 0.5 rad absorber', os.path.join(dt, 'mus5_corr_nk1_th0.5_N16384.npz'), '0.5', ':'),
        ('paraxial, 0.3 rad absorber', os.path.join(dt, 'mus5_corr_nk1_th0.3_N16384.npz'), '0.7', ':')]
R = {}
for lab, f, c, ls in runs:
    if os.path.exists(f):
        z = np.load(f); R[lab] = (z, rate(z), c, ls)
    else:
        print('missing', f)

par, wid = 'paraxial, no cutoff', 'wide-angle, cutoff at kx = k'
fig, ax = plt.subplots(2, 2, figsize=(12, 8))
for lab, (z, r, c, ls) in R.items():
    zc = z['zc'] / 1e3
    ax[0, 0].semilogy(zc, r, ls, color=c, label=lab)
    ax[0, 1].semilogy(zc, z['p0'] / z['p0'][2], ls, color=c, label=lab)
    if par in R: ax[1, 0].plot(zc, r / R[par][1], ls, color=c, label=lab)
for a_ in [ax[0, 0], ax[0, 1], ax[1, 0]]:
    a_.axvspan(1.0, 2.0, color='0.93', zorder=0); a_.set_xlim(0, 2); a_.set_xlabel('depth z (mm)')
ax[0, 0].set_ylabel('1/τ_c (s⁻¹)'); ax[0, 0].set_ylim(10, 2e4); ax[0, 0].legend(fontsize=8)
ax[0, 0].set_title('µs = 5/mm, g = 0.98, ungated, shared screens (shaded: µs z > 5)')
ax[0, 1].set_ylabel('signal power (rel.)'); ax[0, 1].set_title('backscattered signal power vs depth')
ax[1, 0].axhline(1, color='0.5', lw=.8); ax[1, 0].set_ylim(0.4, 1.4)
ax[1, 0].set_ylabel('rate / rate(paraxial, no cutoff)')
# |G(tau)| at selected depths
for zz, m in [(500, 'o'), (1000, 's'), (1500, '^'), (1900, 'v')]:
    for lab, sty in [(par, '-'), (wid, '--')]:
        if lab not in R: continue
        z = R[lab][0]; j = int(np.argmin(np.abs(z['zc'] - zz)))
        G = np.abs(z['acc'][j] / z['p0'][j])
        ax[1, 1].semilogx(z['taus'][1:] * 1e6, G[1:], sty, marker=m, ms=3, color='C3' if lab == wid else 'C0',
                          label=f'{zz / 1e3:g} mm, {"wide" if lab == wid else "paraxial"}')
ax[1, 1].axhline(np.exp(-1), color='0.5', lw=.8); ax[1, 1].set_xlabel('τ (µs)'); ax[1, 1].set_ylabel('|G(τ)|')
ax[1, 1].legend(fontsize=7, ncol=2); ax[1, 1].set_title('correlation decay (solid: paraxial, dashed: wide)')
fig.tight_layout(); fig.savefig(os.path.join(d, 'wide_vs_paraxial.png'), dpi=130)

bands = [(0.1, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0), (1.0, 1.25), (1.25, 1.5), (1.5, 1.75), (1.75, 1.95)]
lines = ['# Wide-angle vs paraxial split-step, mus = 5/mm, ungated, shared screens', '',
         'median 1/tau_c (1/s) per depth band; last column group = ratio to paraxial no-cutoff', '']
hdr = 'band (mm) | ' + ' | '.join(R.keys())
lines += [hdr]
for a, b in bands:
    row = []
    for lab, (z, r, c, ls) in R.items():
        s = (z['zc'] / 1e3 >= a) & (z['zc'] / 1e3 < b)
        row.append(np.nanmedian(r[s]))
    rp = row[list(R).index(par)] if par in R else np.nan
    lines.append(f'{a:.2f}-{b:.2f} | ' + ' | '.join(f'{v:.0f} ({v / rp:.2f})' for v in row))
if par in R and wid in R:
    pz, pw = R[par][0]['p0'], R[wid][0]['p0']
    lines += ['', 'signal power ratio wide/paraxial at 0.5, 1.0, 1.5, 1.9 mm: ' +
              ', '.join(f'{pw[j] / pz[j]:.2f}' for j in [50, 100, 150, 190])]
open(os.path.join(d, 'SUMMARY_wide.md'), 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
