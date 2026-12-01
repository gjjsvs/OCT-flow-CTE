"""Model C at the true profile against the gated MC as a function of the number of chains N (Claude, 1 Dec 2026).

Collects every chain count found in the given wide files (wide_<medium>_<tag>.npz in --src): H (N = nchain), Hs (the
first lib_nchain chains, the library's own histogram) and H_cp / n_cp (checkpoints, run_model_c.py --checkpoints).
Each estimate is combined with the n = 1 term (n1_<medium>_th<thc>.npz) as stage_combine does, and compared with the
gated MC per gate: rate ratio C / MC (1/e rate), signal ratio C / MC (absolute scale, as compare_legdiff.py), and
chi2 per point of |g| against the MC data with the fit's noise sigma(Z) (invert_model_c.load_data). Where two seeds
have the same N, the chain noise of one estimate is half the chi2 per point of their difference.
Writes <out>.png and <out>.md.
Usage: python plot_chain_conv.py --src results_modelC/deep6_blood --wide th20_n26cp th20_n26s3cp [--show 22 24 25 26]
       --out results_modelC/deep6_blood/fwd_chain_conv
"""
import os, math, argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ehf_core import rate, NIDX, LAM0
from model_b import p_per_sr
from run_model_c import _medium
import invert_model_c as IMC

INK, GRID = '#191919', '#666666'
BLUE = ['#84b9f3', '#338ced', '#1b64be', '#0e3d7e']             # N (ordinal), reference blue steps 250/400/550/700
ORANGE = ['#f28a52', '#e0661f', '#b04a12', '#6e2c0b']           # depth bands (second ordinal context)
BANDS = [(300, 1000), (1000, 1600), (1600, 2000), (2000, 2500), (2500, 3000), (3000, 4000), (4000, 5000), (5000, 6000)]
CBANDS = [(0, 1000), (1000, 2000), (2000, 3000), (3000, 6000)]  # panel (c)

p = argparse.ArgumentParser()
p.add_argument('--src', default='results_modelC/deep6_blood')
p.add_argument('--ref', default='results_mcG12')
p.add_argument('--suffix', default='_zg6000_cap15')
p.add_argument('--medium', default='blood')
p.add_argument('--thc', default='20')
p.add_argument('--wide', nargs='+', required=True, help='tags of wide_<medium>_<tag>.npz')
p.add_argument('--show', nargs='+', type=int, default=[22, 24, 25, 26], help='log2 N shown in the profile panels')
p.add_argument('--zmax', type=float, default=6000.0)
p.add_argument('--title', default='blood, theta_c 20 deg, matched backdrop')
p.add_argument('--out', default='results_modelC/deep6_blood/fwd_chain_conv')
a = p.parse_args()

o = np.load(os.path.join(a.ref, f'mcC_GX_{a.medium}{a.suffix}.npz'), allow_pickle=True)
Zm, taus, P0 = o['Z'], o['taus'], np.real(o['P0'])
rm = rate(np.abs(o['G']) / np.abs(o['G'][:, :1]), taus)
pdf, med = _medium(a.medium, 0.49, 2000.0)
sig_c = float(o['fwhm_gate']) / (2 * math.sqrt(2 * math.log(2)))
scale = med.mus * 1e-3 * p_per_sr(pdf)[-1] * (LAM0 / NIDX) ** 2 * sig_c * math.sqrt(2 * math.pi)
N1 = np.load(os.path.join(a.src, f'n1_{a.medium}_th{a.thc}.npz'))
Zg, G1 = N1['Zg'], N1['G1']
Zp, _, gd, sig, _ = IMC.load_data(os.path.join(a.ref, f'mcC_GX_{a.medium}{a.suffix}.npz'), float(Zg.max()), 50.0)
assert np.allclose(Zp, Zg)

est = {}                                                        # (seed, log2 N) -> G (nZ, ntau)
for tag in a.wide:
    W = np.load(os.path.join(a.src, f'wide_{a.medium}_{tag}.npz'))
    ix = np.array([int(np.argmin(np.abs(W['Zc'] - z))) for z in Zg]); assert np.allclose(W['Zc'][ix], Zg)
    seed = int(W['seed'])
    hs = [(int(W['nchain']), W['H'])]
    if 'Hs' in W.files:
        hs.append((int(W['lib_nchain']), W['Hs']))
    if 'H_cp' in W.files:
        hs += list(zip(W['n_cp'].tolist(), W['H_cp']))
    for n, H in hs:
        k = (seed, int(round(math.log2(n))))
        G = G1 + sum(H[c][:, ix].T for c in range(H.shape[0]))
        if k in est:                                            # same seed and N from two files: must agree
            d = np.abs(est[k] - G).max() / np.abs(G).max()
            assert d < 1e-9, f'{tag}: seed {seed}, 2^{k[1]} differs from an earlier file by {d:.1e}'
        est[k] = G


def metrics(G):
    g = np.abs(G) / np.abs(G[:, :1])
    rr = rate(g, taus) / np.interp(Zg, Zm, rm)
    pr = np.abs(G[:, 0]) * scale / np.interp(Zg, Zm, P0)
    c2 = ((g[:, 1:] - gd[:, 1:]) / sig[:, None]) ** 2          # per gate and lag, against the MC data
    return g, rr, pr, c2


def band_stats(Z, rr, pr, c2, bands):
    out = []
    for b0, b1 in bands:
        m = (Z >= b0) & (Z < b1) & (Z <= a.zmax) & np.isfinite(rr) & (rr > 0)
        lr = np.log(rr[m])
        out.append((math.exp(lr.mean()), pr[m].mean(), lr.std(), c2[m].mean()))
    return np.array(out)


M = {k: metrics(G) for k, G in est.items()}
seeds = sorted({s for s, _ in est}); Ns = sorted({n for _, n in est})
pairs = [n for n in Ns if all((s, n) in est for s in seeds[:2])] if len(seeds) >= 2 else []
noise = {}                                                      # log2 N -> chain-noise chi2 per point per gate
for n in pairs:
    ga, gb = M[(seeds[0], n)][0], M[(seeds[1], n)][0]
    noise[n] = 0.5 * ((ga[:, 1:] - gb[:, 1:]) / sig[:, None]) ** 2

L = [f'# Model C forward accuracy against the number of chains ({a.title})\n',
     f'Model C at the true profile (n = 1 term from {a.src}/n1_{a.medium}_th{a.thc}.npz plus the wide part of the first N '
     f'chains) against the gated MC {a.ref}/mcC_GX_{a.medium}{a.suffix}.npz. Seeds {seeds}; chain counts found: '
     + ', '.join(f'2^{n} (seed ' + '/'.join(str(s) for s in seeds if (s, n) in est) + ')' for n in Ns) + '.\n',
     'Band values over the gates in each band: rate ratio C / MC (geometric mean), signal ratio C / MC (mean), '
     'plane-to-plane scatter of the rate ratio (sd of its log), chi2 per point of |g| against the MC data with the '
     'data noise sigma(Z) of the fits (1 = data noise only).\n']
hdr = '| seed, N | ' + ' | '.join(f'{b0 / 1e3:.1f}-{b1 / 1e3:.1f} mm' for b0, b1 in BANDS) + ' |'
sep = '|---|' + '---|' * len(BANDS)
for col, name, fmt in ((0, 'Rate ratio C / MC', '{:.3f}'), (1, 'Signal ratio C / MC', '{:.3f}'),
                       (2, 'Plane-to-plane scatter of the rate ratio (sd of log)', '{:.3f}'),
                       (3, 'chi2 per point against the MC data', '{:.2f}')):
    L += [f'\n{name}:\n', hdr, sep]
    for s in seeds:
        for n in Ns:
            if (s, n) in est:
                B = band_stats(Zg, *M[(s, n)][1:], BANDS)
                L.append(f'| {s}, 2^{n} | ' + ' | '.join(fmt.format(v) for v in B[:, col]) + ' |')
if noise:
    L += [f'\nChain noise of one estimate, chi2 per point (half the seed {seeds[0]} - seed {seeds[1]} difference):\n', hdr, sep]
    for n in pairs:
        L.append(f'| 2^{n} | ' + ' | '.join(f'{noise[n][(Zg >= b0) & (Zg < b1)].mean():.2f}' for b0, b1 in BANDS) + ' |')
open(a.out + '.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')

fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
s0 = seeds[0]
show = [n for n in a.show if (s0, n) in est]
cols = dict(zip(sorted(a.show), BLUE))
m = Zg <= a.zmax
for n in show:
    _, rr, pr, _ = M[(s0, n)]
    ax[0].plot(Zg[m] / 1000, rr[m], color=cols[n], lw=1.6, label=f'2^{n} chains')
    ax[1].plot(Zg[m] / 1000, pr[m], color=cols[n], lw=1.6, label=f'2^{n} chains')
for x, ttl in ((ax[0], f'(a) rate ratio C / MC, seed {s0}'), (ax[1], f'(b) signal ratio C / MC, seed {s0}')):
    x.axhline(1, color=GRID, lw=0.8); x.axvline(2.0, color=GRID, lw=0.8, ls=':')
    x.set_xlabel('gate depth Z_g (mm)'); x.set_title(ttl, loc='left', fontsize=10)
    x.set_ylim(0.6, 1.4); x.legend(fontsize=8, frameon=False, loc='upper left')
ax[0].text(2.03, 0.62, 'channel wall', fontsize=7, color=GRID)
for j, (b0, b1) in enumerate(CBANDS):
    bm = (Zg >= b0) & (Zg < b1)
    xs = [n for n in Ns if (s0, n) in est]
    ax[2].plot(xs, [M[(s0, n)][3][bm].mean() for n in xs], color=ORANGE[j], lw=1.8, marker='o', ms=5,
               label=f'{b0 / 1e3:g}-{b1 / 1e3:g} mm')
    if pairs:
        ax[2].plot(pairs, [noise[n][bm].mean() for n in pairs], color=ORANGE[j], lw=1.4, ls='--', marker='s', ms=4)
if pairs:
    n0 = pairs[0]; ref = np.array(Ns, float)
    y0 = noise[n0][(Zg >= CBANDS[-1][0]) & (Zg < CBANDS[-1][1])].mean()
    ax[2].plot(ref, y0 * 2.0 ** (n0 - ref), color=GRID, lw=0.8, ls=':', label='slope 1/N')
ax[2].axhline(1, color=GRID, lw=0.8)
ax[2].set_yscale('log'); ax[2].set_xticks(Ns); ax[2].set_xticklabels([f'2^{n}' for n in Ns])
ax[2].set_xlabel('number of chains N'); ax[2].set_title('(c) chi2 per point vs MC data (solid); chain noise alone (dashed)',
                                                       loc='left', fontsize=10)
ax[2].legend(fontsize=8, frameon=False, loc='upper right')
for x in ax:
    for sp in ('top', 'right'):
        x.spines[sp].set_visible(False)
    x.grid(alpha=0.25, lw=0.6)
fig.suptitle(f'Model C at the true profile vs gated MC: {a.title}', x=0.01, ha='left', fontsize=11)
fig.tight_layout()
fig.savefig(a.out + '.png', dpi=130)
print('wrote', a.out + '.png', a.out + '.md', '; estimates', sorted(est))
