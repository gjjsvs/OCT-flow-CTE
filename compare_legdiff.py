"""Model C with and without narrow-angle transport in the chains, against the gated MC (Claude, 1 Dec 2026).

Rate ratio (1/e rate, C / MC) and signal ratio (absolute scale, as plot_thc_scan.py) per gate and as band means, for
model-C runs modelC_<medium>_<tag>.npz in --src. Band means: geometric mean of the rate ratio over the gates in the
band, arithmetic mean of the signal ratio. The seed-to-seed spread of the band means is given by --noise a,b (two runs
that differ only in the chain seed): |log ratio| of their band means.
Usage: python compare_legdiff.py --src results_modelC/deep6_blood --runs th20_n26:"C 20" th20_n26lde:"C+ 20" ...
          [--noise th20_n26,th20_n26s3] --out results_modelC/deep6_blood/fwd_legdiff
"""
import os, math, argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ehf_core import rate, NIDX, LAM0
from model_b import p_per_sr
from run_model_c import _medium

INK, GRID, REF = '#191919', '#666666', '#8c8c8c'
COL = {'20': '#1b64be', '30': '#84b9f3', '15': '#0e3d7e', '25': '#338ced'}      # theta_c: blue ramp (ordinal)
BANDS = [(300, 1000), (1000, 1600), (1600, 2000), (2000, 2500), (2500, 3000), (3000, 4000), (4000, 5000), (5000, 6000)]

p = argparse.ArgumentParser()
p.add_argument('--src', default='results_modelC/deep6_blood')
p.add_argument('--ref', default='results_mcG12')
p.add_argument('--suffix', default='_zg6000_cap15')
p.add_argument('--medium', default='blood')
p.add_argument('--runs', nargs='+', required=True, help='tag:title, tag as in modelC_<medium>_<tag>.npz')
p.add_argument('--noise', default=None, help='tagA,tagB: two runs differing only in the seed')
p.add_argument('--zmax', type=float, default=6000.0)
p.add_argument('--out', default='results_modelC/deep6_blood/fwd_legdiff')
a = p.parse_args()

o = np.load(os.path.join(a.ref, f'mcC_GX_{a.medium}{a.suffix}.npz'), allow_pickle=True)
Zm, taus, P0 = o['Z'], o['taus'], np.real(o['P0'])
rm = rate(np.abs(o['G']) / np.abs(o['G'][:, :1]), taus)
pdf, med = _medium(a.medium, 0.49, 2000.0)
sig = float(o['fwhm_gate']) / (2 * math.sqrt(2 * math.log(2)))
scale = med.mus * 1e-3 * p_per_sr(pdf)[-1] * (LAM0 / NIDX) ** 2 * sig * math.sqrt(2 * math.pi)


def load(tag):
    C = np.load(os.path.join(a.src, f'modelC_{a.medium}_{tag}.npz'))
    Z, G = C['Zg'], C['G']
    rr = rate(np.abs(G) / np.abs(G[:, :1]), taus) / np.interp(Z, Zm, rm)
    pr = np.abs(G[:, 0]) * scale / np.interp(Z, Zm, P0)
    return Z, rr, pr


def bands(Z, rr, pr):
    out = []
    for b0, b1 in BANDS:
        m = (Z >= b0) & (Z < b1) & np.isfinite(rr) & (rr > 0) & (Z <= a.zmax)
        out.append((math.exp(np.log(rr[m]).mean()) if m.any() else np.nan, pr[m].mean() if m.any() else np.nan))
    return np.array(out)


runs = []
for r in a.runs:
    tag, title = r.split(':', 1) if ':' in r else (r, r)
    if not os.path.exists(os.path.join(a.src, f'modelC_{a.medium}_{tag}.npz')):
        print(f'missing {tag}, skipped'); continue
    Z, rr, pr = load(tag)
    runs.append((tag, title, Z, rr, pr, bands(Z, rr, pr)))

L = ['# Model C with narrow-angle transport in the chains vs gated MC\n',
     f'Reference {a.ref}/mcC_GX_{a.medium}{a.suffix}.npz; model files {a.src}/modelC_{a.medium}_<tag>.npz. '
     'Band means over the gates in each band: rate ratio C / MC (geometric mean), signal ratio C / MC (absolute scale).\n']
hdr = '| run | ' + ' | '.join(f'{b0 / 1e3:.1f}-{b1 / 1e3:.1f} mm' for b0, b1 in BANDS) + ' |'
sep = '|---|' + '---|' * len(BANDS)
for k, name in ((0, 'Rate ratio'), (1, 'Signal ratio')):
    L += [f'\n{name}:\n', hdr, sep]
    for tag, title, *_, B in runs:
        L.append(f'| {title} | ' + ' | '.join(f'{v:.3f}' for v in B[:, k]) + ' |')
if a.noise:
    ta, tb = a.noise.split(',')
    if all(os.path.exists(os.path.join(a.src, f'modelC_{a.medium}_{t}.npz')) for t in (ta, tb)):
        Ba, Bb = bands(*load(ta)), bands(*load(tb))
        L += ['\nSeed-to-seed difference of the band means (|log ratio|, ' + f'{ta} vs {tb}):\n', hdr, sep,
              '| rate | ' + ' | '.join(f'{abs(math.log(x / y)):.3f}' for x, y in zip(Ba[:, 0], Bb[:, 0])) + ' |',
              '| signal | ' + ' | '.join(f'{abs(math.log(x / y)):.3f}' for x, y in zip(Ba[:, 1], Bb[:, 1])) + ' |']
open(a.out + '.md', 'w').write('\n'.join(L) + '\n')

fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
k5 = np.ones(5) / 5
for tag, title, Z, rr, pr, B in runs:
    th = tag.split('_')[0].replace('th', '')
    ls = ('-' if 'lde' in tag else ':') if 'ld' in tag else '--'
    sm = lambda y: np.convolve(np.where(np.isfinite(y), y, 1.0), k5, 'same')
    m = Z <= a.zmax
    ax[0].plot(Z[m][2:-2], sm(rr)[m][2:-2], color=COL.get(th, INK), ls=ls, lw=1.8, label=title)
    ax[1].plot(Z[m][2:-2], sm(pr)[m][2:-2], color=COL.get(th, INK), ls=ls, lw=1.8, label=title)
for x, yl, ttl in ((ax[0], 'rate C / gated MC', 'rate ratio (250 um running mean)'),
                   (ax[1], 'signal C / gated MC (absolute)', 'signal ratio (250 um running mean)')):
    x.axhline(1.0, color=REF, lw=1.0); x.axvline(2000, color=GRID, lw=0.8, ls=':')
    x.set_xlabel('gate depth Z_g (um)'); x.set_ylabel(yl); x.set_title(f'{a.medium}: {ttl}', loc='left', fontsize=11)
    x.grid(color='#e6e6e6', lw=0.6); x.spines[['top', 'right']].set_visible(False)
ax[0].set_ylim(0.8, 1.35); ax[1].set_ylim(0.4, 1.4)
ax[0].legend(frameon=False, fontsize=8.5, title='dashed: straight legs; solid: leg diffusion + end delay; dotted: leg diffusion only', title_fontsize=8)
fig.tight_layout(); fig.savefig(a.out + '.png', dpi=130)
print(f'wrote {a.out}.md {a.out}.png')
print('\n'.join(L))
