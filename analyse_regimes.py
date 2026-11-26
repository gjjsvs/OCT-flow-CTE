"""Test the decorrelation-rate validity regimes against all split-step runs.

Reads every .npz in results/, results_thcut/ and results_wide/ (no new simulations) and plots,
versus optical depth mus*z, with the regime boundaries shaded:
  A  rate / ballistic beam-transit rate r_b = v(z)/w0, with the mixture prediction
     r/r_b = 1/sqrt(1 + ln F_b) (valid for F_b > 1/e, r_s >> r_b)
  B  ballistic fraction F_b of the detected power, from the simulated signal power p0
  C  shared/independent screens (double-passage effect)
  D  wide-angle/paraxial propagator, with the small-angle error estimate 1 - Theta^2/6 ... 1 - Theta^2/8
  E  coherence-gated/ungated (axial blur)
  F  angular-cutoff runs: rate(cut)/rate(no cut) vs theta_cut/theta_rms, with a truncated-Gaussian guide

Regime boundaries (g from the files, Theta^2 = 2 mus (1-g) z):
  single scattering  mus z < 0.09  (rate within 10%)
  weak fluctuations  mus z < 0.3
  gap                0.3 < mus z < 2.5
  strong, small-angle (EHF)   mus z > 2.5 and Theta^2 < 0.4
  strong, wide-angle (transport)   Theta^2 > 0.4

Usage: python analyse_regimes.py [base folder]   -> results_regimes/regimes.png, SUMMARY_regimes.md
"""
import sys, os, glob, json, math, warnings
import numpy as np
from typing import Any
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
warnings.filterwarnings('ignore')

base = sys.argv[1] if len(sys.argv) > 1 else '.'
out = os.path.join(base, 'results_regimes'); os.makedirs(out, exist_ok=True)
LAM, NIDX, W0, ZF, LX = 1.31, 1.326, 30.0, 1000.0, 4096.0
ra = os.path.join(base, 'results', 'run_args.json')
if os.path.exists(ra):
    A_ = json.load(open(ra)); W0 = A_.get('w0', W0); ZF = A_.get('zf', ZF); LX = A_.get('Lx', LX)
ZR = math.pi * W0 ** 2 * NIDX / LAM


def rate(z):
    G = np.abs(z['acc'] / z['p0'][:, None]); t = z['taus']; r = np.full(len(G), np.nan)
    for j, g in enumerate(G):
        i = np.where(g < np.exp(-1))[0]
        if len(i) == 0 or i[0] == 0: continue
        i = i[0]; y1, y2 = np.log(-np.log(min(g[i - 1], 0.999))), np.log(-np.log(g[i]))
        x1, x2 = np.log(t[i - 1]), np.log(t[i])
        r[j] = 1 / np.exp(x1 + (0 - y1) * (x2 - x1) / (y2 - y1)) if y2 != y1 else 1 / t[i]
    return r


recs = []
for d in ['results', 'results_thcut', 'results_wide']:
    for f in sorted(glob.glob(os.path.join(base, d, '*.npz'))):
        z = np.load(f, allow_pickle=True); nm = os.path.basename(f); fl = z.files
        N = int(z['N']) if 'N' in fl else 8192
        rec: dict[str, Any] = dict(dir=d, name=nm, mus=float(z['mus']), g=float(z['g']), nk=int(z['nk']),
                 th=float(z['thcut']) if 'thcut' in fl else 0.0, N=N,
                 prop=str(z['prop']) if 'prop' in fl else 'parax',
                 pair='indep' if '_indep_' in nm else 'corr', zc=z['zc'], vz=z['vz'], p0=z['p0'],
                 nreal=int(z['nreal']), dx=float(z['dx']) if 'dx' in fl else LX / N, r=rate(z))
        rec['musz'] = rec['mus'] * 1e-3 * rec['zc']
        recs.append(rec)
print(f'loaded {len(recs)} runs')


def find(**kw):
    return [r for r in recs if all(r[k] == v for k, v in kw.items())]


def one(**kw):
    l = find(**kw); return l[0] if l else None


g = recs[0]['g']
B4 = 0.4 / (2 * (1 - g))
BANDS = [(0, 0.09, 'single'), (0.09, 0.3, 'weak'), (0.3, 2.5, 'gap'), (2.5, B4, 'EHF small-angle'), (B4, 1e9, 'transport')]
SHC = ['#d8ecd8', '#e6f0dc', '#f4e6d0', '#dde6f4', '#ecdcec']


def shade(ax, labels=False):
    for (a, b, lab), c in zip(BANDS, SHC):
        ax.axvspan(max(a, 1e-3), min(b, 100), color=c, zorder=0, lw=0)
        if labels:
            xm = math.sqrt(max(a, 3e-3) * min(b, 40))
            ax.text(xm, 0.97, lab, transform=ax.get_xaxis_transform(), ha='center', va='top', fontsize=7, color='0.3')
    ax.set_xscale('log'); ax.set_xlim(3e-3, 40); ax.set_xlabel('µs z')


def Fb(r):
    # ballistic (unscattered both ways) power / total detected power, ungated runs
    dz = r['zc'][1] - r['zc'][0]; zz = r['zc'] + dz / 2
    # beam launched by splitstep_gpu.py diverges from a virtual waist at z = -zf (q0 = -zf + i zR with exp(-i k x^2/2q0))
    w = W0 * np.sqrt(1 + ((zz + ZF) / ZR) ** 2)
    Pfree = r['nreal'] * 2 * r['dx'] / (math.sqrt(math.pi) * w)
    return np.clip(np.exp(-2 * r['mus'] * 1e-3 * zz) * Pfree / r['p0'], 0, 1.2)


mus_main = sorted({r['mus'] for r in find(dir='results')})
col = {m: c for m, c in zip([1.0, 2.5, 5.0, 10.0], ['C0', 'C1', 'C2', 'C3'])}
fig, ax = plt.subplots(2, 3, figsize=(17, 9.5)); ax = ax.ravel()
S = {}   # summary series: key -> (musz, values)

# A, B: single scattering / mixture
for m in mus_main:
    for pair, ls in [('corr', '-'), ('indep', '--')]:
        r = one(dir='results', mus=m, nk=1, pair=pair)
        if r is None: continue
        rb = r['vz'] / W0; F = Fb(r)
        ax[0].loglog(r['musz'], r['r'] / rb, ls, color=col.get(m, 'k'), lw=1.2, label=f'µs={m:g}, {pair}')
        ax[1].loglog(r['musz'], F, ls, color=col.get(m, 'k'), lw=1.2, label=f'µs={m:g}, {pair}')
        if pair == 'corr':
            pred = np.where(F > np.exp(-1), 1 / np.sqrt(1 + np.log(np.maximum(F, 1e-9))), np.nan)
            ax[0].loglog(r['musz'], pred, ':', color=col.get(m, 'k'), lw=1)
            S[f'rate/r_b, mus={m:g} corr'] = (r['musz'], r['r'] / rb)
            S[f'rate/mixture prediction, mus={m:g} corr'] = (r['musz'], r['r'] / rb / pred)
            S[f'F_b, mus={m:g} corr'] = (r['musz'], F)
x = np.logspace(-3, np.log10(0.5), 200)
ax[0].loglog(x, 1 / np.sqrt(1 - 2 * x), 'k-', lw=0.8, label='1/√(1−2µs z)  (F_b = e^{−2µs z})')
ax[0].set_ylim(0.5, 300); ax[0].set_ylabel('1/τ_c  /  (v/w₀)')
ax[0].set_title('A  rate vs ballistic beam-transit rate\n(dotted: mixture prediction from simulated F_b)')
shade(ax[0], True); ax[0].legend(fontsize=6.5, ncol=2, loc='upper left', bbox_to_anchor=(0, 0.9))
x = np.logspace(-3, 1.6, 200)
ax[1].loglog(x, np.exp(-2 * x), 'k-', lw=0.8, label='e^{−2µs z}')
for yv, lab in [(0.84, 'F_b = 0.84 (10% in rate)'), (np.exp(-1), 'F_b = 1/e (single-scattering rate collapses)')]:
    ax[1].axhline(yv, color='0.4', lw=0.7, ls='-.'); ax[1].text(4e-3, yv * 1.06, lab, fontsize=7, color='0.3')
ax[1].set_ylim(1e-4, 1.5); ax[1].set_ylabel('ballistic fraction of detected power F_b')
ax[1].set_title('B  ballistic fraction (from simulated signal power)'); shade(ax[1]); ax[1].legend(fontsize=6.5, loc='lower left')

# C: double passage
for m in mus_main:
    for nk, ls in [(1, '-'), (96, '--')]:
        rc, ri = one(dir='results', mus=m, nk=nk, pair='corr'), one(dir='results', mus=m, nk=nk, pair='indep')
        if rc is None or ri is None: continue
        ax[2].semilogx(rc['musz'], rc['r'] / ri['r'], ls, color=col.get(m, 'k'), lw=1.2,
                       label=f'µs={m:g}, {"gated" if nk > 1 else "ungated"}')
        S[f'shared/independent, mus={m:g} nk={nk}'] = (rc['musz'], rc['r'] / ri['r'])
ax[2].axhline(1, color='0.4', lw=0.8); ax[2].set_ylim(0.6, 3.2); ax[2].set_ylabel('rate ratio shared / independent screens')
ax[2].set_title('C  double-passage (in/out path correlation)'); shade(ax[2], True); ax[2].legend(fontsize=6.5, ncol=2, loc='upper right', bbox_to_anchor=(1, 0.9))

# D: wide-angle vs paraxial
rp, rw = one(dir='results_wide', prop='parax'), one(dir='results_wide', prop='wide')
if rp is not None and rw is not None:
    ax[3].semilogx(rp['musz'], rw['r'] / rp['r'], 'C2-', lw=1.2, label=f'µs={rp["mus"]:g}, ungated, shared')
    S['wide/paraxial'] = (rp['musz'], rw['r'] / rp['r'])
    ax[3].semilogx(rp['musz'], rw['p0'] / rp['p0'], 'C2:', lw=1, label='signal power ratio')
x = np.logspace(-2.5, 1.6, 200); T2 = 2 * (1 - g) * x
ax[3].fill_between(x, 1 - T2 / 6, 1 - T2 / 8, color='0.6', alpha=0.4, label='estimate 1−Θ²/6 … 1−Θ²/8')
ax[3].axhline(1, color='0.4', lw=0.8); ax[3].set_ylim(0.75, 1.1); ax[3].set_ylabel('wide-angle / paraxial')
ax[3].set_title(f'D  propagator (Θ² = 2µs(1−g)z; Θ² = 0.4 at µs z = {B4:.0f})'); shade(ax[3], True); ax[3].legend(fontsize=7, loc='lower left')

# E: gated vs ungated
for m in mus_main:
    for pair, ls in [('corr', '-'), ('indep', '--')]:
        r1, r96 = one(dir='results', mus=m, nk=1, pair=pair), one(dir='results', mus=m, nk=96, pair=pair)
        if r1 is None or r96 is None: continue
        ax[4].semilogx(r1['musz'], r96['r'] / r1['r'], ls, color=col.get(m, 'k'), lw=1.2, label=f'µs={m:g}, {pair}, N=8192')
        S[f'gated/ungated, mus={m:g} {pair} N=8192'] = (r1['musz'], r96['r'] / r1['r'])
for m in sorted({r['mus'] for r in find(dir='results_thcut')}):
    r1, r96 = one(dir='results_thcut', mus=m, nk=1, th=0.0), one(dir='results_thcut', mus=m, nk=96, th=0.0)
    if r1 is None or r96 is None: continue
    ax[4].semilogx(r1['musz'], r96['r'] / r1['r'], ':', color=col.get(m, 'k'), lw=1.5, label=f'µs={m:g}, corr, N=16384')
    S[f'gated/ungated, mus={m:g} corr N=16384'] = (r1['musz'], r96['r'] / r1['r'])
ax[4].axhline(1, color='0.4', lw=0.8); ax[4].set_ylim(0.5, 1.5); ax[4].set_ylabel('rate ratio gated / ungated')
ax[4].set_title('E  coherence gate (axial blur, l_c = 10 µm)'); shade(ax[4], True); ax[4].legend(fontsize=6.5, ncol=2, loc='lower left')

# F: angular cutoff collapse
erf = np.vectorize(math.erf)
c = np.linspace(0.05, 6, 300)
phi = np.exp(-c ** 2 / 2) / math.sqrt(2 * math.pi); Phi2 = erf(c / math.sqrt(2))
ax[5].plot(c, np.sqrt(np.clip(1 - 2 * c * phi / Phi2, 0, 1)), 'k-', lw=0.9, label='rms of Gaussian truncated at ±θ_cut')
mk = {0.2: 'o', 0.3: 's', 0.5: '^'}
for m in sorted({r['mus'] for r in find(dir='results_thcut')}):
    for nk, fill in [(1, 'none'), (96, None)]:
        r0 = one(dir='results_thcut', mus=m, nk=nk, th=0.0)
        if r0 is None: continue
        th_rms = np.sqrt(m * 1e-3 * (1 - g) * r0['zc'])   # per-axis rms angle in the 2D simulation
        for th in [0.2, 0.3, 0.5]:
            rt = one(dir='results_thcut', mus=m, nk=nk, th=th)
            if rt is None: continue
            ax[5].plot(th / th_rms[::4], (rt['r'] / r0['r'])[::4], mk[th], ms=3.5, mfc=fill, color=col.get(m, 'k'),
                       lw=0, label=f'µs={m:g}, {th:g} rad, {"gated" if nk > 1 else "ungated"}')
ax[5].set_xlim(0, 6); ax[5].set_ylim(0, 1.3); ax[5].axhline(1, color='0.4', lw=0.8)
ax[5].set_xlabel('θ_cut / θ_rms(z),  θ_rms² = µs(1−g)z (per axis, 2D simulation)')
ax[5].set_ylabel('rate(cutoff) / rate(no cutoff)'); ax[5].set_title('F  angular cutoff runs (open: ungated, filled: gated)')
ax[5].legend(fontsize=6, ncol=3, loc='lower right')
fig.tight_layout(); fig.savefig(os.path.join(out, 'regimes.png'), dpi=130)

# summary table: medians per regime band
L = ['# Decorrelation-rate regimes vs split-step runs', '',
     f'g = {g:g}; boundaries in mus z: single < 0.09, weak < 0.3, gap 0.3-2.5, EHF small-angle 2.5-{B4:.1f}, transport > {B4:.1f}',
     'Values: median over depth layers in each band (- = no data). Note: results/ mus=10 (N=8192) is unreliable beyond mus z ~ 10.5.', '',
     '| series | ' + ' | '.join(b[2] for b in BANDS) + ' |', '|---|' + '---|' * len(BANDS)]
for k, (mz, v) in S.items():
    cells = []
    for a, b, _ in BANDS:
        s = (mz >= a) & (mz < b) & np.isfinite(v)
        cells.append(f'{np.median(v[s]):.2f} ({s.sum()})' if s.sum() else '-')
    L.append(f'| {k} | ' + ' | '.join(cells) + ' |')
L += ['', '(n) = number of depth layers in the band.']
open(os.path.join(out, 'SUMMARY_regimes.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('\n'.join(L))
print('wrote', os.path.join(out, 'regimes.png'))
