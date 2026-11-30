"""Model C split-angle scan against the gated MC (Claude, 27 Nov 2026).

One row per medium: (a) 1/e rate ratio C / MC, (b) signal ratio C / MC on the ABSOLUTE scale: the MC's single-
scattering normalisation (run_mc_gated.py --check), P0 = mus p(pi) (lambda/n)^2 sigma_gate sqrt(2 pi) x G(EHF units);
plain EHF in grey for reference, (c) share of the signal from paths with >= 2 wide events (> theta_c); the MC tally Hwide exists for
30 and 60 deg (dashed / dotted ink). theta_c is ordinal: one blue ramp, light (60 deg) to dark (20 deg).
Writes <out>.png and <out>.md (ratios at selected gates; order fractions at 30 and 60 deg vs MC).
Usage: python plot_thc_scan.py [--thc 60 45 30 20] [--out results_modelC/thc_scan]
       python plot_thc_scan.py --runs 60 45 30 20:_n26 15:_n26 --lobe --out results_modelC/thc_conv
--runs theta[:label] selects modelC_<medium>_th<theta><label>.npz; --lobe uses the lobe-corrected n = 1 term
(modelC_..._lobe.npz) for the PS media.
"""
import os, argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import math
import matplotlib.pyplot as plt
from ehf_core import rate, NIDX, LAM0
from model_b import p_per_sr
from run_model_c import _medium

RAMP = ['#84b9f3', '#338ced', '#1b64be', '#0e3d7e']       # blue steps 250 / 400 / 550 / 700 (ordinal, light surface)
RAMP5 = ['#84b9f3', '#519ced', '#257de0', '#1757ac', '#0e3d7e']   # steps 250 / 350 / 450 / 600 / 700
INK, GRID, REF = '#191919', '#666666', '#8c8c8c'
TITLE = dict(ps5='PS 4 um, 5/mm', ps10='PS 4 um, 10/mm', blood='blood (GK 0.49), 35/mm')

p = argparse.ArgumentParser()
p.add_argument('--ref', default='results_mcG12')
p.add_argument('--suffix', default='_zg6000_cap15')
p.add_argument('--media', nargs='+', default=['ps5', 'ps10', 'blood'])
p.add_argument('--thc', nargs='+', type=float, default=[60.0, 45.0, 30.0, 20.0])
p.add_argument('--src', default='results_modelC')
p.add_argument('--out', default='results_modelC/thc_scan')
p.add_argument('--runs', nargs='+', default=None, help='theta[:label] entries (override --thc)')
p.add_argument('--lobe', action='store_true', help='PS media: lobe-corrected n = 1 term')
p.add_argument('--zmax', type=float, default=2000.0, help='deepest gate shown (um)')
p.add_argument('--title', default=None, help='row title (default: medium name)')
a = p.parse_args()
if a.runs:
    labels = {float(r.split(':')[0]): (r.split(':')[1] if ':' in r else '') for r in a.runs}
else:
    labels = {t: '' for t in a.thc}
thcs = sorted(labels, reverse=True)
ramp = RAMP if len(thcs) <= 4 else RAMP5
col = {t: ramp[min(i, len(ramp) - 1)] for i, t in enumerate(thcs)}
ZT = tuple(z for z in (100, 300, 500, 700, 1000, 1300, 1600, 1900, 2200, 2500, 2800, 3500, 4000, 4500, 5000, 5500, 5900)
           if z <= a.zmax)

fig, ax = plt.subplots(len(a.media), 3, figsize=(15, 3.9 * len(a.media)), squeeze=False)
L = ['# Model C split-angle scan vs gated MC\n', f'Reference {a.ref} ({a.suffix}); model C files {a.src}/modelC_<medium>_th<thc>.npz. '
     'Ratios model / MC; signal on the absolute scale (MC single-scattering normalisation, no fitted factor).\n']
for r, m in enumerate(a.media):
    o = np.load(os.path.join(a.ref, f'mcC_GX_{m}{a.suffix}.npz'), allow_pickle=True)
    sel = o['Z'] <= a.zmax
    Zm, taus, P0 = o['Z'][sel], o['taus'], np.real(o['P0'][sel])
    rm = rate(np.abs(o['G'][sel]) / np.abs(o['G'][sel][:, :1]), taus)
    Hw = o['Hwide']; wl = list(np.asarray(o['wide'])); coarse = float(o['coarse'])
    zc = (np.arange(Hw.shape[1]) + 0.5) * coarse
    x0, x1, x2 = ax[r]
    rows = {}
    pdf, med = _medium(m, 0.49, 2000.0)
    sig = float(o['fwhm_gate']) / (2 * math.sqrt(2 * math.log(2)))
    scale = med.mus * 1e-3 * p_per_sr(pdf)[-1] * (LAM0 / NIDX) ** 2 * sig * math.sqrt(2 * math.pi)
    for t in thcs:
        lob = '_lobe' if (a.lobe and m.startswith('ps')) else ''
        f = os.path.join(a.src, f'modelC_{m}_th{t:g}{labels[t]}{lob}.npz')
        if not os.path.exists(f):
            continue
        C = np.load(f); Z, G = C['Zg'], C['G']
        if 'ehf' not in rows:                                # plain EHF is the same in every file
            Ge = C['Gehf']
            re_ = rate(np.abs(Ge) / np.abs(Ge[:, :1]), taus) / np.interp(Z, Zm, rm)
            pe_ = Ge[:, 0] * scale / np.interp(Z, Zm, P0)
            x0.plot(Z, re_, color=REF, lw=1.4, label='plain EHF'); x1.plot(Z, pe_, color=REF, lw=1.4, label='plain EHF')
            rows['ehf'] = (Z, re_, pe_, None)
        rr = rate(np.abs(G) / np.abs(G[:, :1]), taus) / np.interp(Z, Zm, rm)
        pr = np.abs(G[:, 0]) * scale / np.interp(Z, Zm, P0)
        wide = 1 - C['G1'][:, 0] / G[:, 0]
        lab = f'C, theta_c {t:g} deg' + (' (2^26 chains)' if labels[t] == '_n26' else '')
        x0.plot(Z, rr, color=col[t], lw=1.8, label=lab)
        x1.plot(Z, pr, color=col[t], lw=1.8, label=lab)
        x2.plot(Z, wide, color=col[t], lw=1.8, label=lab)
        rows[t] = (Z, rr, pr, C)
    for w, ls in ((60.0, '--'), (30.0, ':')):
        if w in wl:
            h = Hw[wl.index(w)]
            tot = h.sum(axis=1)
            k = np.ones(5) / 5                               # 100 um running window
            share = np.convolve(h[:, 2:].sum(axis=1), k, 'same') / np.maximum(np.convolve(tot, k, 'same'), 1e-300)
            ok = zc <= a.zmax
            x2.plot(zc[ok], share[ok], color=INK, lw=1.6, ls=ls, label=f'gated MC, events > {w:g} deg')
    x0.set_ylabel('rate C / gated MC'); x0.set_ylim(0.6, 1.6)
    x1.set_ylabel('signal C / gated MC (absolute)'); x1.set_ylim(0.0, 1.6)
    x2.set_ylabel('signal share, >= 2 wide events'); x2.set_ylim(0, 1)
    for x, ttl in ((x0, 'rate ratio'), (x1, 'signal ratio (absolute)'), (x2, 'multi-wide share')):
        if x is not x2:
            x.axhline(1, color=GRID, lw=0.8)
        x.set_title(f'{a.title or TITLE.get(m, m)}{" (n = 1 with lobe)" if (a.lobe and m.startswith("ps")) else ""}: {ttl}',
                    loc='left', fontsize=10)
        x.set_xlim(0, a.zmax); x.set_xlabel('gate depth Z_g (um)'); x.grid(alpha=0.25, lw=0.6)
        for sp in ('top', 'right'):
            x.spines[sp].set_visible(False)
    if r == 0:
        x0.legend(fontsize=8, frameon=False); x2.legend(fontsize=8, frameon=False)
    # tables
    ts = ['ehf'] + [t for t in thcs if t in rows]
    nm = lambda t: 'EHF' if t == 'ehf' else f'C {t:g}'
    L.append(f'\n## {m}\n\nRate model / MC and signal model / MC (absolute) for the plain EHF and C per theta_c (deg).\n')
    L.append('| Z_g (um) | ' + ' | '.join(f'rate {nm(t)}' for t in ts) + ' | ' + ' | '.join(f'signal {nm(t)}' for t in ts)
             + ' |\n|' + '---|' * (1 + 2 * len(ts)))
    for z in ZT:
        L.append(f'| {z} | ' + ' | '.join(f'{np.interp(z, rows[t][0], rows[t][1]):.2f}' for t in ts) + ' | '
                 + ' | '.join(f'{np.interp(z, rows[t][0], rows[t][2]):.2f}' for t in ts) + ' |')
    L.append('\nSignal fractions by number of wide events n = 1 / 2 / 3 / >= 4 (model: of G; MC: of the n >= 1 signal, '
             'Hwide over 100 um).\n')
    L.append('| Z_g (um) | theta_c | MC n=0 share | MC | C |\n|---|---|---|---|---|')
    for t in (60.0, 30.0):
        if t not in rows or t not in wl:
            continue
        C = rows[t][3]; h = Hw[wl.index(t)]
        for z in (300, 1000, 1900):
            jc = int(z // coarse); hh = h[max(jc - 2, 0):jc + 3].sum(axis=0)
            mc = hh[1:] / hh[1:].sum(); mc = [mc[0], mc[1], mc[2], mc[3:].sum()]
            i = int(np.argmin(np.abs(C['Zg'] - z)))
            g = np.array([C['G1'][i, 0], C['G2'][i, 0], C['G3'][i, 0], C['G4p'][i, 0]]); g = g / g.sum()
            fm = lambda v: ' / '.join(f'{x:.3f}' for x in v)
            L.append(f'| {z} | {t:g} | {hh[0] / hh.sum():.3f} | {fm(mc)} | {fm(g)} |')
fig.tight_layout()
os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
fig.savefig(a.out + '.png', dpi=130)
open(a.out + '.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('wrote', a.out + '.png', a.out + '.md')
