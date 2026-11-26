"""Forward comparison: full-structure-function EHF model vs split-step, focused beam (waist at zf in the medium).

Reads all monochromatic split-step runs (nk = 1) in <base>/<dir> (default results_focus), groups them per
medium (mus, g), computes the EHF model (full and quadratic structure function) for the same geometry,
beam and flow profile (read from each npz), and writes
  <dir>/compare_focus.png      rate vs depth, rate ratios, signal power (one column per medium)
  <dir>/compare_focus_g1.png   |g(tau)| at four depths per medium
  <dir>/SUMMARY_compare_focus.md
  <dir>/ehf_mus<m>_g<g>.npz    model cache (reused by invert_peel.py; --recompute to rebuild)
Usage: python compare_focus.py [base] [--dir results_focus] [--cpu] [--recompute]
"""
import os, glob, math, argparse, time
import numpy as np
from ehf_core import EHF, get_xp, meta, rate, bands, medium_label

p = argparse.ArgumentParser()
p.add_argument('base', nargs='?', default='.')
p.add_argument('--dir', default='results_focus')
p.add_argument('--cpu', action='store_true')
p.add_argument('--recompute', action='store_true')
a = p.parse_args()
xp = get_xp(a.cpu)
D = os.path.join(a.base, a.dir)

runs = []
for f in sorted(glob.glob(os.path.join(D, 'mus*_nk1*.npz'))):
    z = np.load(f, allow_pickle=True); md = meta(z); nm = os.path.basename(f)
    runs.append(dict(name=nm, pair='indep' if '_indep_' in nm else 'corr', md=md, taus=z['taus'], vz=z['vz'],
                     G=np.abs(z['acc'] / z['p0'][:, None]), pw=z['p0'] / (md['nreal'] * 2 * md['dx'])))
    runs[-1]['r'] = rate(runs[-1]['G'], z['taus'])
    print(f"{nm}: mus={md['mus']:g} g={md['g']:g} prop={md['prop']} focus={md['focus']} nz={len(z['zc'])} dz={md['dz']:g} N={md['N']}")
if not runs:
    raise SystemExit(f'no nk=1 runs found in {D}')
if any(r['md']['focus'] != 'true' for r in runs):
    print('note: some runs use the virtual-focus beam; the model uses each run\'s own focus setting')

media = sorted({(r['md']['mus'], r['md']['g']) for r in runs})
model = {}
for (m, g) in media:
    r0 = [r for r in runs if (r['md']['mus'], r['md']['g']) == (m, g)][0]; md = r0['md']
    nz = len(r0['vz']); cache = os.path.join(D, f'ehf_mus{m:g}_g{g:g}.npz')
    M = EHF(m, g, md['dz'], nz, md['w0'], md['zf'], md['focus'], xp)
    if os.path.exists(cache) and not a.recompute:
        c = np.load(cache); Cf, Cq = c['C_full'], c['C_quad']
        print(f'mus={m:g} g={g:g}: model loaded from cache')
    else:
        t0 = time.time(); Cf = np.zeros((nz, len(r0['taus']))); Cq = np.zeros_like(Cf)
        for j in range(nz):
            Cf[j], Cq[j] = M.curve(j, r0['vz'], r0['taus'], ('full', 'quad'))
            if j % 40 == 0: print(f'mus={m:g} g={g:g}: model layer {j + 1}/{nz}  {time.time() - t0:.0f} s', flush=True)
        np.savez(cache, C_full=Cf, C_quad=Cq, taus=r0['taus'], Zb=M.Zb, vz=r0['vz'], mus=m, g=g, focus=md['focus'])
        if M.nclip: print(f'warning: integration grid clipped {M.nclip} times')
    Gf, Gq = Cf / Cf[:, :1], Cq / Cq[:, :1]
    model[(m, g)] = dict(M=M, Gf=Gf, Gq=Gq, rf=rate(Gf, r0['taus']), rq=rate(Gq, r0['taus']), Pf=Cf[:, 0], Pq=Cq[:, 0],
                         Zb=M.Zb, vz=r0['vz'], taus=r0['taus'], w0=md['w0'])


def get(m, g, pair, prop='parax'):
    l = [r for r in runs if (r['md']['mus'], r['md']['g']) == (m, g) and r['pair'] == pair and r['md']['prop'] == prop]
    return l[0] if l else None


import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
SHC = ['#d8ecd8', '#e6f0dc', '#f4e6d0', '#dde6f4', '#ecdcec']
nc = len(media)
fig, ax = plt.subplots(3, nc, figsize=(4.8 * nc, 11.5), squeeze=False)
for ci, (m, g) in enumerate(media):
    R = model[(m, g)]; Zmm = R['Zb'] / 1000; B = bands(g)
    sc, si, wc, wi = get(m, g, 'corr'), get(m, g, 'indep'), get(m, g, 'corr', 'wide'), get(m, g, 'indep', 'wide')
    for A in ax[:, ci]:
        for (lo, hi, _), col in zip(B, SHC):
            x0, x1 = lo / m, min(hi / m, Zmm[-1])
            if x1 > x0: A.axvspan(x0, x1, color=col, zorder=0, lw=0)
        A.set_xlim(0, Zmm[-1])
        sx = A.secondary_xaxis('top', functions=(lambda x, m=m: x * m, lambda x, m=m: x / m))
        sx.set_xlabel('µs z', fontsize=8); sx.tick_params(labelsize=7)
    A0, A1, A2 = ax[:, ci]
    A0.semilogy(Zmm, R['vz'] / R['w0'], color='0.55', lw=1, label='v/w₀')
    for d, st, lab in [(si, 'C0-', 'split-step indep'), (sc, 'C3-', 'split-step shared'),
                       (wi, 'C0:', 'wide-angle indep'), (wc, 'C3:', 'wide-angle shared')]:
        if d: A0.semilogy(Zmm, d['r'], st, lw=1.5 if 'indep' in lab else 1, label=lab)
    A0.semilogy(Zmm, R['rf'], 'k--', lw=1.4, label='EHF full')
    A0.semilogy(Zmm, R['rq'], 'C1-.', lw=1.3, label='EHF quadratic')
    A0.set_title(medium_label(m, g), fontsize=10); A0.set_ylabel('1/τ_c (1/s)'); A0.set_ylim(30, None)
    A1.axhspan(0.95, 1.05, color='0.8', lw=0, zorder=1); A1.axhline(1, color='0.4', lw=0.8)
    for d, num, st, lab in [(si, R['rf'], 'k--', 'EHF full / sim indep'), (sc, R['rf'], 'C3--', 'EHF full / sim shared'),
                            (si, R['rq'], 'C1-.', 'EHF quad / sim indep'), (wc, R['rf'], 'C3:', 'EHF full / wide shared')]:
        if d: A1.semilogy(Zmm, num / d['r'], st, lw=1.2, label=lab)
    A1.set_ylim(0.3, 10); A1.set_ylabel('rate ratio')
    for d, st, lab in [(si, 'C0-', 'sim indep'), (sc, 'C3-', 'sim shared'), (wc, 'C3:', 'wide shared')]:
        if d: A2.semilogy(Zmm, d['pw'], st, lw=1.3, label=lab)
    A2.semilogy(Zmm, R['Pf'], 'k--', lw=1.3, label='EHF full (indep paths)')
    A2.semilogy(Zmm, np.exp(-2 * m * 1e-3 * R['Zb']) / (np.sqrt(np.pi) * np.array([R['M'].wz(Z) for Z in R['Zb']])),
                color='0.55', lw=1, label='ballistic')
    A2.set_ylabel('signal power per scatterer density'); A2.set_xlabel('depth z (mm)')
    if ci == 0:
        for A in (A0, A1, A2): A.legend(fontsize=6.5)
fig.suptitle('Focused beam (waist at 1 mm): EHF vs split-step; shading: single | weak | gap | EHF small-angle | transport', fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(D, 'compare_focus.png'), dpi=130)

fig2, bx = plt.subplots(1, nc, figsize=(4.8 * nc, 4.3), squeeze=False)
for ci, (m, g) in enumerate(media):
    R = model[(m, g)]; Bx = bx[0, ci]; si = get(m, g, 'indep'); sc = get(m, g, 'corr'); Zmm = R['Zb'] / 1000; t = R['taus']
    for fr, col in zip([0.05, 0.25, 0.6, 0.95], ['C0', 'C1', 'C2', 'C3']):
        j = int(round(fr * (len(Zmm) - 1)))
        if si: Bx.semilogx(t[1:], si['G'][j, 1:], 'o', color=col, ms=3.5, mfc='none')
        if sc: Bx.semilogx(t[1:], sc['G'][j, 1:], 'x', color=col, ms=3.5)
        Bx.semilogx(t[1:], R['Gf'][j, 1:], '-', color=col, lw=1.3, label=f'z = {Zmm[j]:.2f} mm')
        Bx.semilogx(t[1:], R['Gq'][j, 1:], ':', color=col, lw=1.4)
    Bx.axhline(np.exp(-1), color='0.5', lw=0.7, ls='--'); Bx.set_ylim(0, 1.05); Bx.set_xlabel('τ (s)')
    Bx.set_title(medium_label(m, g), fontsize=9)
    if ci == 0: Bx.set_ylabel('|g|  (o indep, x shared, — EHF full, ··· quad)'); Bx.legend(fontsize=7)
fig2.tight_layout(); fig2.savefig(os.path.join(D, 'compare_focus_g1.png'), dpi=130)

L = ['# EHF (full / quadratic structure function) vs split-step, focused beam', '',
     'Median over depth layers per regime band in mus z (n layers). EHF small-angle band ends at Theta^2 = 2 mus (1-g) z = 0.4.', '']
for (m, g) in media:
    R = model[(m, g)]; mz = m * 1e-3 * R['Zb']; B = bands(g)
    sc, si, wc, wi = get(m, g, 'corr'), get(m, g, 'indep'), get(m, g, 'corr', 'wide'), get(m, g, 'indep', 'wide')
    L += [f'## {medium_label(m, g)}', '', '| series | ' + ' | '.join(f'{b[2]} ({b[0]:g}-{min(b[1], 999):g})' for b in B) + ' |',
          '|---|' + '---|' * len(B)]
    ser = []
    if si: ser += [('EHF full / sim indep', R['rf'] / si['r']), ('EHF quad / sim indep', R['rq'] / si['r']),
                   ('power EHF full / sim indep', R['Pf'] / si['pw'])]
    if sc: ser += [('EHF full / sim shared', R['rf'] / sc['r'])]
    if sc and si: ser += [('sim shared / sim indep', sc['r'] / si['r']), ('power shared / indep', sc['pw'] / si['pw'])]
    if wc and sc: ser += [('wide / paraxial (shared)', wc['r'] / sc['r'])]
    if wi and si: ser += [('wide / paraxial (indep)', wi['r'] / si['r'])]
    if wc: ser += [('EHF full / wide shared', R['rf'] / wc['r'])]
    for nm, v in ser:
        cells = []
        for lo, hi, _ in B:
            s_ = (mz >= lo) & (mz < hi) & np.isfinite(v)
            cells.append(f'{np.median(v[s_]):.3f} ({s_.sum()})' if s_.sum() else '-')
        L.append(f'| {nm} | ' + ' | '.join(cells) + ' |')
    L += ['', '| z (mm) | v (um/s) | sim indep | sim shared | wide shared | EHF full | EHF quad | v/w0 |', '|---|---|---|---|---|---|---|---|']
    nzm = len(R['Zb'])
    for fr in [0.05, 0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.95]:
        j = int(round(fr * (nzm - 1)))
        f = lambda d: f"{d['r'][j]:.0f}" if d is not None and np.isfinite(d['r'][j]) else '-'
        L.append(f"| {R['Zb'][j] / 1000:.3f} | {R['vz'][j]:.0f} | {f(si)} | {f(sc)} | {f(wc)} | {R['rf'][j]:.0f} | {R['rq'][j]:.0f} | {R['vz'][j] / R['w0']:.0f} |")
    L.append('')
open(os.path.join(D, 'SUMMARY_compare_focus.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('\n'.join(L)); print('wrote', D)
