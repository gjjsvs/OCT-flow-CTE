"""Layer-peeling inversion of the flow profile from OCT |g(tau)| per depth, using the EHF model as forward operator.

The correlation at backscattering plane j depends only on v at layers 0..j (screens in front + the plane itself),
so the profile is retrieved shallow-to-deep: with v[0..j-1] fixed from previous steps, v[j] minimises
    chi2_j = Sum_i ((g_model(tau_i; v[0..j]) - g_meas(tau_i)) / sg)^2  +  ((v[j] - v[j-1]) / sv)^2
over the lags where 0.03 < g_meas < 0.97 (at least 3 lags). Search: coarse grid on [0, vcap] (quadratic spacing),
then golden-section refinement. The weak continuity prior (sv) only breaks the two-branch ambiguity
(v[j] above or below the smooth continuation of the profile give similar rates); --sv 0 switches it off.

Input: split-step nk=1 runs in <base>/<dir> (default results_focus). Each run is inverted with the model
for its own medium, beam and geometry; the true profile is used only for scoring.
Output: <dir>/invert_peel_<sf>.png, SUMMARY_invert_<sf>.md, inv_<run>_<sf>.npz
Usage: python invert_peel.py [base] [--dir results_focus] [--sf full|quad] [--pairs corr indep] [--props parax wide]
                             [--vcap 20000] [--sv 2000] [--sg 0.02] [--selftest 40] [--cpu]
"""
import os, glob, math, argparse, time
import numpy as np
from ehf_core import EHF, get_xp, meta, rate, bands, medium_label

p = argparse.ArgumentParser()
p.add_argument('base', nargs='?', default='.')
p.add_argument('--dir', default='results_focus')
p.add_argument('--sf', choices=['full', 'quad'], default='full')
p.add_argument('--pairs', nargs='+', default=['corr', 'indep'])
p.add_argument('--props', nargs='+', default=['parax', 'wide'])
p.add_argument('--vcap', type=float, default=20000.0, help='upper search bound (um/s)')
p.add_argument('--sv', type=float, default=2000.0, help='continuity prior width (um/s); 0 = off')
p.add_argument('--sg', type=float, default=0.02, help='assumed noise on |g|')
p.add_argument('--ngrid', type=int, default=17)
p.add_argument('--niter', type=int, default=16)
p.add_argument('--selftest', type=int, default=40, help='layers in the noise-free self-test (0 = skip)')
p.add_argument('--cpu', action='store_true')
a = p.parse_args()
xp = get_xp(a.cpu)
D = os.path.join(a.base, a.dir)
GR = (math.sqrt(5) - 1) / 2


def peel(M, G, taus, kind, label=''):
    nz = len(G); v = np.zeros(nz); chi = np.zeros(nz); nl = np.zeros(nz, int); t0 = time.time()
    for j in range(nz):
        Gj = G[j]
        sel = np.where((Gj > 0.03) & (Gj < 0.97))[0]; sel = sel[sel > 0]
        if len(sel) < 3:
            below = np.where(Gj[1:] < 0.97)[0]
            if len(below) == 0:
                sel = np.arange(len(taus) - 3, len(taus))
            else:
                i0 = below[0] + 1; sel = np.arange(max(1, i0 - 2), min(len(taus), i0 + 2))
        ts = np.concatenate([[0.0], taus[sel]]); y = Gj[sel]
        vprev = v[j - 1] if j > 0 else 0.0

        def obj(x):
            v[j] = x
            C = M.curve(j, v, ts, (kind,))[0]
            gm = C[1:] / C[0] if C[0] > 0 else np.zeros(len(sel))
            r = float(np.sum(((gm - y) / a.sg) ** 2))
            if a.sv > 0 and j > 0:
                r += ((x - vprev) / a.sv) ** 2
            return r

        grid = a.vcap * np.linspace(0, 1, a.ngrid) ** 2
        vals = np.array([obj(x) for x in grid]); ib = int(np.argmin(vals))
        lo, hi = grid[max(ib - 1, 0)], grid[min(ib + 1, a.ngrid - 1)]
        c1 = hi - GR * (hi - lo); c2 = lo + GR * (hi - lo); f1, f2 = obj(c1), obj(c2)
        for _ in range(a.niter):
            if f1 < f2:
                hi, c2, f2 = c2, c1, f1; c1 = hi - GR * (hi - lo); f1 = obj(c1)
            else:
                lo, c1, f1 = c1, c2, f2; c2 = lo + GR * (hi - lo); f2 = obj(c2)
        fb, xb = min([(vals[ib], grid[ib]), (f1, c1), (f2, c2)])
        v[j] = xb; chi[j] = fb; nl[j] = len(sel)
        if j % 25 == 0:
            print(f'  {label} layer {j + 1}/{nz}: v = {xb:.0f} um/s, chi2 = {fb:.2f}  ({time.time() - t0:.0f} s)', flush=True)
    return v, chi, nl


runs = []
for f in sorted(glob.glob(os.path.join(D, 'mus*_nk1*.npz'))):
    z = np.load(f, allow_pickle=True); md = meta(z); nm = os.path.basename(f)[:-4]
    pair = 'indep' if '_indep_' in nm else 'corr'
    if pair not in a.pairs or md['prop'] not in a.props: continue
    runs.append(dict(name=nm, pair=pair, md=md, taus=z['taus'], vz=z['vz'], G=np.abs(z['acc'] / z['p0'][:, None])))
if not runs:
    raise SystemExit(f'no matching nk=1 runs in {D}')
models = {}


def model_for(md, nz):
    key = (md['mus'], md['g'], md['dz'], nz, md['w0'], md['zf'], md['focus'])
    if key not in models:
        models[key] = EHF(md['mus'], md['g'], md['dz'], nz, md['w0'], md['zf'], md['focus'], xp)
    return models[key]


L = [f'# Layer-peeling flow retrieval with the EHF model ({a.sf} structure function)', '',
     f'vcap = {a.vcap:g} um/s, continuity prior sv = {a.sv:g} um/s, noise sg = {a.sg:g}, grid {a.ngrid} + {a.niter} golden steps', '']

# ---------- noise-free self-test ----------
if a.selftest > 0:
    r0 = runs[0]; md = r0['md']; nz = len(r0['vz']); n = min(a.selftest, nz)
    M = model_for(md, nz)
    Gs = np.ones((n, len(r0['taus'])))
    for j in range(n):
        C = M.curve(j, r0['vz'], r0['taus'], (a.sf,))[0]; Gs[j] = C / C[0]
    sv0 = a.sv; a.sv = 0.0
    vs, _, _ = peel(M, Gs, r0['taus'], a.sf, 'selftest')
    a.sv = sv0
    err = vs - r0['vz'][:n]; rr = rate(Gs, r0['taus']); ok = np.isfinite(rr)
    L += ['## Self-test (noise-free model data, first run medium, no prior)', '',
          f'{medium_label(md["mus"], md["g"])}, layers 1-{n}: max |error| = {np.max(np.abs(err)):.1f} um/s overall, '
          f'{np.max(np.abs(err[ok])) if ok.any() else float("nan"):.1f} um/s where the rate is measurable ({ok.sum()} layers)', '']
    print('\n'.join(L[-3:]), flush=True)

# ---------- invert all runs ----------
res = []
for r in runs:
    md = r['md']; nz = len(r['vz']); M = model_for(md, nz)
    print(f"inverting {r['name']} ({md['prop']}, {r['pair']})", flush=True)
    t0 = time.time(); v, chi, nl = peel(M, r['G'], r['taus'], a.sf, r['name'])
    r.update(v=v, chi=chi, nl=nl, sec=time.time() - t0)
    np.savez(os.path.join(D, f"inv_{r['name']}_{a.sf}.npz"), v_est=v, v_true=r['vz'], chi2=chi, nlags=nl, Zb=M.Zb,
             sf=a.sf, sv=a.sv, sg=a.sg, vcap=a.vcap)
    res.append(r)

# ---------- figures ----------
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
media = sorted({(r['md']['mus'], r['md']['g']) for r in res})
nc = len(media)
fig, ax = plt.subplots(3, nc, figsize=(4.8 * nc, 11), squeeze=False)
sty = {('corr', 'parax'): ('C3', '-', 'shared screens'), ('indep', 'parax'): ('C0', '-', 'independent screens'),
       ('corr', 'wide'): ('C3', ':', 'wide-angle, shared'), ('indep', 'wide'): ('C0', ':', 'wide-angle, indep')}
for ci, (m, g) in enumerate(media):
    A0, A1, A2 = ax[:, ci]; first = True
    for r in [r for r in res if (r['md']['mus'], r['md']['g']) == (m, g)]:
        col, ls, lab = sty[(r['pair'], r['md']['prop'])]; Zmm = (np.arange(len(r['vz'])) + 1) * r['md']['dz'] / 1000
        if first:
            A0.plot(Zmm, r['vz'], 'k-', lw=2.2, alpha=0.35, label='true v(z)'); first = False
        A0.plot(Zmm, r['v'], color=col, ls=ls, lw=1.2, label=lab)
        A1.plot(Zmm, 100 * (r['v'] - r['vz']) / r['md']['vmax'], color=col, ls=ls, lw=1.2, label=lab)
        A2.semilogy(Zmm, np.maximum(r['chi'], 1e-6), color=col, ls=ls, lw=1, label=lab)
    A0.set_title(medium_label(m, g), fontsize=10); A0.set_ylabel('v (um/s)')
    A1.axhline(0, color='0.4', lw=0.8); A1.set_ylim(-30, 30); A1.set_ylabel('error (% of v_max)')
    A2.set_ylabel('chi² per layer (incl. prior)'); A2.set_xlabel('depth z (mm)')
    for A in (A0, A1, A2):
        A.set_xlim(0, Zmm[-1])
        sx = A.secondary_xaxis('top', functions=(lambda x, m=m: x * m, lambda x, m=m: x / m)); sx.set_xlabel('µs z', fontsize=8)
    if ci == 0:
        for A in (A0, A1, A2): A.legend(fontsize=7)
fig.suptitle(f'Layer-peeling retrieval with the EHF model ({a.sf} structure function) applied to split-step data', fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(D, f'invert_peel_{a.sf}.png'), dpi=130)

# ---------- summary ----------
for (m, g) in media:
    B = bands(g)
    L += [f'## {medium_label(m, g)}', '', 'Error = v_est - v_true in % of v_max: median (rms) per regime band in mus z, (n layers)', '',
          '| run | ' + ' | '.join(b[2] for b in B) + ' | first depth with abs error > 10% | time (s) |', '|---|' + '---|' * (len(B) + 2)]
    for r in [r for r in res if (r['md']['mus'], r['md']['g']) == (m, g)]:
        Zb = (np.arange(len(r['vz'])) + 1) * r['md']['dz']; mz = m * 1e-3 * Zb
        e = 100 * (r['v'] - r['vz']) / r['md']['vmax']; cells = []
        for lo, hi, _ in B:
            s_ = (mz >= lo) & (mz < hi)
            cells.append(f'{np.median(e[s_]):+.1f} ({np.sqrt(np.mean(e[s_] ** 2)):.1f}) ({s_.sum()})' if s_.sum() else '-')
        bad = np.where(np.abs(e) > 10)[0]
        L.append(f"| {r['md']['prop']}, {r['pair']} | " + ' | '.join(cells) + f" | {Zb[bad[0]] / 1000:.3f} mm |" if len(bad) else
                 f"| {r['md']['prop']}, {r['pair']} | " + ' | '.join(cells) + ' | none |')
        L[-1] += f" {r['sec']:.0f} |"
    L.append('')
open(os.path.join(D, f'SUMMARY_invert_{a.sf}.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('\n'.join(L)); print('wrote', D)
