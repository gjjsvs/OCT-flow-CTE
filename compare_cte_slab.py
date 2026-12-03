"""Correlation transfer (cte_slab.py) against the broad-detection slab Monte Carlo (cte_slab_mc.py): blood (GK alpha
0.49, g 0.96, mu_s 35/mm), Poiseuille channel 2 mm, 5 mm/s; backdrops matched and static (CPU; Claude, 3 Dec 2026).

Stages
  solve   the moments on the Bromwich line for one backdrop (--part i/n: every n-th point, for parallel processes)
          -> results_cte/slab/cte_<bottom>_N<N>_dz<dz>[_p<i>of<n>].npz
  report  path-length distribution, <Omega^2>, kurtosis and 1/e rate per path length, and the depth density of the
          phase variance per path window, CTE against MC -> results_cte/compare_slab.md, compare_slab.png
Usage: python compare_cte_slab.py --stage solve --bottom matched [--N 64 --dz 2.5 --part 0/6]
       python compare_cte_slab.py --stage report [--N 64 --dz 2.5]
"""
import os, sys, glob, math, argparse, time
sys.path.insert(0, os.getcwd())
import numpy as np
from phasefn import GK, _TH, _moments
from cte_slab import SlabCTE, legendre_moments, pgrid, to_path, K0

ap = argparse.ArgumentParser()
ap.add_argument('--stage', required=True)
ap.add_argument('--bottom', default='matched')
ap.add_argument('--N', type=int, default=64)
ap.add_argument('--dz', type=float, default=2.5)
ap.add_argument('--T', type=float, default=32000.0)
ap.add_argument('--s', type=float, default=40.0)
ap.add_argument('--batch', type=int, default=6)
ap.add_argument('--part', default='0/1')
ap.add_argument('--out', default='results_cte')
ap.add_argument('--tag', default='', help='suffix of the report files (runs at other N, dz, s)')
a = ap.parse_args()
MUS, DCH, VMAX = 35e-3, 2000.0, 5000.0
vp = lambda z: -4 * VMAX * (2 * z / DCH - 1) / DCH
os.makedirs(f'{a.out}/slab', exist_ok=True)
tag = lambda b: f'{a.out}/slab/cte_{b}_N{a.N}_dz{a.dz:g}'
KEYS = ('G0', 'G0x', 'M2x', 'M2i', 'M4x', 'M4i', 'late', 'early')

if a.stage == 'solve':
    i0, npart = (int(x) for x in a.part.split('/'))
    pf = GK.matched(0.49, 0.96); gl = legendre_moments(pf.pdf(_TH), 2 * a.N + 2)
    M = SlabCTE(MUS, gl, N=a.N, D=DCH, dz=a.dz, bottom=a.bottom)
    cuts = np.array([int(np.argmin(abs(M.z - zc))) for zc in np.linspace(0, DCH, 41)])
    assert abs(M.z[cuts] - np.linspace(0, DCH, 41)).max() < 1e-9, 'the 50 um depth bins are not nodes of the grid: use --dz 10 or a smaller divisor of 50'
    p, win = pgrid(a.T, a.s); sel = np.arange(len(p))[i0::npart]; acc = {}; t0 = time.time(); done = 0
    f = tag(a.bottom) + (f'_p{i0}of{npart}' if npart > 1 else '') + '.npz'; fpart = f[:-4] + '.partial'
    print(f'{a.bottom}: N {a.N}, {M.nz} cells, delta-M fraction {M.fdm:.2e}, {len(sel)} of {len(p)} points', flush=True)
    if os.path.exists(fpart):                                         # a stopped run: continue after its last batch
        with open(fpart, 'rb') as fh:
            d = np.load(fh); ok = float(d['T']) == a.T and float(d['s']) == a.s and int(d['n']) == len(sel)
            if ok: acc = {k: [d[k]] for k in KEYS}; done = len(d['G0'])
        print(f'   continuing after {done} points' if ok else '   partial file of another grid: ignored', flush=True)
    for b0 in range(done, len(sel), a.batch):
        o = M.moments(p[sel[b0:b0 + a.batch]], vp(M.z), cuts=cuts)
        for k in KEYS: acc.setdefault(k, []).append(o[k])
        with open(fpart, 'wb') as fh:
            np.savez(fh, T=a.T, s=a.s, n=len(sel), **{k: np.concatenate(v) for k, v in acc.items()})
        print(f'   {min(b0 + a.batch, len(sel))} / {len(sel)}  {time.time() - t0:.0f} s', flush=True)
    np.savez(f, sel=sel, T=a.T, s=a.s, **{k: np.concatenate(v) for k, v in acc.items()})
    if os.path.exists(fpart): os.remove(fpart)
    print('saved', f, flush=True)
    sys.exit()

# ---------------------------------------------------------------------- report
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ehf_core import rate

pf = GK.matched(0.49, 0.96); g1, g2 = _moments(_TH, pf.pdf(_TH)); l2 = 1 / (MUS * (1 - g2))
p, win = pgrid(a.T, a.s)
out = []


def say(s=''):
    print(s, flush=True); out.append(s)


def load_cte(b):
    R = {}
    for f in sorted(glob.glob(tag(b) + '*.npz')):
        d = np.load(f)
        for k in KEYS:
            if k not in R: R[k] = np.zeros((len(p),) + d[k].shape[1:], complex)
            R[k][d['sel']] = d[k]
        R.setdefault('n', 0); R['n'] += len(d['sel'])
    assert R['n'] == len(p), f'{b}: {R["n"]} of {len(p)} points found'
    return R


def load_mc(b):
    S = None
    for f in sorted(glob.glob(f'{a.out}/mc/slab_{b}_s*.npz')):
        d = np.load(f)
        if S is None:
            S = {k: d[k].astype(float) for k in d.files if k not in ('seed', 'bottom')}; S['nseed'] = 1
        else:
            for k in ('nphot', 'cnt', 's2x', 's4x', 's2i', 's4i', 'cosx', 'cosi', 'wcnt', 'wcov', 'wcov2', 'wlen', 'wvar'):
                S[k] = S[k] + d[k]
            S['nseed'] += 1
    return S


NF = 16384
fig, ax = plt.subplots(2, 3, figsize=(16, 9)); COL = {'matched': '#1b64be', 'static': '#f47230'}
say('# Correlation transfer against the broad-detection slab Monte Carlo')
say()
say(f'Blood (GK alpha 0.49, g {g1:.3f}, g_2 {g2:.4f}), mu_s 35/mm, Poiseuille 2 mm, 5 mm/s. CTE: N = {a.N} ordinates per hemisphere, '
    f'grid {a.dz:g} um, {len(p)} points on the Bromwich line (T = {a.T / 1e3:g} mm, smoothing {a.s:g} um rms in path length).')
for b in ('matched', 'static'):
    C = load_cte(b); S = load_mc(b); nph = float(S['nphot']); ed = S['edges']; taus = S['taus']
    l, G0 = to_path(C['G0'], win, a.T, NF)
    F = {k: to_path(C[k], win, a.T, NF)[1] for k in ('G0x', 'M2x', 'M2i', 'M4x', 'M4i')}
    say(); say(f'## {b} backdrop ({nph / 1e6:g} million photons, {int(S["nseed"])} seeds)'); say()
    say(f'CTE check: G0 from the last collisions / flux at the top, largest deviation at 1-12 mm: '
        f'{abs(F["G0x"][(l > 1000) & (l < 12000)] / G0[(l > 1000) & (l < 12000)] - 1).max():.1e}.')
    say()
    say('| path (mm) | photons | G0 CTE / MC | <Omega^2> x CTE / MC | <Omega^2> i CTE / MC | kurtosis x MC | CTE | kurtosis i MC | CTE | rate x MC (1/ms) | Pade / MC | Gauss / MC |')
    say('|---|---|---|---|---|---|---|---|---|---|---|---|')
    rows = {k: [] for k in ('l', 'g0', 'eg0', 'r2x', 'e2x', 'r2i', 'e2i', 'kx', 'kxc', 'rr', 'rg')}
    for lo in np.arange(400.0, 12000.0, 400.0):
        m = (ed[:-1] >= lo) & (ed[:-1] < lo + 400); n = S['cnt'][m].sum(); sel = (l >= lo) & (l < lo + 400)
        g0c = G0[sel].mean(); g0m = n / nph / 400.0
        res = []
        for d in 'xi':
            m2 = S['s2' + d][m].sum() / n; m4 = S['s4' + d][m].sum() / n
            c2 = F['M2' + d][sel].mean() / g0c; c4 = F['M4' + d][sel].mean() / g0c
            res.append((c2 / m2, math.sqrt((m4 - m2 * m2) / n) / m2, m4 / m2 ** 2, c4 / c2 ** 2, c2))
        gm = S['cosx'][m].sum(0) / n; rm = rate(gm[None], taus)[0]
        kap = (res[0][3] - 3) / 6; rp = math.sqrt((1 - kap) * res[0][4] / 2); rgs = math.sqrt(res[0][4] / 2)
        for k, vv in zip(rows, (lo + 200, g0c / g0m, 1 / math.sqrt(n), res[0][0], res[0][1], res[1][0], res[1][1], res[0][2],
                                res[0][3], rp / rm, rgs / rm)):
            rows[k].append(vv)
        if abs((lo / 400) % 2 - 1) < 1e-9 or lo >= 10000:
            say(f'| {lo / 1e3:.1f}-{(lo + 400) / 1e3:.1f} | {int(n)} | {g0c / g0m:.4f} +- {1 / math.sqrt(n):.4f} | '
                f'{res[0][0]:.4f} +- {res[0][1]:.4f} | {res[1][0]:.4f} +- {res[1][1]:.4f} | {res[0][2]:.3f} | {res[0][3]:.3f} | '
                f'{res[1][2]:.3f} | {res[1][3]:.3f} | {rm / 1e3:.2f} | {rp / rm:.4f} | {rgs / rm:.4f} |')
    R = {k: np.array(v) for k, v in rows.items()}; big = R['l'] >= 1000
    for k, e, nm in (('g0', 'eg0', 'G0'), ('r2x', 'e2x', '<Omega^2> x'), ('r2i', 'e2i', '<Omega^2> i')):
        zs = (R[k][big] - 1) / R[e][big]
        say(); say(f'{nm}, 1-12 mm ({big.sum()} bins of 400 um): mean CTE / MC - 1 = {np.mean(R[k][big] - 1) * 100:+.2f} %, weighted '
                   f'{np.sum((R[k][big] - 1) / R[e][big] ** 2) / np.sum(1 / R[e][big] ** 2) * 100:+.3f} +- {1 / math.sqrt(np.sum(1 / R[e][big] ** 2)) * 100:.3f} %, '
                   f'chi2 / bin {np.mean(zs ** 2):.2f}.')
    zf = []                                                           # the MC's own 100 um bins: is the scatter that of the MC errors?
    for lo in np.arange(1000.0, 12000.0, 100.0):
        m = ed[:-1] == lo; sel = (l >= lo) & (l < lo + 100); n = S['cnt'][m].sum(); m2 = S['s2x'][m].sum() / n; m4 = S['s4x'][m].sum() / n
        zf.append((F['M2x'][sel].mean() / G0[sel].mean() / m2 - 1) / (math.sqrt((m4 - m2 * m2) / n) / m2))
    zf = np.array(zf)
    say(); say(f'<Omega^2> x in the MC\'s bins of 100 um, 1-12 mm: chi2 {np.sum(zf ** 2):.1f} for {len(zf)} bins, mean deviation {zf.mean():+.2f} and '
               f'largest {abs(zf).max():.1f} standard errors (at {1 + 0.1 * np.argmax(abs(zf)):.1f} mm).')
    say(); say(f'1/e rate, CTE with the Pade shape / MC, 1-12 mm: mean {np.mean(R["rr"][big]):.4f}, range {R["rr"][big].min():.4f} to {R["rr"][big].max():.4f}; '
               f'Gaussian shape: mean {np.mean(R["rg"][big]):.4f}.')
    # panels a-c
    ax[0, 0].semilogy(0.5 * (ed[1:] + ed[:-1]) / 1e3, S['cnt'] / nph / 100.0, '.', color=COL[b], ms=3)
    ax[0, 0].semilogy(l[l < 12200] / 1e3, G0[l < 12200], color=COL[b], lw=1.2, label=f'{b}: CTE (line), MC (dots)')
    for k, e, mk in (('r2x', 'e2x', 'o'), ('r2i', 'e2i', 's')):
        ax[0, 1].errorbar(R['l'] / 1e3 + (0.03 if b == 'static' else -0.03), R[k], R[e], fmt=mk, color=COL[b], ms=3.5, lw=0.8,
                          mfc=COL[b] if mk == 'o' else 'white', label=f'{b}, exit leg {"without" if mk == "o" else "with"} phase')
    ax[0, 2].plot(R['l'] / 1e3, R['rr'], '-', color=COL[b], lw=1.4, label=f'{b}: Pade shape (kurtosis from the CTE)')
    ax[0, 2].plot(R['l'] / 1e3, R['rg'], '--', color=COL[b], lw=1.0, label=f'{b}: Gaussian shape')
    ax[1, 2].plot(R['l'] / 1e3, R['kx'], '.', color=COL[b], ms=5); ax[1, 2].plot(R['l'] / 1e3, R['kxc'], '-', color=COL[b], lw=1.3, label=f'{b}: CTE (line), MC (dots)')
    # depth density per path window
    wn = S['win']; zb = S['zb']; zc = 0.5 * (zb[1:] + zb[:-1]); dzb = zb[1] - zb[0]
    dens = 0.5 * (C['late'] + C['early'])
    Dl = np.stack([to_path(dens[:, j], win, a.T, NF)[1] for j in range(dens.shape[1])], 1)        # (l, depth bin)
    say(); say('Depth density of the phase variance: Cov(Omega, part of Omega picked up in a depth band of 250 um) of detected photons (exit leg '
               'without phase), in % of the MC\'s <Omega^2> of the path window (the covariance changes sign near mid-channel, so ratios per band '
               'are not used). Model D: its local term 2 K0^2 l2 v\'^2 / 15 times the MC\'s own path length in the band. MC error of a band: its '
               '50 um bins added in quadrature; of the total: from the fourth moment.')
    say(); say('| path window (mm) | photons | depth (mm) | ' + ' | '.join(f'{z0 / 1e3:.2f}-{(z0 + 250) / 1e3:.2f}' for z0 in np.arange(0, DCH, 250)) + ' | total |')
    say('|---|---|---|' + '---|' * 9)
    for iw in range(len(wn) - 1):
        sel = (l >= wn[iw]) & (l < wn[iw + 1]); n = S['wcnt'][iw]
        cm = S['wcov'][iw] / n; em = np.sqrt(np.maximum(S['wcov2'][iw] / n - cm ** 2, 0) / n)
        cc = Dl[sel].sum(0) / G0[sel].sum()
        dm = 2 * K0 ** 2 * l2 * vp(zc) ** 2 / 15 * S['wlen'][iw] / n
        mb = (ed[:-1] >= wn[iw]) & (ed[:-1] < wn[iw + 1]); nb_ = S['cnt'][mb].sum()
        tot = S['s2x'][mb].sum() / nb_; etot = math.sqrt((S['s4x'][mb].sum() / nb_ - tot ** 2) / nb_)
        assert nb_ == n and abs(cm.sum() / tot - 1) < 1e-3 and abs(S['wvar'][iw] / n / tot - 1) < 1e-9, 'depth tallies do not add up to Omega'
        g5 = lambda x: x.reshape(8, 5).sum(1); pc = 100 / tot
        say(f'| {wn[iw] / 1e3:g}-{wn[iw + 1] / 1e3:g} | {int(n)} | MC | ' + ' | '.join(f'{x:.2f}' for x in pc * g5(cm)) + ' | 100 |')
        say(f'| | | CTE - MC | ' + ' | '.join(f'{x:+.2f}' for x in pc * g5(cc - cm)) + f' | {pc * cc.sum() - 100:+.2f} |')
        say(f'| | | MC error | ' + ' | '.join(f'{x:.2f}' for x in pc * np.sqrt(g5(em ** 2))) + f' | {pc * etot:.2f} |')
        say(f'| | | model D - MC | ' + ' | '.join(f'{x:+.1f}' for x in pc * g5(dm - cm)) + f' | {pc * dm.sum() - 100:+.1f} |')
        if iw == len(wn) - 2:
            A = ax[1, 0] if b == 'matched' else ax[1, 1]
            A.errorbar(zc / 1e3, cm / dzb, em / dzb, fmt='o', color='#191919', ms=3, lw=0.8, label='MC')
            A.plot(zc / 1e3, cc / dzb, '-', color=COL[b], lw=1.6, label='CTE')
            A.plot(zc / 1e3, dm / dzb, '--', color='#8c8c8c', lw=1.3, label='model D: local shear term')
            A.set_title(f'({"d" if b == "matched" else "e"}) {b}: phase variance by depth, paths {wn[iw] / 1e3:g}-{wn[iw + 1] / 1e3:g} mm',
                        loc='left', fontsize=10)
            A.set_xlabel('depth z (mm)'); A.set_ylabel(r'Cov($\Omega$, d$\Omega$(z)) / dz  (rad$^2$ s$^{-2}$ $\mu$m$^{-1}$)'); A.legend(fontsize=8, frameon=False)
            A.ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
            A.axhline(0, color='#666666', lw=0.6)
ax[0, 0].set_xlabel('path length (mm)'); ax[0, 0].set_ylabel(r'detected light per $\mu$m of path, per incident photon')
ax[0, 0].set_title('(a) path-length distribution of the detected light', loc='left', fontsize=10); ax[0, 0].legend(fontsize=8, frameon=False)
ax[0, 0].set_xlim(0, 12.2); ax[0, 0].set_ylim(1e-6, 2e-3)
ax[0, 1].axhline(1, color='#666666', lw=0.8); ax[0, 1].axhspan(0.99, 1.01, color='#e7f1fb', zorder=0)
ax[0, 1].set_ylim(0.95, 1.05); ax[0, 1].set_xlabel('path length (mm)'); ax[0, 1].set_ylabel(r'$\langle\Omega^2\rangle$, CTE / MC')
ax[0, 1].set_title(r'(b) Doppler phase variance, CTE / MC (band: $\pm$1 %)', loc='left', fontsize=10); ax[0, 1].legend(fontsize=7.5, frameon=False, ncol=2)
ax[0, 2].axhline(1, color='#666666', lw=0.8); ax[0, 2].axhspan(0.99, 1.01, color='#e7f1fb', zorder=0); ax[0, 2].set_ylim(0.95, 1.05)
ax[0, 2].set_xlabel('path length (mm)'); ax[0, 2].set_ylabel('1/e rate, CTE moments / MC')
ax[0, 2].set_title('(c) 1/e decorrelation rate from the CTE moments / MC', loc='left', fontsize=10); ax[0, 2].legend(fontsize=7.5, frameon=False)
ax[1, 2].axhline(3, color='#666666', lw=0.8); ax[1, 2].set_xlabel('path length (mm)'); ax[1, 2].set_ylabel(r'kurtosis of $\Omega$ (Gaussian: 3)')
ax[1, 2].set_title('(f) kurtosis of the Doppler frequency (exit leg without phase)', loc='left', fontsize=10); ax[1, 2].legend(fontsize=8, frameon=False)
ax[1, 2].set_ylim(2.4, 3.6)
fig.tight_layout(); fig.savefig(f'{a.out}/compare_slab{a.tag}.png', dpi=140)
open(f'{a.out}/compare_slab{a.tag}.md', 'w', encoding='utf-8').write('\n'.join(out) + '\n')
print('wrote', f'{a.out}/compare_slab{a.tag}.md', f'{a.out}/compare_slab{a.tag}.png')
