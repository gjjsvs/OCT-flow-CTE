"""Correlation transfer with the lateral selection (cte_beam.py) on the blood slab: first attempt with a limited range
of the transverse wavenumber (CPU; Claude, 4 Dec 2026). Models doc section 12b.

Blood (GK alpha 0.49, g 0.96, mu_s 35/mm), Poiseuille 2 mm, 5 mm/s, matched backdrop. Wavenumbers k = 0 and
2.5e-4 * 2^(i/3) /um up to --kmax; azimuthal orders M(k) = 4 + 700 k (rounded up to even; test_cte_beam.py, test 14).
A range to kmax serves lateral weights exp(-rho^2 / w^2) with w above about 5 / kmax.

Stages
  solve   moments at each (p, k) on the Bromwich line -> results_cte/beam/k_N<N>_dz<dz>_s<s>[_p<i>of<n>].npz
          (--part i/n for parallel processes; continues from a .partial file)
  report  path-length inversion per k, lateral weights w, and the comparison (1) with the slab MC with lateral weights
          (cte_slab_mc.py --wlat; all exit directions and the cone 0.9, weight at the last collision): share of the
          light and <Omega^2>, (2) for exit along z with the coherence-gated MC -> results_cte/compare_beam.md / .png
Usage: python compare_cte_beam.py --stage solve --part 0/6 [--N 32 --dz 10 --s 200 --kmax 0.02]
       python compare_cte_beam.py --stage report
"""
import os, sys, glob, math, argparse, time
sys.path.insert(0, os.getcwd())
import numpy as np
from phasefn import GK, _TH
from cte_slab import SlabCTE, legendre_moments, pgrid, to_path
from cte_beam import BeamCTE, lateral_weight

ap = argparse.ArgumentParser()
ap.add_argument('--stage', required=True)
ap.add_argument('--N', type=int, default=32)
ap.add_argument('--dz', type=float, default=10.0)
ap.add_argument('--T', type=float, default=32000.0)
ap.add_argument('--s', type=float, default=200.0)
ap.add_argument('--kmax', type=float, default=0.02)
ap.add_argument('--madd', type=int, default=0, help='orders added to M(k) (convergence runs)')
ap.add_argument('--batch', type=int, default=3)
ap.add_argument('--kmid', action='store_true', help='solve: the wavenumbers between those of the grid (refinement)')
ap.add_argument('--part', default='0/1')
ap.add_argument('--out', default='results_cte')
ap.add_argument('--tag', default='')
ap.add_argument('--wlist', default='960,480,240')
a = ap.parse_args()
MUS, DCH, VMAX = 35e-3, 2000.0, 5000.0
vp = lambda z: -4 * VMAX * (2 * z / DCH - 1) / DCH
KK = np.r_[0.0, 2.5e-4 * 2 ** (np.arange(int(round(3 * math.log2(a.kmax / 2.5e-4))) + 1) / 3)]
Mk = lambda k: 2 * int(math.ceil((4 + 700 * k) / 2)) + a.madd
NG = 6; xg, wg = np.polynomial.legendre.leggauss(NG)
MUO = np.r_[1.0, 0.9 + 0.05 * (xg + 1)]; WMU = 0.05 * wg               # exit along z; Gauss nodes of the cone 0.9
KEYS = ('G0x', 'M2par', 'M2perp', 'G0d', 'M2dpar', 'M2dperp')
os.makedirs(f'{a.out}/beam', exist_ok=True)
base = f'{a.out}/beam/k_N{a.N}_dz{a.dz:g}_s{a.s:g}' + (f'_k{a.kmax:g}' if a.kmax != 0.02 else '') + (f'_m{a.madd}' if a.madd else '')
KM = np.r_[1.5e-4, np.sqrt(KK[1:-1] * KK[2:])]                         # refinement: between the points of the grid

if a.stage == 'solve':
    if a.kmid: KK = KM; base += '_kmid'
    i0, npart = (int(x) for x in a.part.split('/'))
    pdf = GK.matched(0.49, 0.96).pdf(_TH); S = SlabCTE(MUS, legendre_moments(pdf, 2 * a.N + 2), N=a.N, D=DCH, dz=a.dz)
    p, win = pgrid(a.T, a.s); sel = np.arange(len(p))[i0::npart]; acc = {}; t0 = time.time(); done = 0
    f = base + (f'_p{i0}of{npart}' if npart > 1 else '') + '.npz'; fpart = f[:-4] + '.partial'; BM = {}
    print(f'N {a.N}, {S.nz} cells, delta-M fraction {S.fdm:.2e}, {len(sel)} of {len(p)} points, {len(KK)} wavenumbers to {KK[-1]:.4f} /um, '
          f'orders {Mk(KK[0])}..{Mk(KK[-1])}', flush=True)
    if os.path.exists(fpart):
        with open(fpart, 'rb') as fh:
            d = np.load(fh); ok = float(d['T']) == a.T and float(d['s']) == a.s and int(d['n']) == len(sel) and len(d['KK']) == len(KK)
            if ok: acc = {k: [d[k]] for k in KEYS}; done = len(d['G0x'])
        print(f'   continuing after {done} points' if ok else '   partial file of another grid: ignored', flush=True)
    for b0 in range(done, len(sel), a.batch):
        pb = p[sel[b0:b0 + a.batch]]; row = {k: [] for k in KEYS}
        for kq in KK:
            M = Mk(kq)
            if M not in BM: BM[M] = BeamCTE(S, M)
            o = BM[M].moments(pb, kq, vp(S.z), muo=MUO, pdf=pdf)
            for k in KEYS: row[k].append(o[k])
        for k in KEYS: acc.setdefault(k, []).append(np.stack(row[k], 1))           # (B, nk[, nmuo])
        with open(fpart, 'wb') as fh:
            np.savez(fh, T=a.T, s=a.s, n=len(sel), KK=KK, **{k: np.concatenate(v) for k, v in acc.items()})
        print(f'   {min(b0 + a.batch, len(sel))} / {len(sel)}  {time.time() - t0:.0f} s', flush=True)
    np.savez(f, sel=sel, T=a.T, s=a.s, KK=KK, muo=MUO, **{k: np.concatenate(v) for k, v in acc.items()})
    if os.path.exists(fpart): os.remove(fpart)
    print('saved', f, flush=True)
    sys.exit()

# ---------------------------------------------------------------------- report
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p, win = pgrid(a.T, a.s); NF = 16384; out = []; WL = [float(x) for x in a.wlist.split(',')]


def say(s=''):
    print(s, flush=True); out.append(s)


def load(bs, kk):
    R = {}; n = 0
    for f in sorted(glob.glob(bs + '_p*of*.npz')) or sorted(glob.glob(bs + '.npz')):
        d = np.load(f); n += len(d['sel']); assert np.allclose(d['KK'], kk) and float(d['s']) == a.s
        for k in KEYS:
            if k not in R: R[k] = np.zeros((len(p),) + d[k].shape[1:], complex)
            R[k][d['sel']] = d[k]
    assert n == len(p), f'{n} of {len(p)} points found'
    P = {}
    for k in KEYS:                                                    # path length on the first axis, then k
        X = R[k].reshape(len(p), -1); Y = np.stack([to_path(X[:, j], win, a.T, NF)[1] for j in range(X.shape[1])], 1)
        P[k] = Y.reshape((Y.shape[0],) + R[k].shape[1:])
    l = to_path(R['G0x'][:, 0], win, a.T, NF)[0]; keep = l < 12400.0; l = l[keep]; P = {k: v[keep] for k, v in P.items()}
    Q = {'G0x': P['G0x'], 'M2x': 0.5 * (P['M2par'] + P['M2perp']), 'G0n': P['G0d'][:, :, 0], 'M2n': 0.5 * (P['M2dpar'] + P['M2dperp'])[:, :, 0],
         'G0c': P['G0d'][:, :, 1:] @ WMU, 'M2c': 0.5 * (P['M2dpar'] + P['M2dperp'])[:, :, 1:] @ WMU,
         'M2n_par': P['M2dpar'][:, :, 0], 'M2n_perp': P['M2dperp'][:, :, 0]}
    return l, Q


def weighted(Q, w, kk=None, idx=None):
    """All quantities with the lateral weight of radius w (w = inf: k = 0). Returns dict of (nl,) and the cut-off weight."""
    if not np.isfinite(w): return {k: v[:, 0] for k, v in Q.items()}, 0.0
    idx = np.arange(len(KK)) if idx is None else idx; cut = 0.0; o = {}
    for k, v in Q.items():
        o[k], cut = lateral_weight(KK[idx], v[:, idx].T, w)
    return o, cut


def fit2(taus, g, lim=0.08):
    over = np.nonzero(1 - g >= lim)[0]; n = over[0] if len(over) else len(taus)
    t2 = taus[1:n] ** 2; c = np.linalg.lstsq(np.stack([np.ones_like(t2), -t2], 1), (1 - g[1:n]) / t2, rcond=None)[0]
    return 2 * c[0]


l, Q = load(base, KK); ICO = None
if glob.glob(base + '_kmid*.npz'):                                     # refined wavenumber grid: merge
    Qm = load(base + '_kmid', KM)[1]; o_ = np.argsort(np.r_[KK, KM]); ICO = np.nonzero(o_ < len(KK))[0]
    KK = np.r_[KK, KM][o_]; Q = {k: np.concatenate([Q[k], Qm[k]], 1)[:, o_] for k in Q}
say('# Correlation transfer with the lateral selection: first attempt with a limited range of the transverse wavenumber')
say()
say(f'Blood (GK alpha 0.49, g 0.96), mu_s 35/mm, Poiseuille 2 mm, 5 mm/s, matched backdrop. N = {a.N} ordinates per hemisphere, grid {a.dz:g} um, '
    f'{len(p)} points on the Bromwich line (smoothing {a.s:g} um rms in path length), {len(KK)} wavenumbers from 0 to {KK[-1]:.4f} /um '
    f'(k / mu_s to {KK[-1] / MUS:.2f}), azimuthal orders M = {Mk(KK[0])} to {Mk(KK[-1])}. Lateral weight exp(-rho^2 / w^2): '
    f'Int_0^inf exp(-u) Gh(2 sqrt(u) / w) du, cubic spline in k, Gh taken constant beyond the last wavenumber.')
W = {w: weighted(Q, w) for w in WL + [math.inf]}
say(); say('Weight exp(-u) left at the last wavenumber: ' + ', '.join(f'w = {w:g} um: {W[w][1]:.1e}' for w in WL) + '.')

# ---------------------------------------------------------------------- 1. against the slab MC with lateral weights
ZL = (300, 500, 700, 1000, 1500, 2000, 3000)
S = None; keys = ('nphot', 'cnt', 's2x', 's4x', 'ccnt', 'cs2', 'cs4', 'lw', 'l2', 'l4', 'lww', 'lw2', 'lw4')
for f in sorted(glob.glob(f'{a.out}/mc/lat_matched_s*.npz')):
    d = np.load(f)
    if S is None: S = {k: d[k].astype(float) for k in keys + ('edges', 'cones', 'wlat')}
    else:
        for k in keys: S[k] = S[k] + d[k]
ed = S['edges']; i9 = int(np.argmin(abs(S['cones'] - 0.9)))
say(); say(f'## 1. Against the slab MC with lateral weights ({S["nphot"] / 1e6:g} million photons; weight at the last collision)'); say()
say('Paths within 200 um of 2 Z_g. Share: weighted light / all light of the same exit directions. <Omega^2>: with the weight relative to without. '
    'CTE and MC, and the deviation in standard errors of the MC. The path-length inversion of the CTE smooths every quantity over '
    f'{a.s:g} um rms in path length before the ratios are taken; the MC is compared as tallied and with its path-length histograms smoothed '
    'in the same way (Gaussian on the 100 um bins, with the factor exp(-sigma l) of the Bromwich line; paths below 100 um are not in the tallies, '
    'which matters at 300 um only; standard errors of the tallies as they are).')
fig, ax = plt.subplots(2, 3, figsize=(16, 9)); CL = ('#1b64be', '#f47230', '#2a9d5c', '#8a4fbf', '#c8a400', '#666666', '#d0497f')
lc_ = 0.5 * (ed[:-1] + ed[1:]); dd_ = lc_[:, None] - lc_[None, :]
KS = np.exp(-0.5 * (dd_ / a.s) ** 2 + 12.0 / a.T * dd_) / (math.sqrt(2 * math.pi) * a.s) * np.diff(ed)[None, :]
chi = {}
for sm, snm in ((0, 'MC as tallied'), (1, f'MC smoothed over {a.s:g} um as the CTE')):
    sm_ = (lambda x: x @ KS.T) if sm else (lambda x: x)
    for ic, nm, gk, mk in ((0, 'all exit directions', 'G0x', 'M2x'), (1, 'exit cone with direction cosine above 0.9', 'G0c', 'M2c')):
        say(); say(f'{snm}, {nm}:'); say()
        say('| Z_g (um) | ' + ' | '.join(f'w = {w:g} um: share CTE | MC | dev | <Omega^2> ratio CTE | MC | dev' for w in WL) + ' |')
        say('|---|' + '---|' * (6 * len(WL)))
        for zc in ZL:
            m = (ed[:-1] >= 2 * zc - 200) & (ed[:-1] < 2 * zc + 200); sel = (l >= 2 * zc - 200) & (l < 2 * zc + 200); row = []
            n0r = S['ccnt'][i9][m].sum() if ic else S['cnt'][m].sum()                # raw counts: for the standard errors
            n0 = sm_(S['ccnt'][i9] if ic else S['cnt'])[m].sum(); q0 = sm_(S['cs2'][i9] if ic else S['s2x'])[m].sum() / n0
            g0 = W[math.inf][0][gk][sel].mean().real; c0 = W[math.inf][0][mk][sel].mean().real / g0
            for iw, w in enumerate(WL):
                jw = int(np.argmin(abs(S['wlat'] - w)))
                swr = S['lw'][jw, ic][m].sum(); shr = swr / n0r; esh = math.sqrt(max(S['lww'][jw, ic][m].sum() / n0r - shr * shr, 0) / n0r)
                mwr = S['l2'][jw, ic][m].sum() / swr
                var = (S['lw4'][jw, ic][m].sum() - 2 * mwr * S['lw2'][jw, ic][m].sum() + mwr ** 2 * S['lww'][jw, ic][m].sum()) / swr ** 2
                erq = math.sqrt(max(var, 0)) / ((S['cs2'][i9][m].sum() if ic else S['s2x'][m].sum()) / n0r)
                sw = sm_(S['lw'][jw, ic])[m].sum(); sh = sw / n0; rq = sm_(S['l2'][jw, ic])[m].sum() / sw / q0
                gw = W[w][0][gk][sel].mean().real; csh = gw / g0; crq = W[w][0][mk][sel].mean().real / gw / c0
                row.append(f'{csh:.4f} | {sh:.4f} +- {esh:.4f} | {(csh - sh) / esh:+.1f} | {crq:.3f} | {rq:.3f} +- {erq:.3f} | {(crq - rq) / erq:+.1f}')
                if zc >= 500: chi.setdefault((sm, ic, w), []).append((((csh - sh) / esh) ** 2, ((crq - rq) / erq) ** 2, abs(csh / sh - 1), abs(crq / rq - 1)))
                if ic == 0:
                    kw = dict(color=CL[iw], ms=4.5, lw=1.0, mfc=CL[iw] if sm else 'white')
                    ax[0, 1].errorbar([zc / 1e3 + 0.02 * (iw - 1)], [sh / csh], [esh / csh], fmt='o', label=f'w = {w:g} um' if sm and zc == ZL[0] else None, **kw)
                    ax[0, 2].errorbar([zc / 1e3 + 0.02 * (iw - 1)], [rq], [erq], fmt='o', **kw)
            say(f'| {zc} | ' + ' | '.join(row) + ' |')
say(); say('Summary over the depths from 500 um (largest |CTE / MC - 1| and chi2 per depth):'); say()
say('| MC | exit directions | w (um) | share: largest deviation | chi2 per depth | <Omega^2> ratio: largest deviation | chi2 per depth |'); say('|---|---|---|---|---|---|---|')
for (sm, ic, w), v in chi.items():
    v = np.array(v); say(f'| {"smoothed" if sm else "as tallied"} | {"cone 0.9" if ic else "all"} | {w:g} | {v[:, 2].max() * 100:.2f} % | {v[:, 0].mean():.2f} | {v[:, 3].max() * 100:.2f} % | {v[:, 1].mean():.2f} |')

# ---------------------------------------------------------------------- 2. exit along z against the gated MC
mcf = 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz'
d = np.load(mcf, allow_pickle=True); Z = d['Z']; taus = d['taus']; G = d['G'].real; Gg = d['Ggroups'].real
dZ_ = Z[:, None] - Z[None, :]; KZ = np.exp(-0.5 * (2 * dZ_ / a.s) ** 2 + 12.0 / a.T * 2 * dZ_)      # the CTE's smoothing, in gate depth
Gs = KZ @ G
zz = np.arange(100.0, 5950.0, 100.0); qmc = []; qms = []; emc = []; R = {w: [] for w in W}; Rp = {w: [] for w in W}
for zc in zz:
    m = (Z > zc - 50) & (Z <= zc + 50); g = G[m].sum(0); qmc.append(fit2(taus, g / g[0])); g = Gs[m].sum(0); qms.append(fit2(taus, g / g[0]))
    qs = [fit2(taus, x[m].sum(0) / x[m].sum(0)[0]) for x in Gg]; emc.append(np.std(qs, ddof=1) / math.sqrt(len(qs)))
    sel = (l > 2 * (zc - 50)) & (l <= 2 * (zc + 50))
    for w in W:
        g0 = W[w][0]['G0n'][sel].mean().real; R[w].append(W[w][0]['M2n'][sel].mean().real / g0)
        Rp[w].append(W[w][0]['M2n_par'][sel].mean().real / W[w][0]['M2n_perp'][sel].mean().real)
qmc = np.array(qmc); qms = np.array(qms); emc = np.array(emc); R = {w: np.array(v) for w, v in R.items()}
say(); say('## 2. Light in and out along z with the lateral weight, against the coherence-gated MC (30 um beam)'); say()
say('<Omega^2> of the CTE / <Omega^2> of the gated MC (first lags of g, 1 - g < 0.08) per gate, Z_g = l / 2, gates within 50 um. w = inf is the '
    'laterally integrated solution of the same run. The slab MC found the weighted <Omega^2> to stop changing below w of about 120-240 um from 0.5 mm. '
    f'The CTE is smoothed over {a.s:g} um rms in path length ({a.s / 2:g} um in gate depth), which biases it where the signal changes fast with depth '
    '(section 1); the second set of columns compares with the gated MC smoothed over the gates in the same way (G(Z, tau) with the same Gaussian), '
    'which removes that bias from the comparison.')
ZT = (300, 500, 700, 1000, 1300, 1600, 1900, 2500, 3000, 4000, 5000, 5900); ws = [math.inf] + WL
wn = lambda w: 'w = inf' if not np.isfinite(w) else f'w = {w:g} um'
say(); say('| Z_g (um) | gated MC <Omega^2> (1e6 rad2/s2) | smoothed | ' + ' | '.join('MC as is: ' + wn(w) if w == ws[0] else wn(w) for w in ws) + ' | '
           + ' | '.join('MC smoothed: ' + wn(w) if w == ws[0] else wn(w) for w in ws) + ' | flow along k / across k at the smallest w |')
say('|---|---|---|' + '---|' * (2 * len(ws) + 1))
for zc in ZT:
    i = int(np.argmin(abs(zz - zc)))
    say(f'| {zc} | {qmc[i] / 1e6:.2f} +- {emc[i] / 1e6:.2f} | {qms[i] / 1e6:.2f} | ' + ' | '.join(f'{R[w][i] / qmc[i]:.3f}' for w in ws) + ' | '
        + ' | '.join(f'{R[w][i] / qms[i]:.3f}' for w in ws) + f' | {Rp[WL[-1]][i]:.3f} |')
BANDS = ((500, 1000), (1000, 2000), (2000, 4000), (4000, 6000))
for q_, nm_ in ((qmc, 'gated MC as is'), (qms, 'gated MC smoothed as the CTE')):
    say(); say(f'| CTE / {nm_}: mean (range) per Z_g band (mm) | ' + ' | '.join(f'{lo / 1e3:g}-{hi / 1e3:g}' for lo, hi in BANDS) + ' |'); say('|---|' + '---|' * len(BANDS))
    for w in ws:
        say(f'| {wn(w)} | '
            + ' | '.join(f'{np.mean((R[w] / q_)[(zz >= lo) & (zz < hi)]):.3f} ({(R[w] / q_)[(zz >= lo) & (zz < hi)].min():.3f}-{(R[w] / q_)[(zz >= lo) & (zz < hi)].max():.3f})'
                         for lo, hi in BANDS) + ' |')

# ---------------------------------------------------------------------- 3. numerical checks of the k integral
say(); say('## 3. Numerical checks'); say()
def gate_q(o):
    """<Omega^2> along z per gate bin of zz from a dict of weighted quantities."""
    return np.array([o['M2n'][(l > 2 * (zc - 50)) & (l <= 2 * (zc + 50))].mean().real / o['G0n'][(l > 2 * (zc - 50)) & (l <= 2 * (zc + 50))].mean().real for zc in zz])


say('Largest change of <Omega^2> along z per gate, over the gates from 0.5 mm / from 1 mm:'); say()
say('| change | ' + ' | '.join(f'w = {w:g} um' for w in WL) + ' |'); say('|---|' + '---|' * len(WL))
if ICO is not None: rows = [(f'wavenumber grid of {len(ICO)} points (ratio 1.26) instead of {len(KK)} (ratio 1.12)', dict(idx=ICO))]
else: rows = [('every second wavenumber left out (spline through half the points)', dict(idx=np.arange(0, len(KK), 2) if len(KK) % 2 else np.r_[np.arange(0, len(KK) - 1, 2), len(KK) - 1]))]
for fr, nm in ((0.5, 'half'), (0.25, 'a quarter of')):
    ic_ = np.nonzero(KK <= KK[-1] * fr * 1.001)[0]
    rows.append((f'range cut at {nm} the largest wavenumber ({KK[ic_[-1]]:.4f} /um)', dict(idx=ic_)))
for nm, kw in rows:
    dv = {w: np.abs(gate_q(weighted(Q, w, **kw)[0]) / R[w] - 1) for w in WL}
    say(f'| {nm} | ' + ' | '.join(f'{dv[w][zz >= 500].max():.1e} / {dv[w][zz >= 1000].max():.1e}' for w in WL) + ' |')
fm = base + '_m4'
if ICO is None and glob.glob(fm + '*.npz'):
    l2_, Q2 = load(fm, KK); dv = {w: np.abs(gate_q(weighted(Q2, w)[0]) / R[w] - 1) for w in WL}
    say('| four more azimuthal orders at every k | ' + ' | '.join(f'{dv[w][zz >= 500].max():.1e} / {dv[w][zz >= 1000].max():.1e}' for w in WL) + ' |')

# ---------------------------------------------------------------------- figure
for j, lc in enumerate((1000.0, 2000.0, 4000.0, 6000.0, 10000.0)):
    i = int(np.argmin(abs(l - lc)))
    ax[0, 0].plot(KK[1:] * 1e3, (Q['G0n'][i, 1:] / Q['G0n'][i, 0]).real, '-', color=CL[j], lw=1.4, label=f'path {lc / 1e3:g} mm: light along z')
    ax[1, 0].plot(KK[1:] * 1e3, (Q['M2n'][i, 1:] / Q['M2n'][i, 0]).real, '-', color=CL[j], lw=1.4, label=f'path {lc / 1e3:g} mm')
for axx in (ax[0, 0], ax[1, 0]):
    axx.set_xscale('log'); axx.set_xlabel(r'transverse wavenumber k (1/mm)'); axx.axhline(0, color='#666666', lw=0.6); axx.legend(fontsize=7.5, frameon=False)
ax[0, 0].set_ylabel('detected light at k relative to k = 0'); ax[0, 0].set_title('(a) light in and out along z at the wavenumber k', loc='left', fontsize=10)
ax[1, 0].set_ylabel(r'second moment $G_0\langle\Omega^2\rangle$ at k relative to k = 0'); ax[1, 0].set_title('(d) its second moment (mean over the direction of k)', loc='left', fontsize=10)
ax[0, 1].axhline(1, color='#666666', lw=0.8); ax[0, 1].axhspan(0.99, 1.01, color='#e7f1fb', zorder=0)
ax[0, 1].set_xlabel(r'$Z_g$ = path length / 2 (mm)'); ax[0, 1].set_ylabel('share of the light inside the weight, slab MC / CTE')
for axx in (ax[0, 1], ax[0, 2]):
    axx.plot([], [], 'o', color='#666666', mfc='white', ms=4.5, label='slab MC as tallied'); axx.plot([], [], 'o', color='#666666', ms=4.5, label='slab MC smoothed as the CTE')
ax[0, 1].set_title(r'(b) check: share of the light, all exit directions (band: $\pm$1 %)', loc='left', fontsize=10); ax[0, 1].legend(fontsize=7.5, frameon=False, loc='lower right')
zf = np.arange(300.0, 3050.0, 50.0)
for iw, w in enumerate(WL):
    y = []
    for zc in zf:
        sel = (l >= 2 * zc - 200) & (l < 2 * zc + 200)
        y.append((W[w][0]['M2x'][sel].mean() / W[w][0]['G0x'][sel].mean()).real / (W[math.inf][0]['M2x'][sel].mean() / W[math.inf][0]['G0x'][sel].mean()).real)
    ax[0, 2].plot(zf / 1e3, y, '-', color=CL[iw], lw=1.4, label=f'CTE, w = {w:g} um')
ax[0, 2].axhline(1, color='#666666', lw=0.8); ax[0, 2].set_xlabel(r'$Z_g$ = path length / 2 (mm)'); ax[0, 2].set_ylabel(r'$\langle\Omega^2\rangle$ with the lateral weight / without')
ax[0, 2].set_title('(c) check: phase variance with a lateral weight, all exit directions', loc='left', fontsize=10); ax[0, 2].legend(fontsize=7.5, frameon=False, loc='upper right')
for iw, w in enumerate(ws):
    cl_ = '#666666' if not np.isfinite(w) else CL[iw - 1]
    ax[1, 1].plot(zz / 1e3, R[w] / qms, '-', color=cl_, lw=1.5, label='laterally integrated (k = 0)' if not np.isfinite(w) else f'lateral weight w = {w:g} um')
    ax[1, 1].plot(zz / 1e3, R[w] / qmc, ':', color=cl_, lw=1.0, label='dotted: against the MC as is' if iw == len(ws) - 1 else None)
ax[1, 1].axhline(1, color='#666666', lw=0.8); ax[1, 1].axhspan(0.98, 1.02, color='#e7f1fb', zorder=0); ax[1, 1].set_ylim(0.6, 1.6)
ax[1, 1].set_xlabel(r'gate depth $Z_g$ (mm)'); ax[1, 1].set_ylabel(r'$\langle\Omega^2\rangle$, CTE along z / gated MC')
ax[1, 1].set_title(r'(e) against the gated MC (30 um beam), smoothed alike (band: $\pm$2 %)', loc='left', fontsize=10); ax[1, 1].legend(fontsize=7.5, frameon=False)
ax[1, 2].semilogy(zz / 1e3, np.sqrt(qmc / 2), 'o', color='#191919', ms=3, label='gated MC')
for iw, w in enumerate(ws):
    ax[1, 2].semilogy(zz / 1e3, np.sqrt(R[w] / 2), '-', color='#666666' if not np.isfinite(w) else CL[iw - 1], lw=1.4,
                      label='CTE, k = 0' if not np.isfinite(w) else f'CTE, w = {w:g} um')
ax[1, 2].set_xlabel(r'gate depth $Z_g$ (mm)'); ax[1, 2].set_ylabel(r'$\sqrt{\langle\Omega^2\rangle / 2}$  (1/s)')
ax[1, 2].set_title('(f) Doppler width per gate', loc='left', fontsize=10); ax[1, 2].legend(fontsize=7.5, frameon=False)
fig.tight_layout(); fig.savefig(f'{a.out}/compare_beam{a.tag}.png', dpi=140)
open(f'{a.out}/compare_beam{a.tag}.md', 'w', encoding='utf-8').write('\n'.join(out) + '\n')
print('wrote', f'{a.out}/compare_beam{a.tag}.md', f'{a.out}/compare_beam{a.tag}.png')
