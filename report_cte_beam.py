"""Report of run_cte_beam.py: correlation transfer with a lateral weight against the coherence-gated MC for the flow
profiles and backdrops, the fourth moment, convergence, and the dependence on the radius w of the weight
(CPU; Claude, 5 Dec 2026) -> results_cte/compare_beam2.md / .png.

Usage: python report_cte_beam.py [--N 32 --kmax 0.04 --s 200] [--conv 48:0.04,64:0.02] [--fine 50] [--tag x]
  --conv  runs of the lean set with other numbers of ordinates (N:kmax) for the convergence section
  --fine  smoothing (um) of an extended Bromwich line of the lean set at --N, if solved
  --kext  largest wavenumber of an extension of the lean set in k at --N, if solved (weights of 30-40 um)
"""
import os, sys, glob, math, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
from cte_slab import pgrid
from cte_beam import lateral_weight
from run_cte_beam import fbase, WMU, MUS, Mk

ap = argparse.ArgumentParser()
ap.add_argument('--N', type=int, default=32)
ap.add_argument('--dz', type=float, default=10.0)
ap.add_argument('--T', type=float, default=32000.0)
ap.add_argument('--s', type=float, default=200.0)
ap.add_argument('--kmax', type=float, default=0.04)
ap.add_argument('--set', default='full')
ap.add_argument('--conv', default='48:0.04,64:0.02')
ap.add_argument('--fine', type=float, default=0.0)
ap.add_argument('--floor', type=float, default=1e-4, help='per path length, the wavenumbers from the first one where the light and the second moment are both '
                'below this fraction of their value at k = 0 (at two successive wavenumbers) are set to zero: the round-off of the Laplace inversion there '
                'is larger than the solution at deep gates')
ap.add_argument('--kext', type=float, default=0.0, help='kmax of an extension of the lean set in k (run_cte_beam.py --kfrom), for the smallest weights')
ap.add_argument('--wlist', default='960,480,240,120,60')
ap.add_argument('--out', default='results_cte')
ap.add_argument('--tag', default='')
ap.add_argument('--oldbins', action='store_true', help='gate bins (zc - 50, zc + 50] of the MC, centred 2.5 um too deep (as compare_beam2.md was made)')
a = ap.parse_args()
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

NF = 16384; LL = np.arange(NF) * a.T / NF; KEEP = LL < 12400.0; l = LL[KEEP]; out = []
WL = [float(x) for x in a.wlist.split(',')]; WS = [math.inf] + WL
wn = lambda w: 'w = inf' if not np.isfinite(w) else f'w = {w:g} um'
MCG = {('matched', 'pois'): 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz', ('static', 'pois'): 'results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz',
       ('matched', 'skew0.8'): 'results_mcG12_cases/mcC_GX_blood_skew0.8_zg6000_cap15.npz',
       ('matched', 'blunt3'): 'results_mcG12_cases/mcC_GX_blood_blunt3_zg6000_cap15.npz',
       ('matched', 'skewexp'): 'results_mcG12_cases/mcC_GX_blood_skewexp_zg6000_cap15.npz',
       ('static', 'blunt3'): 'results_mcG12_cases/mcC_GX_blood_static_blunt3_zg6000_cap15.npz',
       ('static', 'skewexp'): 'results_mcG12_cases/mcC_GX_blood_static_skewexp_zg6000_cap15.npz',
       ('matched', 'D1000v10'): 'results_mcG12_cases/mcC_GX_blood_D1000_v10_zg6000_cap15.npz'}
for _k, _f in MCG.items():                                            # runs made after this branch left master: read them from the main checkout
    if not os.path.exists(_f) and os.path.exists('../../../' + _f): MCG[_k] = '../../../' + _f
ZZ = np.arange(100.0, 5950.0, 100.0)
BANDS = ((500, 700), (700, 1000), (1000, 2000), (2000, 4000), (4000, 6000))
bname = ' | '.join(f'{lo / 1e3:g}-{hi / 1e3:g}' for lo, hi in BANDS)
CL = ('#666666', '#1b64be', '#f47230', '#2a9d5c', '#8a4fbf', '#c8a400', '#d0497f')


def say(s=''):
    print(s, flush=True); out.append(s)


class Run:
    """Solves on the Bromwich line of smoothing s, put together from several sets of files (globs): points of the line
    and wavenumbers may come from different runs (extensions with --pmin, --kfrom, the lean set). The cases are those
    of the last set of files; moments that not every set holds are left out."""
    def __init__(self, sources, s, N=None):
        self.s = s; p, self.win = pgrid(a.T, s); self.N = N; self.np_ = len(p); self.cache = {}; self.mk = {}
        fs = [sorted(glob.glob(g)) for g in sources]
        assert all(fs), f'no files for {sources}'
        d = np.load(fs[-1][0]); self.groups = {g.split(':')[0]: g.split(':')[1].split(',') for g in d['groups']}
        self.KK = np.unique(np.concatenate([np.load(f[0])['KK'] for f in fs])); nk = len(self.KK)
        keys = [k for k in d.files if '/' in k and all(k in np.load(f[0]).files for f in fs)]
        have = np.zeros((len(p), nk), bool); self.X = {}
        for f in [x for y in fs for x in y]:
            d = np.load(f); ip = d['ip']; m = ip < len(p); kk = d['KK']; ik = np.array([int(np.argmin(abs(self.KK - x))) for x in kk])
            assert np.allclose(self.KK[ik], kk, rtol=1e-9)
            gf = {g.split(':')[0]: g.split(':')[1].split(',') for g in d['groups']}
            for k in keys:
                g, nm = k.split('/'); x = d[k][m]
                if nm not in ('G0x', 'G0d'): x = x[..., [gf[g].index(pr) for pr in self.groups[g]]]
                if k not in self.X: self.X[k] = np.zeros((len(p), nk) + x.shape[2:], complex)
                self.X[k][np.ix_(ip[m], ik)] = x
            have[np.ix_(ip[m], ik)] = True
        assert have.all(), f'{sources} s {s}: {have.sum()} of {have.size} points (p, k)'

    def path(self, key):
        if key not in self.cache:
            X = self.X[key]; Y = np.zeros((NF // 2 + 1,) + X.shape[1:], complex)
            Y[:X.shape[0]] = X * self.win.reshape((-1,) + (1,) * (X.ndim - 1))
            F = NF / a.T * np.fft.irfft(Y, n=NF, axis=0)
            self.cache[key] = (F * np.exp(12.0 / a.T * LL).reshape((-1,) + (1,) * (X.ndim - 1)))[KEEP]
        return self.cache[key]

    def q(self, g, prof, what):
        """(nl, nk): light and moments along z ('G0n', 'M2n', 'M4n', 'M2n_par', 'M2n_perp'), of all exit directions
        ('G0x', 'M2x', 'M4x') or of the cone 0.9 ('G0c', 'M2c', 'M4c')."""
        ip = self.groups[g].index(prof); P = lambda k: self.path(f'{g}/{k}')
        if what == 'G0n': return P('G0d')[:, :, 0]
        if what == 'G0x': return P('G0x')
        if what == 'G0c': return P('G0d')[:, :, 1:] @ WMU
        if what == 'M2n': return 0.5 * (P('M2dpar')[:, :, 0, ip] + P('M2dperp')[:, :, 0, ip])
        if what == 'M2n_par': return P('M2dpar')[:, :, 0, ip]
        if what == 'M2n_perp': return P('M2dperp')[:, :, 0, ip]
        if what == 'M2x': return 0.5 * (P('M2par')[:, :, ip] + P('M2perp')[:, :, ip])
        if what == 'M2c': return np.einsum('lkj,j->lk', 0.5 * (P('M2dpar')[:, :, 1:, ip] + P('M2dperp')[:, :, 1:, ip]), WMU)
        if what == 'M4n': return P('M4d')[:, :, 0, ip]
        if what == 'M4x': return P('M4x')[:, :, ip]
        if what == 'M4c': return np.einsum('lkj,j->lk', P('M4d')[:, :, 1:, ip], WMU)
        raise KeyError(what)

    def mask(self, g, prof, kind):
        """(nl, nk): 1 up to the first wavenumber where the light and the second moment (of the exit kind n, x or c) are
        both below a.floor of their value at k = 0, there and at the next wavenumber; 0 from there on."""
        key = (g, prof, kind, a.floor)
        if key not in self.mk:
            big = np.zeros((len(l), len(self.KK)), bool)
            for q in ('G0' + kind, 'M2' + kind):
                Q = self.q(g, prof, q); big |= np.abs(Q) > a.floor * np.abs(Q[:, :1])
            low = ~big; low2 = low & np.c_[low[:, 1:], np.ones(len(l), bool)]
            first = np.where(low2.any(1), np.argmax(low2, axis=1), len(self.KK))
            self.mk[key] = (np.arange(len(self.KK))[None, :] < first[:, None]).astype(float)
        return self.mk[key]

    def w(self, g, prof, what, w, kcut=None):
        """The quantity with the lateral weight of radius w (inf: k = 0): (nl,)."""
        Q = self.q(g, prof, what)
        if not np.isfinite(w): return Q[:, 0]
        if a.floor > 0: Q = Q * self.mask(g, prof, what[2])
        idx = np.arange(len(self.KK)) if kcut is None else np.nonzero(self.KK <= kcut * 1.001)[0]
        return lateral_weight(self.KK[idx], Q[:, idx].T, w)[0]

    def gate(self, g, prof, w, num='M2n', den='G0n', kcut=None, half=50.0, zz=ZZ):
        """Ratio of two weighted quantities per gate bin (Z_g = l / 2 within half): <Omega^2> for the defaults."""
        A = self.w(g, prof, num, w, kcut); B = self.w(g, prof, den, w, kcut)
        return np.array([A[(l > 2 * (zc - half)) & (l <= 2 * (zc + half))].mean() / B[(l > 2 * (zc - half)) & (l <= 2 * (zc + half))].mean() for zc in zz])


def fitg(taus, g, lim, nterm):
    """Even polynomial fit of (1 - g) / tau^2 with nterm terms over the lags with 1 - g < lim: returns <Omega^2> and
    <Omega^4>. tau^2 is scaled, otherwise the least squares drops the columns beyond the second. With 2 terms and
    lim 0.08 (the fit of the earlier steps) <Omega^2> is right to 1e-4 but <Omega^4> 2-4 % low on the lags of the gated
    MC; with 4 terms and lim 0.5 the kurtosis of a Gaussian and of a mixture of two Gaussians comes out within 0.2 %."""
    over = np.nonzero(1 - g >= lim)[0]; n = over[0] if len(over) else len(taus)
    t2 = taus[1:n] ** 2; sc = t2[-1]; A = np.stack([(-t2 / sc) ** j for j in range(nterm)], 1)
    c = np.linalg.lstsq(A, (1 - g[1:n]) / t2, rcond=None)[0]
    return 2 * c[0], 24 * c[1] / sc


class GMC:
    """Gated MC: <Omega^2> per gate bin from the first lags (as in the earlier steps), as it is and with G(Z, tau)
    smoothed over the gates as the CTE is over the path length (Gaussian of s / 2 in Z_g); fourth moment from a
    four-term fit over the lags with 1 - g < 0.5."""
    def __init__(self, f, s):
        d = np.load(f, allow_pickle=True); Z = d['Z']; self.taus = taus = d['taus']; G = d['G'].real; Gg = d['Ggroups'].real
        dZ = Z[:, None] - Z[None, :]; KZ = np.exp(-0.5 * (2 * dZ / s) ** 2 + 12.0 / a.T * 2 * dZ); Gs = KZ @ G; Ggs = np.einsum('ij,gjt->git', KZ, Gg)
        r = {k: [] for k in ('q', 'qs', 'eq', 'q4', 'q4s', 'e4', 'e4s')}
        for zc in ZZ:
            # the MC's Z are the centres of its coherence gates (5 um apart), not bin edges: the bin (zc - 50, zc + 50] used until
            # 6 Dec is centred 2.5 um too deep (--oldbins; <Omega^2> of the MC then 1.2 % too high at 0.5 mm, 0.3 % at 1 mm).
            # Trapezoid over [zc - 50, zc + 50]
            dz_ = np.abs(Z - zc); m = np.where(dz_ < 50 - 1e-6, 1.0, np.where(dz_ < 50 + 1e-6, 0.5, 0.0))
            if a.oldbins: m = ((Z > zc - 50) & (Z <= zc + 50)).astype(float)
            nrm = lambda x: (m @ x) / (m @ x)[0]
            r['q'].append(fitg(taus, nrm(G), 0.08, 2)[0]); r['qs'].append(fitg(taus, nrm(Gs), 0.08, 2)[0])
            r['eq'].append(np.std([fitg(taus, nrm(x), 0.08, 2)[0] for x in Gg], ddof=1) / math.sqrt(len(Gg)))
            f3 = fitg(taus, nrm(G), 0.5, 4); f3s = fitg(taus, nrm(Gs), 0.5, 4)
            r['q4'].append(f3[1] / f3[0] ** 2); r['q4s'].append(f3s[1] / f3s[0] ** 2)
            kg = [fitg(taus, nrm(x), 0.5, 4) for x in Gg]; r['e4'].append(np.std([x[1] / x[0] ** 2 for x in kg], ddof=1) / math.sqrt(len(Gg)))
            kg = [fitg(taus, nrm(x), 0.5, 4) for x in Ggs]; r['e4s'].append(np.std([x[1] / x[0] ** 2 for x in kg], ddof=1) / math.sqrt(len(Gg)))
        for k, v in r.items(): setattr(self, k, np.array(v))


def bands(x):
    return ' | '.join(f'{np.mean(x[(ZZ >= lo) & (ZZ < hi)]):.3f}' for lo, hi in BANDS)


def bandsd(x):
    """Per band: mean of x - 1 and the largest |x - 1|."""
    return ' | '.join(f'{np.mean(x[(ZZ >= lo) & (ZZ < hi)]) - 1:+.1e} ({np.max(np.abs(x[(ZZ >= lo) & (ZZ < hi)] - 1)):.1e})' for lo, hi in BANDS)


def bandsr(x):
    return ' | '.join(f'{np.mean(x[(ZZ >= lo) & (ZZ < hi)]):.3f} ({x[(ZZ >= lo) & (ZZ < hi)].min():.3f}-{x[(ZZ >= lo) & (ZZ < hi)].max():.3f})' for lo, hi in BANDS)


R = Run([fbase(a.out, a.set, a.N, a.dz, a.kmax) + '_i0-*.npz'], a.s, a.N); KK = R.KK
say('# Correlation transfer with a lateral weight: flow profiles, backdrops, fourth moment, convergence, and the radius of the weight')
say()
say(f'Blood (GK alpha 0.49, g 0.96), mu_s 35/mm. N = {a.N} ordinates per hemisphere, grid {a.dz:g} um, {R.np_} points on the Bromwich line '
    f'(smoothing {a.s:g} um rms in path length), {len(KK)} wavenumbers from 0 to {KK[-1]:.4f} /um (k / mu_s to {KK[-1] / MUS:.2f}), azimuthal orders '
    f'M = 4 + 700 k (to 34 at the largest k), half-size eigenproblem. Light in and out along z with the lateral weight exp(-rho^2 / w^2) on the position of the last collision; '
    f'the solution is taken constant in k beyond the last wavenumber, where the weight exp(-u) left is '
    + ', '.join(f'{math.exp(-(KK[-1] * w / 2) ** 2):.1e} ({w:g} um)' for w in WL) + '. '
    f'<Omega^2> per gate at Z_g = l / 2 (gates within 50 um) against the coherence-gated MC (30 um beam) with the same profile and backdrop; '
    f'the gated MC is smoothed over the gates as the CTE is over the path length (Gaussian, {a.s / 2:g} um rms in Z_g), so that the smoothing does '
    f'not enter the comparison. ' + (f'Per path length, the wavenumbers from the first one where light and second moment are both below {a.floor:g} of their value at k = 0 '
    f'are set to zero (round-off of the Laplace inversion; section 4). ' if a.floor > 0 else '') + 'Bands of Z_g in mm.')
CASES = [(g, pr) for g in R.groups for pr in R.groups[g]]
bot = lambda g: 'static' if g.startswith('static') else 'matched'
mcs = {}
for g, pr in CASES:
    f = MCG.get((bot(g), pr))
    if f and os.path.exists(f): mcs[g, pr] = GMC(f, a.s)
Q2 = {(g, pr, w): R.gate(g, pr, w).real for g, pr in CASES for w in WS}

# ---------------------------------------------------------------------- 1. profiles and backdrops
say(); say('## 1. Flow profiles and backdrops: <Omega^2> of the CTE along z / gated MC'); say()
say('Mean over the gates of each band. pois: Poiseuille; skew0.8: (1 - u^2)(1 - 0.8 u); blunt3: 1 - |u|^3; skewexp: (1 - x)(1 - exp(-x / 0.1)), steep '
    'at the near wall (2 mm channel, 5 mm/s); D1000v10: Poiseuille in a 1 mm channel with 10 mm/s. Static: blood at rest below the channel.')
say(); say(f'| backdrop | profile | weight | {bname} |'); say('|---|---|---|' + '---|' * len(BANDS))
for g, pr in CASES:
    if (g, pr) not in mcs: continue
    for w in (math.inf, 240.0, 120.0, 60.0):
        if w in WS: say(f'| {bot(g)} | {pr} | {wn(w)} | {bands(Q2[g, pr, w] / mcs[g, pr].qs)} |')
say(); say('The same per gate at w = 120 um (CTE / gated MC smoothed alike):'); say()
ZT = (300, 500, 600, 700, 800, 1000, 1300, 1600, 1900, 2500, 3000, 4000, 5000, 5900)
say('| backdrop | profile | ' + ' | '.join(f'{z}' for z in ZT) + ' |'); say('|---|---|' + '---|' * len(ZT))
for g, pr in CASES:
    if (g, pr) in mcs: say(f'| {bot(g)} | {pr} | ' + ' | '.join(f'{(Q2[g, pr, 120.0] / mcs[g, pr].qs)[int(np.argmin(abs(ZZ - z)))]:.3f}' for z in ZT) + ' |')
say(); say('Does the solution carry the profile dependence that a beam factor could not? F = gated MC / CTE along z; F of a profile relative to F of '
           'Poiseuille with the same backdrop (1 = the same factor for both), laterally integrated and with the weight:')
say(); say(f'| backdrop | profile | weight | {bname} |'); say('|---|---|---|' + '---|' * len(BANDS))
for g, pr in CASES:
    if (g, pr) not in mcs or pr == 'pois' or (g, 'pois') not in mcs or pr[0] == 'D': continue
    for w in (math.inf, 240.0, 120.0, 60.0):
        if w in WS: say(f'| {bot(g)} | {pr} | {wn(w)} | {bands((mcs[g, pr].qs / Q2[g, pr, w]) / (mcs[g, "pois"].qs / Q2[g, "pois", w]))} |')

# ---------------------------------------------------------------------- 2. the radius of the weight
say(); say('## 2. Dependence on the radius of the weight: is the 30 um of the beam needed?'); say()
say('CTE along z / gated MC (smoothed alike) per gate against w, and the change of the CTE from one w to the next smaller one.')
for g, pr in [c for c in CASES if c in mcs and c[1] in ('pois', 'skewexp')]:
    say(); say(f'{bot(g)}, {pr}:'); say()
    say('| Z_g (um) | ' + ' | '.join(wn(w) for w in WS) + ' | ' + ' | '.join(f'{WS[i]:g} -> {WS[i + 1]:g}' for i in range(1, len(WS) - 1)) + ' | along k / across k at the smallest w |')
    say('|---|' + '---|' * (2 * len(WS) - 1))
    par = R.gate(g, pr, WS[-1], num='M2n_par', den='M2n_perp').real
    for z in ZT:
        i = int(np.argmin(abs(ZZ - z)))
        say(f'| {z} | ' + ' | '.join(f'{Q2[g, pr, w][i] / mcs[g, pr].qs[i]:.3f}' for w in WS) + ' | '
            + ' | '.join(f'{(Q2[g, pr, WS[j + 1]][i] / Q2[g, pr, WS[j]][i] - 1) * 100:+.1f} %' for j in range(1, len(WS) - 1)) + f' | {par[i]:.3f} |')

RK = None
if a.kext and glob.glob(fbase(a.out, 'lean', a.N, a.dz, a.kext) + '_kf*_i0-*.npz'):
    try: RK = Run([fbase(a.out, a.set, a.N, a.dz, a.kmax) + '_i0-*.npz', fbase(a.out, 'lean', a.N, a.dz, a.kext) + '_kf*_i0-*.npz'], a.s, a.N)
    except AssertionError as e: say(); say(f'(extension in k: incomplete, {e})')
if RK is not None:
    WK = [120.0, 60.0, 40.0, 30.0]
    say(); say(f'With the wavenumbers extended to {RK.KK[-1]:.4f} /um (azimuthal orders to {Mk(RK.KK[-1])}; weight exp(-u) left at the last wavenumber: '
               + ', '.join(f'{math.exp(-(RK.KK[-1] * w / 2) ** 2):.1e} ({w:g} um)' for w in WK) + '), CTE along z / gated MC (smoothed alike):')
    for g, pr in [(g, pr) for g in RK.groups for pr in RK.groups[g] if (g, pr) in mcs]:
        QK = {w: RK.gate(g, pr, w).real for w in WK}
        say(); say(f'{bot(g)}, {pr}:'); say()
        say('| Z_g (um) | ' + ' | '.join(wn(w) for w in WK) + ' | 60 -> 30 | w = 60 um with the range cut at ' + f'{KK[-1]:.3f} /um (as in the tables above) |'); say('|---|' + '---|' * (len(WK) + 2))
        for z in (200, 300, 400, 500, 600, 700, 800, 1000, 1300, 2000, 3000, 5000):
            i = int(np.argmin(abs(ZZ - z)))
            say(f'| {z} | ' + ' | '.join(f'{QK[w][i] / mcs[g, pr].qs[i]:.3f}' for w in WK) + f' | {(QK[30.0][i] / QK[60.0][i] - 1) * 100:+.1f} % | {Q2[g, pr, 60.0][i] / mcs[g, pr].qs[i]:.3f} |')
        mcs[g, pr].QK = QK

# ---------------------------------------------------------------------- 3. fourth moment
say(); say('## 3. Fourth moment'); say()
S = None; keys = ('nphot', 'cnt', 's2x', 's4x', 'lw', 'l2', 'l4', 'lww', 'lw2', 'lw4')
for f in sorted(glob.glob(f'{a.out}/mc/lat_matched_s*.npz')):
    d = np.load(f)
    if S is None: S = {k: d[k].astype(float) for k in keys + ('edges', 'wlat')}
    else:
        for k in keys: S[k] = S[k] + d[k]
if S is not None and 'matched2000/M4x' in R.X:
    ed = S['edges']; lc_ = 0.5 * (ed[:-1] + ed[1:]); dd_ = lc_[:, None] - lc_[None, :]
    KS = np.exp(-0.5 * (dd_ / a.s) ** 2 + 12.0 / a.T * dd_) / (math.sqrt(2 * math.pi) * a.s) * np.diff(ed)[None, :]; sm_ = lambda x: x @ KS.T
    say(f'Check against the slab MC with lateral weights ({S["nphot"] / 1e6:g} million photons, Poiseuille, matched, all exit directions, weight at the '
        'last collision; MC histograms smoothed in path length as the CTE): kurtosis <Omega^4> / <Omega^2>^2 of the paths within 200 um of 2 Z_g, CTE and MC '
        '(the MC error from the scatter of its six seeds is not kept in the summed tallies; the digits shown are within it at the depths from 1 mm).')
    WMC = [w for w in WL if np.min(abs(S['wlat'] - w)) < 1]
    say(); say('| Z_g (um) | ' + ' | '.join(f'{wn(w)}: CTE | MC' for w in [math.inf] + WMC) + ' |'); say('|---|' + '---|' * (2 * len(WMC) + 2))
    for zc in (500, 700, 1000, 1500, 2000, 3000):
        m = (ed[:-1] >= 2 * zc - 200) & (ed[:-1] < 2 * zc + 200); sel = (l >= 2 * zc - 200) & (l < 2 * zc + 200); row = []
        for w in [math.inf] + WMC:
            g0, m2, m4 = (R.w('matched2000', 'pois', k, w)[sel].mean().real for k in ('G0x', 'M2x', 'M4x'))
            if np.isfinite(w): jw = int(np.argmin(abs(S['wlat'] - w))); n0, s2, s4 = sm_(S['lw'][jw, 0])[m].sum(), sm_(S['l2'][jw, 0])[m].sum(), sm_(S['l4'][jw, 0])[m].sum()
            else: n0, s2, s4 = sm_(S['cnt'])[m].sum(), sm_(S['s2x'])[m].sum(), sm_(S['s4x'])[m].sum()
            row.append(f'{m4 * g0 / m2 ** 2:.3f} | {s4 * n0 / s2 ** 2:.3f}')
        say(f'| {zc} | ' + ' | '.join(row) + ' |')
say(); say('Kurtosis along z per gate against the gated MC (four-term fit of (1 - g) / tau^2 over the lags with 1 - g < 0.5, which returns the kurtosis of a '
           'Gaussian and of a two-Gaussian mixture on the same lags within 0.2 %; MC smoothed alike, standard error from its eight groups). A Gaussian '
           'distribution of the Doppler frequency has 3.')
for g, pr in [c for c in CASES if c in mcs and f'{c[0]}/M4d' in R.X and R.groups[c[0]].index(c[1]) == 0]:
    K4 = {w: (R.gate(g, pr, w, num='M4n', den='G0n') / R.gate(g, pr, w) ** 2).real for w in WS}
    say(); say(f'{bot(g)}, {pr}:'); say()
    say('| Z_g (um) | gated MC | ' + ' | '.join(f'CTE {wn(w)}' for w in WS) + ' |'); say('|---|---|' + '---|' * len(WS))
    for z in ZT:
        i = int(np.argmin(abs(ZZ - z))); say(f'| {z} | {mcs[g, pr].q4s[i]:.2f} +- {mcs[g, pr].e4s[i]:.2f} | ' + ' | '.join(f'{K4[w][i]:.2f}' for w in WS) + ' |')
    mcs[g, pr].K4 = K4

# ---------------------------------------------------------------------- 4. convergence
say(); say('## 4. Convergence'); say()
dv = lambda x, y, lo=500: f'{np.max(np.abs(x / y - 1)[ZZ >= lo]):.1e}'
say('Largest change of <Omega^2> along z per gate, over the gates from 0.5 mm / from 1 mm (Poiseuille, matched):'); say()
say('| change | ' + ' | '.join(wn(w) for w in WL) + ' |'); say('|---|' + '---|' * len(WL))
for fr, nm in ((0.5, 'half'), (0.25, 'a quarter of')):
    kc = KK[np.nonzero(KK <= KK[-1] * fr * 1.001)[0][-1]]
    say(f'| range cut at {nm} the largest wavenumber ({kc:.4f} /um) | '
        + ' | '.join(f'{dv(R.gate("matched2000", "pois", w, kcut=kc).real, Q2["matched2000", "pois", w])} / {dv(R.gate("matched2000", "pois", w, kcut=kc).real, Q2["matched2000", "pois", w], 1000)}' for w in WL) + ' |')
def atfloor(fl, fn):
    old = a.floor; a.floor = fl
    try: return fn()
    finally: a.floor = old


for fl in (0.0, 1e-4, 3e-4, 1e-3):
    if fl == a.floor: continue
    x = {w: atfloor(fl, lambda: R.gate('matched2000', 'pois', w).real) for w in WL}
    say(f'| wavenumbers cut at the floor {fl:g} of the value at k = 0 instead of {a.floor:g} (0: no cut) | '
        + ' | '.join(f'{dv(x[w], Q2["matched2000", "pois", w])} / {dv(x[w], Q2["matched2000", "pois", w], 1000)}' for w in WL) + ' |')
RC = {a.N: R}
for item in [x for x in a.conv.split(',') if ':' in x]:
    n_, k_ = item.split(':')
    if glob.glob(fbase(a.out, 'lean', int(n_), a.dz, float(k_)) + '_i0-*.npz'):
        try: RC[int(n_)] = Run([fbase(a.out, 'lean', int(n_), a.dz, float(k_)) + '_i0-*.npz'], a.s, int(n_))
        except AssertionError as e: say(f'(N = {n_}: incomplete, {e})')
NS = sorted(RC)
if len(NS) > 1:
    say(); say(f'Ordinates per hemisphere (smoothing {a.s:g} um; the run with N = 64 has wavenumbers to 0.02 /um; each pair is compared on the wavenumbers that '
               f'both have, which for w = 120 um against N = 64 is a range cut at 0.02 /um). <Omega^2> along z, '
               f'ratio to the largest N available for that w, minus 1: mean per band (largest deviation of a gate):')
    say(); say(f'| case | weight | N | {bname} |'); say('|---|---|---|' + '---|' * len(BANDS))
    for g, pr in (('matched2000', 'pois'), ('matched2000', 'skewexp'), ('static2000', 'pois')):
        for w in (math.inf, 240.0, 120.0, 60.0):
            ok = [n for n in NS if (g in RC[n].groups and pr in RC[n].groups[g]) and (not np.isfinite(w) or math.exp(-(RC[n].KK[-1] * w / 2) ** 2) < 0.3)]
            if len(ok) < 2 or w not in WS: continue
            for n in ok[:-1]:
                kc = min(RC[n].KK[-1], RC[ok[-1]].KK[-1])
                say(f'| {bot(g)} {pr} | {wn(w)} | {n} / {ok[-1]} | {bandsd(RC[n].gate(g, pr, w, kcut=kc).real / RC[ok[-1]].gate(g, pr, w, kcut=kc).real)} |')
    if 48 in RC:
        say(); say('The same at the shallow gates, N = 32 / 48 - 1 per gate at w = 60 um (matched, Poiseuille): '
                   + ', '.join(f'{(RC[a.N].gate("matched2000", "pois", 60.0).real / RC[48].gate("matched2000", "pois", 60.0).real - 1)[int(np.argmin(abs(ZZ - z)))]:+.1e} ({z} um)' for z in (100, 200, 300, 400)) + '.')
    say(); say('Against the gated MC (smoothed alike) at the largest N of each weight:'); say()
    say(f'| case | weight | N | {bname} |'); say('|---|---|---|' + '---|' * len(BANDS))
    for g, pr in (('matched2000', 'pois'), ('matched2000', 'skewexp'), ('static2000', 'pois')):
        for w in (math.inf, 240.0, 120.0, 60.0):
            ok = [n for n in NS if (g in RC[n].groups and pr in RC[n].groups[g]) and (not np.isfinite(w) or math.exp(-(RC[n].KK[-1] * w / 2) ** 2) < 0.01 or RC[n].KK[-1] >= KK[-1] * 0.999)]
            if w in WS and ok and (g, pr) in mcs: say(f'| {bot(g)} {pr} | {wn(w)} | {ok[-1]} | {bandsr(RC[ok[-1]].gate(g, pr, w).real / mcs[g, pr].qs)} |')
RF = None
if a.fine and glob.glob(fbase(a.out, 'lean', a.N, a.dz, a.kmax) + '_i[1-9]*-*.npz'):
    src = [fbase(a.out, a.set, a.N, a.dz, a.kmax) + '_i0-*.npz', fbase(a.out, 'lean', a.N, a.dz, a.kmax) + '_i[1-9]*-*.npz']
    if a.kext and glob.glob(fbase(a.out, 'lean', a.N, a.dz, a.kext) + '_kf*_i[1-9]*-*.npz'): src.append(fbase(a.out, 'lean', a.N, a.dz, a.kext) + '_kf*_i*-*.npz')
    try: RF = Run(src, a.fine, a.N)
    except AssertionError as e: say(f'(fine smoothing: incomplete, {e})')
if RF is not None:
    WSF = WS + ([40.0, 30.0] if RF.KK[-1] > 0.07 else [])
    say(); say(f'Smoothing {a.fine:g} um rms in path length ({RF.np_} points on the Bromwich line, N = {a.N}, wavenumbers to {RF.KK[-1]:.4f} /um) against the gated MC '
               f'smoothed over {a.fine / 2:g} um in Z_g and as it is; bands and gates as above:')
    say(); say(f'| case | weight | gated MC | {bname} |'); say('|---|---|---|' + '---|' * len(BANDS))
    mcf = {}
    for g, pr in (('matched2000', 'pois'), ('matched2000', 'skewexp'), ('static2000', 'pois')):
        if (g, pr) not in mcs or g not in RF.groups or pr not in RF.groups[g]: continue
        mcf[g, pr] = GMC(MCG[bot(g), pr], a.fine)
        for w in WSF:
            x = RF.gate(g, pr, w).real
            say(f'| {bot(g)} {pr} | {wn(w)} | smoothed alike | {bandsr(x / mcf[g, pr].qs)} |')
            if w in (math.inf, 120.0, 60.0, 30.0): say(f'| {bot(g)} {pr} | {wn(w)} | as it is | {bandsr(x / mcf[g, pr].q)} |')
    ZF = (100, 200, 300, 400, 500, 600, 700, 800, 1000, 1300, 1600, 1900, 2500, 3000, 4000, 5000, 5900)
    say(); say('Per gate, CTE / gated MC as it is:'); say()
    say('| case | weight | ' + ' | '.join(f'{z}' for z in ZF) + ' |'); say('|---|---|' + '---|' * len(ZF))
    for (g, pr), mc in mcf.items():
        for w in (math.inf, 240.0, 120.0, 60.0, 40.0, 30.0):
            if w in WSF: say(f'| {bot(g)} {pr} | {wn(w)} | ' + ' | '.join(f'{(RF.gate(g, pr, w).real / mc.q)[int(np.argmin(abs(ZZ - z)))]:.3f}' for z in ZF) + ' |')
            if w in WSF: mc.QF = getattr(mc, 'QF', {}); mc.QF[w] = RF.gate(g, pr, w).real
    say(); say(f'Per gate, CTE / gated MC smoothed alike ({a.fine / 2:g} um rms in Z_g; the comparison that tests the model: below 0.5 mm <Omega^2> rises so steeply '
               'with depth, while the light falls, that even this smoothing changes the MC by tens of per cent at 100-200 um):'); say()
    say('| case | weight | ' + ' | '.join(f'{z}' for z in ZF) + ' |'); say('|---|---|' + '---|' * len(ZF))
    for (g, pr), mc in mcf.items():
        for w in (math.inf, 240.0, 120.0, 60.0, 40.0, 30.0):
            if w in WSF: say(f'| {bot(g)} {pr} | {wn(w)} | ' + ' | '.join(f'{(mc.QF[w] / mc.qs)[int(np.argmin(abs(ZZ - z)))]:.3f}' for z in ZF) + ' |')
    say(); say('Gated MC smoothed alike / as it is, per gate: ' + ', '.join(f'{(mcf[g0x].qs / mcf[g0x].q)[int(np.argmin(abs(ZZ - z)))]:.3f} ({z})' for g0x in [('matched2000', 'pois')] for z in ZF[:9]) + ' (Poiseuille, matched).')

# ---------------------------------------------------------------------- figure
fig, ax = plt.subplots(2, 3, figsize=(16, 9.2)); zk = ZZ / 1e3
g0 = ('matched2000', 'pois')
for iw, w in enumerate(WS):
    ax[0, 0].plot(zk, Q2[g0 + (w,)] / mcs[g0].qs, '-', color=CL[iw], lw=1.5, label='laterally integrated (k = 0)' if iw == 0 else f'lateral weight {wn(w)}')
ax[0, 0].set_title(r'(a) Poiseuille, matched: CTE along z / gated MC (band: $\pm$2 %)', loc='left', fontsize=10)
LS = {'pois': '-', 'skew0.8': '--', 'skewexp': ':', 'blunt3': '-.', 'D1000v10': (0, (5, 1, 1, 1, 1, 1))}
for j, w in ((1, math.inf), (2, 120.0)):
    for g, pr in CASES:
        if (g, pr) not in mcs or w not in WS: continue
        ax[0, j].plot(zk, Q2[g, pr, w] / mcs[g, pr].qs, ls=LS[pr], color='#1b64be' if bot(g) == 'matched' else '#f47230', lw=1.4, label=f'{bot(g)}, {pr}')
    ax[0, j].set_title(('(b) all cases, laterally integrated' if j == 1 else '(c) all cases, lateral weight w = 120 um') + r' (band: $\pm$2 %)', loc='left', fontsize=10)
for axx in ax[0]:
    axx.axhline(1, color='#666666', lw=0.8); axx.axhspan(0.98, 1.02, color='#e7f1fb', zorder=0); axx.set_ylim(0.55, 1.45)
    axx.set_xlabel(r'gate depth $Z_g$ (mm)'); axx.set_ylabel(r'$\langle\Omega^2\rangle$, CTE along z / gated MC'); axx.legend(fontsize=7.5, frameon=False, ncol=2)
QK = getattr(mcs[g0], 'QK', {}); wk = sorted(set(WL) | set(QK), reverse=True); wx = np.array(wk)
for j, z in enumerate((300, 500, 700, 1000, 2500, 4000)):
    i = int(np.argmin(abs(ZZ - z)))
    ax[1, 0].plot(wx, [(QK[w] if w in QK else Q2[g0 + (w,)])[i] / mcs[g0].qs[i] for w in wk], 'o-', color=CL[j + 1], ms=4, lw=1.3, label=f'$Z_g$ = {z / 1e3:g} mm')
    ax[1, 0].plot([2200], [Q2[g0 + (math.inf,)][i] / mcs[g0].qs[i]], 's', color=CL[j + 1], ms=4)
ax[1, 0].axvline(30, color='#666666', lw=0.8, ls=':'); ax[1, 0].text(0.045, 0.03, 'beam: 30 um', fontsize=8, color='#666666', transform=ax[1, 0].transAxes)
ax[1, 0].set_xscale('log'); ax[1, 0].set_xlim(25, 2600); ax[1, 0].set_ylim(0.7, 1.6); ax[1, 0].axhline(1, color='#666666', lw=0.8); ax[1, 0].axhspan(0.98, 1.02, color='#e7f1fb', zorder=0)
ax[1, 0].set_xlabel('radius w of the lateral weight (um); squares: laterally integrated'); ax[1, 0].set_ylabel(r'$\langle\Omega^2\rangle$, CTE along z / gated MC')
ax[1, 0].set_title(f'(d) Poiseuille, matched: against the radius w (smoothing {a.s:g} um)', loc='left', fontsize=10); ax[1, 0].legend(fontsize=7.5, frameon=False, ncol=2)
if RF is not None and g0 in mcf:
    mc = mcf[g0]; CE = {math.inf: '#666666', 240.0: '#2a9d5c', 120.0: '#8a4fc0', 60.0: '#c9a400', 40.0: '#f47230', 30.0: '#1b64be'}
    for w in [w for w in CE if w in mc.QF]:
        ax[1, 1].plot(zk, mc.QF[w] / mc.qs, '-', color=CE[w], lw=1.5, label='laterally integrated' if not np.isfinite(w) else wn(w))
        if w in (60.0, 30.0): ax[1, 1].plot(zk, mc.QF[w] / mc.q, ':', color=CE[w], lw=1.2, label=f'{wn(w)}, MC as it is')
    ax[1, 1].axhline(1, color='#666666', lw=0.8); ax[1, 1].axhspan(0.98, 1.02, color='#e7f1fb', zorder=0)
    ax[1, 1].set_xlim(0, 1.5); ax[1, 1].set_ylim(0.7, 1.6); ax[1, 1].legend(fontsize=7.5, frameon=False, ncol=2)
    ax[1, 1].set_ylabel(r'$\langle\Omega^2\rangle$, CTE along z / gated MC')
    ax[1, 1].set_title(f'(e) shallow gates, smoothing {a.fine:g} um (MC smoothed alike)', loc='left', fontsize=10)
elif len(NS) > 1:
    for j, (g, pr) in enumerate((('matched2000', 'pois'), ('matched2000', 'skewexp'), ('static2000', 'pois'))):
        for w, ls in ((math.inf, ':'), (240.0, '-')):
            ok = [n for n in NS if g in RC[n].groups and pr in RC[n].groups[g]]
            ref = RC[ok[-1]].gate(g, pr, w).real
            for n, lw_ in zip(ok[:-1], (1.0, 1.8)):
                ax[1, 1].plot(zk, RC[n].gate(g, pr, w).real / ref, ls=ls, color=CL[j + 1], lw=lw_, label=f'{bot(g)} {pr}, N = {n} / {ok[-1]}, {wn(w)}')
    ax[1, 1].axhline(1, color='#666666', lw=0.8); ax[1, 1].set_ylim(0.95, 1.05); ax[1, 1].legend(fontsize=6.5, frameon=False, ncol=2)
    ax[1, 1].set_ylabel(r'$\langle\Omega^2\rangle$ along z relative to the largest N'); ax[1, 1].set_title('(e) ordinates per hemisphere', loc='left', fontsize=10)
ax[1, 1].set_xlabel(r'gate depth $Z_g$ (mm)')
if hasattr(mcs[g0], 'K4'):
    mc = mcs[g0]; ax[1, 2].errorbar(zk, mc.q4s, mc.e4s, fmt='o', color='#191919', ms=3, lw=0.8, label='gated MC (four-term fit of the lags)')
    for iw, w in enumerate(WS):
        if w in (math.inf, 240.0, 120.0, 60.0): ax[1, 2].plot(zk, mc.K4[w], '-', color=CL[iw], lw=1.4, label='CTE, k = 0' if iw == 0 else f'CTE, {wn(w)}')
    ax[1, 2].set_ylim(1.5, 8); ax[1, 2].axhline(3, color='#666666', lw=0.8); ax[1, 2].legend(fontsize=7.5, frameon=False)
ax[1, 2].set_xlabel(r'gate depth $Z_g$ (mm)'); ax[1, 2].set_ylabel(r'kurtosis $\langle\Omega^4\rangle / \langle\Omega^2\rangle^2$')
ax[1, 2].set_title('(f) Poiseuille, matched: fourth moment along z', loc='left', fontsize=10)
fig.tight_layout(); fig.savefig(f'{a.out}/compare_beam2{a.tag}.png', dpi=140)
open(f'{a.out}/compare_beam2{a.tag}.md', 'w', encoding='utf-8').write('\n'.join(out) + '\n')
print('wrote', f'{a.out}/compare_beam2{a.tag}.md', f'{a.out}/compare_beam2{a.tag}.png')
