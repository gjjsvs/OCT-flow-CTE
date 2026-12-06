"""Shallow gates (0.1-0.8 mm) of the blood channel: the plain EHF and the correlation transfer with a lateral weight
against the coherence-gated MC (CPU; Claude, 5-6 Dec 2026). Models doc section 12b.

Two routes to the gates above about 0.5 mm depth, where the beam's 30 um matters:
  ehf     the plain EHF (ehf_fast.EHFfast, real phase function, 30 um beam focused at 1 mm) at the true profile, per
          plane Z on the MC's gate grid -> results_cte/shallow/ehf_<profile>.npz
  cte     run_cte_beam.py --set shallow --T 8000 (900 um slab; exact for gates above 0.8 mm), N = 32, 48, 64, wavenumbers
          to 0.16 /um
  report  <Omega^2> and kurtosis per gate of both against the gated MC -> results_cte/compare_shallow.md / .png

Usage: python compare_cte_shallow.py --stage ehf --profile pois
       python compare_cte_shallow.py --stage report
"""
import os, sys, glob, math, argparse, time
sys.path.insert(0, os.getcwd())
import numpy as np

DCH, VMAX = 2000.0, 5000.0
MCF = {'pois': 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz', 'skewexp': 'results_mcG12_cases/mcC_GX_blood_skewexp_zg6000_cap15.npz'}
for _k, _f in MCF.items():                                            # runs made after this branch left master: read them from the main checkout
    if not os.path.exists(_f) and os.path.exists('../../../' + _f): MCF[_k] = '../../../' + _f


def vel(z, prof):
    """v(z) (um/s) of the profiles of run_cte_beam.vprime: pois, skewexp."""
    z = np.asarray(z, float); x = z / DCH; u = 2 * x - 1
    if prof == 'pois': f = 1 - u * u
    elif prof == 'skewexp':
        xx = np.linspace(0.0, 1.0, 20001); f = (1 - x) * (1 - np.exp(-x / 0.1)) / float(((1 - xx) * (1 - np.exp(-xx / 0.1))).max())
    else: raise KeyError(prof)
    return np.where((z > 0) & (z < DCH), VMAX * f, 0.0)


def fitg(taus, g, lim, nterm):
    """As report_cte_beam.fitg: even polynomial fit of (1 - g) / tau^2 with nterm terms over the lags with 1 - g < lim;
    returns <Omega^2> and <Omega^4>."""
    over = np.nonzero(1 - g >= lim)[0]; n = over[0] if len(over) else len(taus)
    t2 = taus[1:n] ** 2; sc = t2[-1]; A = np.stack([(-t2 / sc) ** j for j in range(nterm)], 1)
    c = np.linalg.lstsq(A, (1 - g[1:n]) / t2, rcond=None)[0]
    return 2 * c[0], 24 * c[1] / sc


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', default='report')
    ap.add_argument('--profile', default='pois')
    ap.add_argument('--zmax', type=float, default=900.0)
    ap.add_argument('--nfine', type=int, default=80, help='EHF: lateral grid refinement (EHFfast nfine; its default 10 leaves <Omega^2> 2-12 % high and the kurtosis far off, 80 = 160 to six digits)')
    ap.add_argument('--zlist', default='', help='EHF: only these planes (um; convergence check), no file written')
    ap.add_argument('--out', default='results_cte')
    ap.add_argument('--oldbins', action='store_true', help='report: gate bins (zc - h, zc + h] of the MC, centred 2.5 um too deep (the earlier steps)')
    a = ap.parse_args()
    os.makedirs(f'{a.out}/shallow', exist_ok=True)

    if a.stage == 'ehf':
        from invert_global import Medium
        from run_cte_beam import vprime
        d = np.load(MCF[a.profile], allow_pickle=True); Z = d['Z']; taus = d['taus']; Z = Z[Z <= a.zmax + 1e-6]
        med = Medium('blood', gk_alpha=float(d['gk_alpha']), zdata=a.zmax); M = med.model('real'); M.nfine = a.nfine
        zt = np.linspace(1.0, 899.0, 450); dv = np.gradient(vel(zt, a.profile), zt)
        assert np.allclose(dv[2:-2], vprime(zt, a.profile)[2:-2], rtol=2e-3, atol=1e-3), 'profile differs from run_cte_beam.vprime'
        assert abs(med.dz - (Z[1] - Z[0])) < 1e-9 and abs(M.Zb[0] - Z[0]) < 1e-9
        if a.zlist: Z = np.array([float(x) for x in a.zlist.split(',')])
        js = np.round(Z / med.dz).astype(int) - 1; vl = vel(med.zc, a.profile); vp = vel(Z, a.profile)
        print(f'EHF {a.profile}: {len(Z)} planes to {Z[-1]:g} um, {len(taus)} lags, mixture error {M.kerr:.1e}, nfine {a.nfine}', flush=True)
        t0 = time.time(); G = np.zeros((len(Z), len(taus)))
        for i, (j, v) in enumerate(zip(js, vp)):
            G[i] = M.curve(j, vl, v, taus)
            if i % 20 == 0 or a.zlist: print(f'   {Z[i]:6.0f} um  {time.time() - t0:.0f} s  <Omega^2> {fitg(taus, G[i] / G[i, 0], 0.08, 2)[0]:.5e}', flush=True)
        if not a.zlist:
            np.savez(f'{a.out}/shallow/ehf_{a.profile}.npz', Z=Z, taus=taus, G=G, nfine=a.nfine); print('saved', flush=True)

    if a.stage == 'report':
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from cte_slab import pgrid
        from cte_beam import lateral_weight
        T, S, NF, FLOOR = 8000.0, 50.0, 16384, 1e-4
        LL = np.arange(NF) * T / NF; KEEP = LL < 1800.0; l = LL[KEEP]; out = []
        ZZ = np.array([100.0, 150.0, 200.0, 250.0, 300.0, 350.0, 400.0, 500.0, 600.0, 700.0, 800.0]); HALF = 25.0
        PROFS = ('pois', 'skewexp'); PNAME = {'pois': 'Poiseuille', 'skewexp': 'skewexp'}; g0 = 'matched900'

        def say(s=''):
            print(s, flush=True); out.append(s)

        class Run:
            """Solves of the set shallow (as report_cte_beam.Run, for one Bromwich line): wavenumbers of several runs merged."""
            def __init__(self, sources, s=None):
                p, self.win = pgrid(T, s or S); fs = [x for g in sources for x in sorted(glob.glob(g))]; assert fs, sources
                d = np.load(fs[0]); self.profs = str(d['groups'][0]).split(':')[1].split(',')
                self.KK = np.unique(np.concatenate([np.load(f)['KK'] for f in fs])); nk = len(self.KK); have = np.zeros((len(p), nk), bool); self.X = {}
                for f in fs:
                    d = np.load(f); ip = d['ip']; m = ip < len(p); ik = np.array([int(np.argmin(abs(self.KK - x))) for x in d['KK']])
                    for k in (x for x in d.files if '/' in x):
                        if k not in self.X: self.X[k] = np.zeros((len(p), nk) + d[k].shape[2:], complex)
                        self.X[k][np.ix_(ip[m], ik)] = d[k][m]
                    have[np.ix_(ip[m], ik)] = True
                assert have.all(), f'{sources}: {have.sum()} of {have.size} points (p, k)'
                self.cache = {}; self.mk = {}

            def path(self, key):
                if key not in self.cache:
                    X = self.X[f'{g0}/{key}']; Y = np.zeros((NF // 2 + 1,) + X.shape[1:], complex)
                    Y[:X.shape[0]] = X * self.win.reshape((-1,) + (1,) * (X.ndim - 1))
                    F = NF / T * np.fft.irfft(Y, n=NF, axis=0)
                    self.cache[key] = (F * np.exp(12.0 / T * LL).reshape((-1,) + (1,) * (X.ndim - 1)))[KEEP]
                return self.cache[key]

            def q(self, prof, what):
                ip = self.profs.index(prof)
                if what == 'G0': return self.path('G0d')[:, :, 0]
                if what == 'M2': return 0.5 * (self.path('M2dpar')[:, :, 0, ip] + self.path('M2dperp')[:, :, 0, ip])
                if what == 'M4': return self.path('M4d')[:, :, 0, ip]

            def mask(self, prof):
                if prof not in self.mk:
                    big = np.zeros((len(l), len(self.KK)), bool)
                    for w_ in ('G0', 'M2'):
                        Q = self.q(prof, w_); big |= np.abs(Q) > FLOOR * np.abs(Q[:, :1])
                    low = ~big; low2 = low & np.c_[low[:, 1:], np.ones(len(l), bool)]
                    first = np.where(low2.any(1), np.argmax(low2, axis=1), len(self.KK))
                    self.mk[prof] = (np.arange(len(self.KK))[None, :] < first[:, None]).astype(float)
                return self.mk[prof]

            def w(self, prof, what, w, kcut=None, floor=True):
                Q = self.q(prof, what)
                if not np.isfinite(w): return Q[:, 0].real
                if floor: Q = Q * self.mask(prof)
                idx = np.arange(len(self.KK)) if kcut is None else np.nonzero(self.KK <= kcut * 1.001)[0]
                return lateral_weight(self.KK[idx], Q[:, idx].T, w)[0].real

            def gate(self, prof, w, num='M2', den='G0', **kw):
                A = self.w(prof, num, w, **kw); B = self.w(prof, den, w, **kw)
                return np.array([A[(l > 2 * (zc - HALF)) & (l <= 2 * (zc + HALF))].mean() / B[(l > 2 * (zc - HALF)) & (l <= 2 * (zc + HALF))].mean() for zc in ZZ])

        def rate(taus, g, lev):
            """1 / lag at which g falls to lev (linear in log tau between the lags; nan if it does not)."""
            i = np.nonzero(g < lev)[0]
            if not len(i) or i[0] < 2: return math.nan
            i = i[0]; x = (g[i - 1] - lev) / (g[i - 1] - g[i])
            return 1 / math.exp(math.log(taus[i - 1]) + x * math.log(taus[i] / taus[i - 1]))

        def pade(taus, q2, kurt):
            """Closure of g from the second moment and the kurtosis (kernel_analyse.pade): exp(-y / (1 + kappa y)), y = tau^2 <Omega^2> / 2,
            kappa = (kurtosis - 3) / 6 (matches the tau^4 term); kappa < 0: exp(-y (1 - kappa y))."""
            y = 0.5 * q2 * taus ** 2; ka = (kurt - 3) / 6
            return np.exp(-y / (1 + ka * y)) if ka >= 0 else np.exp(-y * (1 - ka * y))

        def gmix(taus, q2, kurt):
            """Closure for a kurtosis above 3: Gaussian phase statistics per path with a gamma-distributed variance over the paths,
            g = (1 + c y)^(-1 / c), y = tau^2 <Omega^2> / 2, c = (kurtosis - 3) / 3 (same tau^4 term as pade, no plateau at long lags);
            below 3 the pade form."""
            y = 0.5 * q2 * taus ** 2; c = (kurt - 3) / 3
            return (1 + c * y) ** (-1 / c) if c > 1e-6 else pade(taus, q2, kurt)

        def dmax(taus, gm, g):
            """Largest |g_model - g| over the lags with g > 0.05."""
            m = g > 0.05; return float(np.abs(gm[m] - g[m]).max())

        class Curves:
            """<Omega^2>, kurtosis and rates of g per gate bin from G(Z, tau) on planes Z (the fits of report_cte_beam.GMC)."""
            def __init__(self, Z, taus, G, groups=None, smooth=False):
                if smooth:
                    dZ = Z[:, None] - Z[None, :]; KZ = np.exp(-0.5 * (2 * dZ / S) ** 2 + 12.0 / T * 2 * dZ); G = KZ @ G
                    if groups is not None: groups = np.einsum('ij,gjt->git', KZ, groups)
                r = {k: [] for k in ('q', 'eq', 'k', 'ek', 're', 'rh', 'g', 'sg')}
                for zc in ZZ:
                    # the MC's Z are the centres of its coherence gates (5 um apart), not bin edges: a bin (zc - h, zc + h] would be
                    # centred 2.5 um too deep (as in report_cte_beam.GMC before 6 Dec; --oldbins). Trapezoid over [zc - h, zc + h]
                    dz_ = np.abs(Z - zc); wt = np.where(dz_ < HALF - 1e-6, 1.0, np.where(dz_ < HALF + 1e-6, 0.5, 0.0))
                    if a.oldbins: wt = ((Z > zc - HALF) & (Z <= zc + HALF)).astype(float)
                    def nrm(x): y = wt @ x; return y / y[0]
                    g = nrm(G)
                    f4 = fitg(taus, g, 0.5, 4); r['q'].append(fitg(taus, g, 0.08, 2)[0]); r['k'].append(f4[1] / f4[0] ** 2)
                    r['re'].append(rate(taus, g, math.exp(-1))); r['rh'].append(rate(taus, g, 0.5)); r['g'].append(g)
                    if groups is not None:
                        ng = len(groups); r['eq'].append(np.std([fitg(taus, nrm(x), 0.08, 2)[0] for x in groups], ddof=1) / math.sqrt(ng))
                        ih = int(np.argmin(abs(g - 0.5))); r['sg'].append(np.std([nrm(x)[ih] for x in groups], ddof=1) / math.sqrt(ng))
                        kg = [fitg(taus, nrm(x), 0.5, 4) for x in groups]; r['ek'].append(np.std([x[1] / x[0] ** 2 for x in kg], ddof=1) / math.sqrt(ng))
                for k, v in r.items(): setattr(self, k, np.array(v))

        row = lambda name, x, fmt='.3f': f'| {name} | ' + ' | '.join(('-' if not np.isfinite(v) else f'{v:{fmt}}') for v in x) + ' |'
        head = lambda first: [f'| {first} | ' + ' | '.join(f'{z:g}' for z in ZZ) + ' |', '|---|' + '---|' * len(ZZ)]
        MC, MCs, EH = {}, {}, {}
        for pr in PROFS:
            d = np.load(MCF[pr], allow_pickle=True); Z = d['Z']; m = Z <= 900.0; taus = d['taus']
            MC[pr] = Curves(Z[m], taus, d['G'].real[m], d['Ggroups'].real[:, m]); MCs[pr] = Curves(Z[m], taus, d['G'].real[m], d['Ggroups'].real[:, m], smooth=True)
            e = np.load(f'{a.out}/shallow/ehf_{pr}.npz'); EH[pr] = Curves(e['Z'], e['taus'], e['G'])
        RUNS = {}; PAT = {}
        for N, pats in ((32, ['m_shallow_N32_dz10_k0.16_i0-174_p*of*.npz']), (48, ['m_shallow_N48_dz10_k0.08_i0-174_p*of*.npz', 'm_shallow_N48_dz10_k0.16_kf0.081_i0-174_p*of*.npz']),
                        (64, ['m_shallow_N64_dz10_k0.08_i0-174_p*of*.npz', 'm_shallow_N64_dz10_k0.16_kf0.081_i0-174_p*of*.npz'])):
            pats = [f'{a.out}/beam/{x}' for x in pats if glob.glob(f'{a.out}/beam/{x}')]
            if pats: RUNS[N] = Run(pats); PAT[N] = pats
        P64 = glob.glob(f'{a.out}/beam/m_shallow_N64_dz10_k0.04_i0-88_p*of*.npz')      # convergence run on the coarser line (s = 100 um), k to 0.04 /um
        NS = sorted(RUNS); NB = NS[-1]; RB = RUNS[NB]
        # the beam's own weight: w^2 = (w_1^2 + w_2^2) / 2 of the mode's radius at the entry (z = 0: 31.7 um) and at the last collision
        # (0 to 0.8 mm: 31.7 to 30.1 um), results_cte/SUMMARY_cte.md, fourth step: 31.5 um for these gates (30.9 to 31.7)
        WB = 31.5; WT = (60.0, 40.0, WB, 30.0, 20.0); WF = (60.0, 40.0, WB, 20.0)
        kmx = {N: RUNS[N].KK[-1] for N in NS}

        say('# Shallow gates of the blood channel: the plain EHF and the correlation transfer against the gated MC (compare_cte_shallow.py)'); say()
        say(f'Blood (GK alpha 0.49, g 0.96, mu_s 35/mm), 2 mm channel, 5 mm/s, beam radius 30 um focused at 1 mm. Gate bins of {2 * HALF:g} um (100 um bins hide the steep rise '
            'of <Omega^2> with depth). <Omega^2> from the two-term fit of g over the lags with 1 - g < 0.08, kurtosis <Omega^4> / <Omega^2>^2 from the four-term fit '
            'over 1 - g < 0.5, for the MC and the EHF alike; for the CTE the moments themselves.')
        say('- EHF: ehf_fast.EHFfast with the real phase function at the true profile, per plane on the MC\'s 5 um gate grid, summed over the bin with its own power '
            '(lateral grid nfine = 80: the default 10 leaves the small-lag curvature 2-12 % high).')
        say(f'- CTE: run_cte_beam.py --set shallow --T {T:g} --s {S:g} (900 um slab, exact for these gates), exit along z, lateral weight exp(-rho^2 / w^2) (the beam: w = 31.5 um at these depths, from the mode\'s radius 31.7 um at the surface and 30.1-31.7 um at the last collision); N = '
            + ', '.join(f'{N} (k to {kmx[N]:.3f} /um)' for N in NS) + f'. Smoothing {S:g} um rms in path length; the MC is smoothed alike for the CTE columns '
            '(the Gaussian in Z_g of 25 um rms with the tilt exp(12 / T) of the inversion).')
        say('- Rates of g: 1 / lag at which g falls to 1/e and to 1/2. For the CTE g comes from a closure on the second moment and the kurtosis, y = tau^2 <Omega^2> / 2: '
            'Pade exp(-y / (1 + kappa y)), kappa = (kurtosis - 3) / 6 (kernel_analyse.pade), or the gamma mixture (1 + c y)^(-1 / c), c = (kurtosis - 3) / 3 '
            '(Gaussian phase statistics per path, gamma-distributed variance over the paths; for a kurtosis below 3 the Pade form). CTE with closure for Poiseuille only '
            '(the fourth moment was solved for that profile); for both profiles the closures on the MC\'s own moments, which isolates the closure error.')
        for pr in PROFS:
            mc, ms, eh = MC[pr], MCs[pr], EH[pr]
            say(); say(f'## {PNAME[pr]}'); say(); say('<Omega^2> (1/s^2), and ratios to the gated MC:'); say()
            for x in head('Z_g (um)'): say(x)
            say(row('gated MC', mc.q, '.3e')); say(row('MC error (relative)', mc.eq / mc.q, '.1e')); say(row('MC smoothed alike / as it is', ms.q / mc.q))
            say(row('plain EHF / MC', eh.q / mc.q))
            for N in NS:
                for w in WT:
                    if w == WB or N == NB: say(row(f'CTE N = {N}, w = {w:g} um / MC smoothed', RUNS[N].gate(pr, w) / ms.q))
            if pr == 'pois':
                say(); say('Kurtosis:'); say()
                for x in head('Z_g (um)'): say(x)
                say(row('gated MC', mc.k, '.2f')); say(row('MC error', mc.ek, '.2f')); say(row('gated MC smoothed alike', ms.k, '.2f')); say(row('plain EHF', eh.k, '.2f'))
                for w in WT:
                    say(row(f'CTE N = {NB}, w = {w:g} um', RB.gate(pr, w, 'M4', 'G0') / RB.gate(pr, w) ** 2, '.2f'))
            say(); say('Rates of g, ratio to the gated MC:'); say()
            for x in head('Z_g (um)'): say(x)
            say(row('plain EHF, 1/e', eh.re / mc.re)); say(row('plain EHF, 1/2', eh.rh / mc.rh))
            tt = np.geomspace(1e-6, 0.05, 2000); taus = np.load(MCF[pr], allow_pickle=True)['taus']
            if pr == 'pois':
                for cn, cf in (('Pade', pade), ('gamma mixture', gmix)):
                    for w in (40.0, WB, 30.0):
                        if cf is pade and w != WB: continue
                        q2 = RB.gate(pr, w); ku = RB.gate(pr, w, 'M4', 'G0') / q2 ** 2; gc = [cf(tt, x, k) for x, k in zip(q2, ku)]
                        say(row(f'CTE N = {NB}, w = {w:g} um, {cn}, 1/e (MC smoothed)', np.array([rate(tt, g, math.exp(-1)) for g in gc]) / ms.re))
                        say(row(f'CTE N = {NB}, w = {w:g} um, {cn}, 1/2 (MC smoothed)', np.array([rate(tt, g, 0.5) for g in gc]) / ms.rh))
            for cn, cf in (('Pade', pade), ('gamma mixture', gmix)):
                gm = [cf(tt, x, k) for x, k in zip(ms.q, ms.k)]
                say(row(f'{cn} from the MC\'s own moments, 1/e (MC smoothed)', np.array([rate(tt, g, math.exp(-1)) for g in gm]) / ms.re))
                say(row(f'{cn} from the MC\'s own moments, 1/2 (MC smoothed)', np.array([rate(tt, g, 0.5) for g in gm]) / ms.rh))
            say(); say('Largest |g_model - g_MC| over the lags with g > 0.05 (the MC as it is for the EHF, smoothed alike for the CTE and the closures):'); say()
            for x in head('Z_g (um)'): say(x)
            say(row('plain EHF', [dmax(taus, x, y) for x, y in zip(eh.g, mc.g)]))
            if pr == 'pois':
                q2 = RB.gate(pr, WB); ku = RB.gate(pr, WB, 'M4', 'G0') / q2 ** 2
                for cn, cf in (('Pade', pade), ('gamma mixture', gmix)):
                    say(row(f'CTE N = {NB}, w = {WB:g} um, {cn}', [dmax(taus, cf(taus, x, k), y) for x, k, y in zip(q2, ku, ms.g)]))
            for cn, cf in (('Pade', pade), ('gamma mixture', gmix)):
                say(row(f'{cn} from the MC\'s own moments', [dmax(taus, cf(taus, x, k), y) for x, k, y in zip(ms.q, ms.k, ms.g)]))
            say(row('MC noise of g at g about 0.5 (one gate bin)', ms.sg, '.4f'))
        say(); say('## Convergence of the CTE at the shallow gates (Poiseuille, <Omega^2> per gate)'); say()
        for x in head('change'): say(x)
        for N in NS[:-1]:
            kc = min(kmx[N], kmx[NB]); say(row(f'N = {N} / {NB} - 1, w = {WB:g} um (k to {kc:.3f})', RUNS[N].gate('pois', WB, kcut=kc) / RB.gate('pois', WB, kcut=kc) - 1, '+.1e'))
        R32 = RUNS[NS[0]]
        for w in (60.0, WB, 20.0):
            full = R32.gate('pois', w)
            for kc in (0.0403, 0.0806):
                if kc < R32.KK[-1] * 0.99: say(row(f'N = {NS[0]}, w = {w:g} um: k to {kc:.3f} / to {R32.KK[-1]:.3f} - 1', R32.gate('pois', w, kcut=kc) / full - 1, '+.1e'))
        say(row(f'N = {NS[0]}, w = {WB:g} um: without the noise floor / with - 1', R32.gate('pois', WB, floor=False) / R32.gate('pois', WB) - 1, '+.1e'))
        if P64:
            RC = {N: Run(PAT[N], s=100.0) for N in NS}; RC[64] = Run([f'{a.out}/beam/m_shallow_N64_dz10_k0.04_i0-88_p*of*.npz'], s=100.0); kc = RC[64].KK[-1]
            say(); say(f'Ordinates, on the coarser Bromwich line (smoothing 100 um) and the wavenumbers to {kc:.3f} /um that the N = 64 run has (for w = {WB:g} um that range is too '
                       'short for the value itself at the gates above 0.4 mm; the difference between the N on the same wavenumbers is what is shown):'); say()
            for x in head('change'): say(x)
            for w in (60.0, WB):
                for N in NS: say(row(f'N = {N} / 64 - 1, w = {w:g} um', RC[N].gate('pois', w, kcut=kc) / RC[64].gate('pois', w, kcut=kc) - 1, '+.1e'))
            for N in NS: say(row(f'N = {N} / 64 - 1, k = 0', RC[N].gate('pois', math.inf) / RC[64].gate('pois', math.inf) - 1, '+.1e'))
        open(f'{a.out}/compare_shallow.md', 'w', encoding='utf-8').write('\n'.join(out) + '\n')

        CL = ('#666666', '#1b64be', '#f47230', '#2a9d5c', '#8a4fbf', '#c8a400')
        fig, ax = plt.subplots(2, 3, figsize=(16.5, 9.2)); tt = np.geomspace(1e-6, 0.05, 2000)
        for j, pr in enumerate(PROFS):
            A = ax[0, j]; mc, ms, eh = MC[pr], MCs[pr], EH[pr]
            A.axhline(1, color='k', lw=0.6); A.plot(ZZ, eh.q / mc.q, 's-', color=CL[2], lw=2, label='plain EHF / MC')
            for i, w in enumerate(WF):
                A.plot(ZZ, RB.gate(pr, w) / ms.q, 'o', color=CL[1], lw=2, alpha=(0.35, 0.6, 1.0, 0.6)[i], ls=('-', '-', '-', '--')[i], label=f'CTE N = {NB}, w = {w:g} um / MC smoothed alike')
            for N in NS[:-1]: A.plot(ZZ, RUNS[N].gate(pr, WB) / ms.q, ':', color=CL[4], lw=1.5, label=f'CTE N = {N}, w = {WB:g} um')
            A.set_ylim(0.6, 2.6 if pr == 'pois' else 1.6); A.set_xlabel('gate depth $Z_g$ (um)'); A.set_ylabel(r'$\langle\Omega^2\rangle$ / gated MC'); A.set_title(f'({"ab"[j]}) {PNAME[pr]}: second moment'); A.grid(alpha=0.3)
            A.legend(fontsize=8, frameon=False)
        A = ax[0, 2]; mc, ms, eh = MC['pois'], MCs['pois'], EH['pois']
        A.errorbar(ZZ, mc.k, mc.ek, fmt='k.-', lw=1.5, label='gated MC'); A.plot(ZZ, ms.k, 'k:', lw=1.2, label='gated MC smoothed alike'); A.plot(ZZ, eh.k, 's-', color=CL[2], lw=2, label='plain EHF')
        for i, w in enumerate(WF):
            A.plot(ZZ, RB.gate('pois', w, 'M4', 'G0') / RB.gate('pois', w) ** 2, 'o', color=CL[1], lw=2, alpha=(0.35, 0.6, 1.0, 0.6)[i], ls=('-', '-', '-', '--')[i], label=f'CTE N = {NB}, w = {w:g} um')
        A.set_xlabel('gate depth $Z_g$ (um)'); A.set_ylabel(r'kurtosis $\langle\Omega^4\rangle / \langle\Omega^2\rangle^2$'); A.set_title('(c) Poiseuille: kurtosis'); A.grid(alpha=0.3); A.legend(fontsize=8, frameon=False)
        A = ax[1, 0]; A.axhline(1, color='k', lw=0.6)
        for pr, ls in (('pois', '-'), ('skewexp', '--')):
            A.plot(ZZ, EH[pr].re / MC[pr].re, 's', color=CL[2], ls=ls, lw=2, label=f'plain EHF, {PNAME[pr]}')
        q2 = RB.gate('pois', WB); ku = RB.gate('pois', WB, 'M4', 'G0') / q2 ** 2
        A.plot(ZZ, np.array([rate(tt, gmix(tt, x, k), math.exp(-1)) for x, k in zip(q2, ku)]) / MCs['pois'].re, 'o-', color=CL[1], lw=2, label=f'CTE w = {WB:g} um, gamma-mixture closure, Poiseuille')
        A.plot(ZZ, np.array([rate(tt, pade(tt, x, k), math.exp(-1)) for x, k in zip(q2, ku)]) / MCs['pois'].re, 'o--', color=CL[1], lw=1.2, alpha=0.6, label=f'CTE w = {WB:g} um, Pade closure, Poiseuille')
        for pr, ls in (('pois', '-'), ('skewexp', '--')):
            A.plot(ZZ, np.array([rate(tt, gmix(tt, x, k), math.exp(-1)) for x, k in zip(MCs[pr].q, MCs[pr].k)]) / MCs[pr].re, 'x', ls=ls, color=CL[0], lw=1.2, label=f"gamma mixture from the MC's own moments, {PNAME[pr]}")
        A.set_ylim(0.7, 1.4); A.set_xlabel('gate depth $Z_g$ (um)'); A.set_ylabel('1/e rate of g / gated MC'); A.set_title('(d) decay rate of g'); A.grid(alpha=0.3); A.legend(fontsize=8, frameon=False)
        taus = np.load(MCF['pois'], allow_pickle=True)['taus']
        for j, zc in enumerate((200.0, 500.0)):
            A = ax[1, 1 + j]; i = int(np.argmin(abs(ZZ - zc)))
            A.semilogx(taus[1:], MC['pois'].g[i][1:], 'k.-', lw=1.5, label='gated MC'); A.semilogx(taus[1:], EH['pois'].g[i][1:], '-', color=CL[2], lw=2, label='plain EHF')
            A.semilogx(tt, gmix(tt, q2[i], ku[i]), '-', color=CL[1], lw=2, label=f'CTE w = {WB:g} um, gamma mixture')
            A.semilogx(tt, pade(tt, q2[i], ku[i]), '--', color=CL[1], lw=1.2, alpha=0.6, label=f'CTE w = {WB:g} um, Pade')
            A.semilogx(tt, np.exp(-0.5 * q2[i] * tt ** 2), ':', color=CL[1], lw=1.2, label='CTE, Gaussian')
            A.set_xlim(1e-5, 0.02); A.set_ylim(0, 1.02); A.set_xlabel('lag (s)'); A.set_ylabel('g'); A.set_title(f'({"ef"[j]}) Poiseuille, gate {zc:g} um'); A.grid(alpha=0.3); A.legend(fontsize=8, frameon=False)
        fig.tight_layout(); fig.savefig(f'{a.out}/compare_shallow.png', dpi=130); print('saved', flush=True)
