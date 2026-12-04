"""Does the lateral selection by the beam change the Doppler statistics? The laterally integrated correlation transfer
(cte_slab.py) for light that enters and leaves along the normal, at the path length l = 2 Z_g of a gate, against the
coherence-gated Monte Carlo and model C at the gate depth Z_g (CPU; Claude, 4 Dec 2026). Models doc section 12b.

Blood (GK alpha 0.49, g 0.96, mu_s 35/mm), channel 2 mm, 5 mm/s, backdrops matched and static. The transfer solution
has the path-length gate and the direction of the mode (plane wave in, exit along the normal: transverse wavenumber 0)
but integrates over the lateral position; the gated MC has the 30 um single-mode beam. Their ratio is what the
selection of light returning to the beam does to the second moment of the Doppler frequency.

Stages
  solve   moments on the Bromwich line with the exit directions resolved (normal; Gauss nodes of the cones with
          direction cosine above 0.995, 0.98, 0.9) -> results_cte/gate/dir_<bottom>[_<profile>]_N<N>_dz<dz>[_p<i>of<n>].npz
          (--part i/n: every n-th point, for parallel processes; continues from a .partial file;
          --profile pois | skew0.8 | skewexp | blunt3 | D1000v10: the flow profiles of the gated MC runs; D1000v10 is
          Poiseuille in a 1 mm channel with 10 mm/s)
  report  (1) the cones against the slab MC with cone tallies (cte_slab_mc.py --cones; results_cte/mc/cone_*.npz),
          (2) exit along the normal against all exit directions, (3) against the gated MC and model C per gate,
          (4) the slab MC with a Gaussian lateral weight of radius w (cte_slab_mc.py --wlat; results_cte/mc/lat_*.npz):
          from all returns (w large) towards the beam (w = 30 um), (5) the other flow profiles (solves at --Np, --dzp):
          is the factor of the lateral selection the same? -> results_cte/compare_gate.md, compare_gate.png
Usage: python compare_cte_gate.py --stage solve --bottom matched [--N 96 --dz 2.5 --part 0/2] [--profile skewexp]
       python compare_cte_gate.py --stage report [--N 96 --dz 2.5 --Np 64 --dzp 5]
"""
import os, sys, glob, math, argparse, time
sys.path.insert(0, os.getcwd())
import numpy as np
from phasefn import GK, _TH
from cte_slab import SlabCTE, legendre_moments, pgrid, to_path, K0

ap = argparse.ArgumentParser()
ap.add_argument('--stage', required=True)
ap.add_argument('--bottom', default='matched')
ap.add_argument('--profile', default='pois')
ap.add_argument('--N', type=int, default=96)
ap.add_argument('--dz', type=float, default=2.5)
ap.add_argument('--Np', type=int, default=64, help='report: ordinates of the solves of the other profiles')
ap.add_argument('--dzp', type=float, default=5.0, help='report: grid of the solves of the other profiles')
ap.add_argument('--T', type=float, default=32000.0)
ap.add_argument('--s', type=float, default=40.0)
ap.add_argument('--batch', type=int, default=6)
ap.add_argument('--part', default='0/1')
ap.add_argument('--out', default='results_cte')
ap.add_argument('--tag', default='', help='suffix of the report files (runs at other N, dz, s)')
a = ap.parse_args()
MUS, DCH, VMAX = 35e-3, 2000.0, 5000.0
vp = lambda z: -4 * VMAX * (2 * z / DCH - 1) / DCH
os.makedirs(f'{a.out}/gate', exist_ok=True)
KEYS = ('G0', 'M2x', 'M4x', 'M2i', 'M4i', 'G0d', 'M2d', 'M4d')
CONES = (0.995, 0.98, 0.9); NG = 6                                    # exit cones (direction cosine above), Gauss nodes each


def tag(b, prof='pois', N=None, dz=None):
    return f'{a.out}/gate/dir_{b}' + ('' if prof == 'pois' else f'_{prof}') + f'_N{a.N if N is None else N}_dz{(a.dz if dz is None else dz):g}'


def geom(prof):
    """Channel depth (um) and maximum velocity (um/s) of a case: D<depth in um>v<mm/s> is Poiseuille in another channel."""
    if prof[0] == 'D': d, v = prof[1:].split('v'); return float(d), 1e3 * float(v)
    return DCH, VMAX


def vprime(z, prof):
    """dv/dz (1/s) of the profiles of the gated MC runs (mc_gated.MCG.v), maximum VMAX: pois (1 - u^2), skew<s>
    (1 - u^2)(1 - s u), blunt3 1 - |u|^3, u = 2 z / D - 1; skewexp (1 - x)(1 - exp(-x / 0.1)), x = z / D;
    D<d>v<v>: Poiseuille in a channel of d um with maximum v mm/s."""
    z = np.asarray(z, float); x = z / DCH; u = 2 * x - 1
    if prof == 'pois': return vp(z)
    if prof[0] == 'D': d, v = geom(prof); return -4 * v * (2 * z / d - 1) / d
    if prof == 'blunt3': return VMAX * (2 / DCH) * (-3 * u * np.abs(u))
    if prof == 'skewexp':
        xx = np.linspace(0.0, 1.0, 20001); nrm = float(((1 - xx) * (1 - np.exp(-xx / 0.1))).max())
        return VMAX / DCH * (-(1 - np.exp(-x / 0.1)) + (1 - x) * np.exp(-x / 0.1) / 0.1) / nrm
    sk = float(prof[4:]); uu = np.linspace(-1, 1, 200001); nrm = float(((1 - uu * uu) * (1 - sk * uu)).max())
    return VMAX * (2 / DCH) * (-2 * u * (1 - sk * u) - sk * (1 - u * u)) / nrm


def cone_nodes():
    x, w = np.polynomial.legendre.leggauss(NG); mu = [np.array([1.0])]; wt = [np.array([0.0])]
    for c in CONES:
        mu.append(c + 0.5 * (1 - c) * (x + 1)); wt.append(0.5 * (1 - c) * w)
    return np.concatenate(mu), np.concatenate(wt)


if a.stage == 'solve':
    i0, npart = (int(x) for x in a.part.split('/'))
    pf = GK.matched(0.49, 0.96); pdf = pf.pdf(_TH); gl = legendre_moments(pdf, 2 * a.N + 2)
    M = SlabCTE(MUS, gl, N=a.N, D=geom(a.profile)[0], dz=a.dz, bottom=a.bottom); muo, _ = cone_nodes()
    p, win = pgrid(a.T, a.s); sel = np.arange(len(p))[i0::npart]; acc = {}; t0 = time.time(); done = 0
    f = tag(a.bottom, a.profile) + (f'_p{i0}of{npart}' if npart > 1 else '') + '.npz'; fpart = f[:-4] + '.partial'
    print(f'{a.bottom}, profile {a.profile}: N {a.N}, {M.nz} cells, delta-M fraction {M.fdm:.2e}, {len(sel)} of {len(p)} points, {len(muo)} exit directions', flush=True)
    if os.path.exists(fpart):                                         # a stopped run: continue after its last batch
        with open(fpart, 'rb') as fh:
            d = np.load(fh); ok = float(d['T']) == a.T and float(d['s']) == a.s and int(d['n']) == len(sel)
            if ok: acc = {k: [d[k]] for k in KEYS}; done = len(d['G0'])
        print(f'   continuing after {done} points' if ok else '   partial file of another grid: ignored', flush=True)
    for b0 in range(done, len(sel), a.batch):
        o = M.moments(p[sel[b0:b0 + a.batch]], vprime(M.z, a.profile), muo=muo, pdf=pdf)
        for k in KEYS: acc.setdefault(k, []).append(o[k])
        with open(fpart, 'wb') as fh:
            np.savez(fh, T=a.T, s=a.s, n=len(sel), **{k: np.concatenate(v) for k, v in acc.items()})
        if (b0 // a.batch) % 5 == 0 or b0 + a.batch >= len(sel):
            print(f'   {min(b0 + a.batch, len(sel))} / {len(sel)}  {time.time() - t0:.0f} s', flush=True)
    np.savez(f, sel=sel, T=a.T, s=a.s, muo=muo, **{k: np.concatenate(v) for k, v in acc.items()})
    if os.path.exists(fpart): os.remove(fpart)
    print('saved', f, flush=True)
    sys.exit()

# ---------------------------------------------------------------------- report
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ehf_core import rate

MCG = {('matched', 'pois'): 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz', ('static', 'pois'): 'results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz',
       ('matched', 'skew0.8'): 'results_mcG12_cases/mcC_GX_blood_skew0.8_zg6000_cap15.npz',
       ('matched', 'blunt3'): 'results_mcG12_cases/mcC_GX_blood_blunt3_zg6000_cap15.npz',
       ('matched', 'skewexp'): 'results_mcG12_cases/mcC_GX_blood_skewexp_zg6000_cap15.npz',
       ('static', 'blunt3'): 'results_mcG12_cases/mcC_GX_blood_static_blunt3_zg6000_cap15.npz',
       ('static', 'skewexp'): 'results_mcG12_cases/mcC_GX_blood_static_skewexp_zg6000_cap15.npz',
       ('matched', 'D1000v10'): 'results_mcG12_cases/mcC_GX_blood_D1000_v10_zg6000_cap15.npz'}
for _k, _f in MCG.items():                                            # runs made after this branch left master: read them from the main checkout
    if not os.path.exists(_f) and os.path.exists('../../../' + _f): MCG[_k] = '../../../' + _f
FWD = {'matched': 'results_modelC/deep_blood/modelC_blood_th20_n26.npz', 'static': 'results_modelC/case_static/modelC_blood_th20_n26.npz'}
KCM = {'matched': ['results_kernel/kc_n26_moments.npz'] + [f'results_kernel/kc_n26s{i}_moments.npz' for i in (4, 5, 6, 7)] + ['results_kernel/kc_n24L_moments.npz'],
       'static': ['results_kernel/kc_n26_static_moments.npz']}
ZTAB = (100, 200, 300, 500, 700, 1000, 1300, 1600, 1900, 2500, 3000, 4000, 5000, 5900)
BANDS = ((100, 500), (500, 1000), (1000, 2000), (2000, 4000), (4000, 6000))
p, win = pgrid(a.T, a.s); NF = 16384; muo, wmu = cone_nodes(); out = []
COL = {'matched': '#1b64be', 'static': '#f47230'}


def say(s=''):
    print(s, flush=True); out.append(s)


def load_cte(b, prof='pois', N=None, dz=None):
    """Path-length functions of one solve (all parts), or None if it is not there."""
    R = {}; n = 0
    for f in sorted(glob.glob(tag(b, prof, N, dz) + '*.npz')):
        d = np.load(f); n += len(d['sel']); assert np.allclose(d['muo'], muo) and float(d['T']) == a.T and float(d['s']) == a.s
        for k in KEYS:
            if k not in R: R[k] = np.zeros((len(p),) + d[k].shape[1:], complex)
            R[k][d['sel']] = d[k]
    if n == 0: return None
    assert n == len(p), f'{b} {prof}: {n} of {len(p)} points found'
    P = {}
    for k in KEYS:
        if R[k].ndim == 1: l, P[k] = to_path(R[k], win, a.T, NF)
        else: P[k] = np.stack([to_path(R[k][:, j], win, a.T, NF)[1] for j in range(R[k].shape[1])], 1)
    return l, P


def load_cone_mc(b, prof='pois'):
    S = None
    for f in sorted(glob.glob(f'{a.out}/mc/cone_{b}_' + ('' if prof == 'pois' else prof + '_') + 's[0-9]*.npz')):
        d = np.load(f)
        if S is None:
            S = {k: d[k].astype(float) for k in ('nphot', 'edges', 'cones', 'cnt', 's2x', 's4x', 'ccnt', 'cs2', 'cs4')}; S['nseed'] = 1
        else:
            for k in ('nphot', 'cnt', 's2x', 's4x', 'ccnt', 'cs2', 'cs4'): S[k] = S[k] + d[k]
            S['nseed'] += 1
    return S


def cone_check(l, P, S, lo0, hi0, step=400.0):
    """<Omega^2> of the CTE against a slab MC with cone tallies, path lengths lo0..hi0 in bins of step: per set of exit
    directions (all, the MC's cones) the weighted mean of CTE / MC - 1 (%), its error (%) and chi2 per bin."""
    ed = S['edges']; res = []; sets = [('all', P['G0'], P['M2x'], S['cnt'], S['s2x'], S['s4x'])]
    for ic, c in enumerate(S['cones']):
        js = 1 + NG * CONES.index(float(c)); sl = slice(js, js + NG)
        sets.append((f'cosine > {c:g}', P['G0d'][:, sl] @ wmu[sl], P['M2d'][:, sl] @ wmu[sl], S['ccnt'][ic], S['cs2'][ic], S['cs4'][ic]))
    for name, g0, m2c, cnt, s2, s4 in sets:
        r = []; e = []
        for lo in np.arange(lo0, hi0, step):
            m = (ed[:-1] >= lo) & (ed[:-1] < lo + step); n = cnt[m].sum(); sel = (l >= lo) & (l < lo + step)
            m2 = s2[m].sum() / n; m4 = s4[m].sum() / n
            r.append(m2c[sel].mean() / g0[sel].mean() / m2); e.append(math.sqrt((m4 - m2 * m2) / n) / m2)
        res.append((name,) + wstat(r, e))
    return res


def fit2(taus, g, lim=0.08):
    """<Omega^2>, <Omega^4> of g = 1 - <Omega^2> tau^2 / 2 + <Omega^4> tau^4 / 24 from the first lags, up to 1 - g = lim."""
    over = np.nonzero(1 - g >= lim)[0]; n = over[0] if len(over) else len(taus)
    t2 = taus[1:n] ** 2; c = np.linalg.lstsq(np.stack([np.ones_like(t2), -t2], 1), (1 - g[1:n]) / t2, rcond=None)[0]
    return 2 * c[0], 24 * c[1]


def wstat(r, e):
    """Weighted mean of r - 1 and its error (%), chi2 per point."""
    r, e = np.asarray(r), np.asarray(e); w = 1 / e ** 2
    return np.sum((r - 1) * w) / w.sum() * 100, 100 / math.sqrt(w.sum()), np.mean(((r - 1) / e) ** 2)


def gate_rows(l, P, mcfile):
    """Per gate bin of 100 um (centres 100..5900 um): the gated MC's <Omega^2> q, its error eq, kurtosis km, 1/e rate rm
    (error erm), and the CTE at l = 2 Z_g: exit along the normal (qn, kn, Pade rate rn) and all directions (qa, ka)."""
    d = np.load(mcfile, allow_pickle=True); Z = d['Z']; taus = d['taus']; G = d['G'].real; Gg = d['Ggroups'].real
    r = {k: [] for k in ('Z', 'q', 'eq', 'km', 'rm', 'erm', 'qn', 'kn', 'rn', 'qa', 'ka')}
    for zc in np.arange(100.0, 5950.0, 100.0):
        m = (Z > zc - 50) & (Z <= zc + 50); g = G[m].sum(0); g = g / g[0]; q2, q4 = fit2(taus, g); rm = rate(g[None], taus)[0]
        gs = [Gg[i][m].sum(0) for i in range(len(Gg))]; qs = [fit2(taus, x / x[0])[0] for x in gs]; rs = rate(np.array([x / x[0] for x in gs]), taus)
        sel = (l > 2 * (zc - 50)) & (l <= 2 * (zc + 50))
        g0 = P['G0d'][sel, 0].mean(); qn = P['M2d'][sel, 0].mean() / g0; kn = P['M4d'][sel, 0].mean() / g0 / qn ** 2
        qa = P['M2x'][sel].mean() / P['G0'][sel].mean(); ka = P['M4x'][sel].mean() / P['G0'][sel].mean() / qa ** 2
        for k, v in zip(r, (zc, q2, np.std(qs, ddof=1) / math.sqrt(len(qs)), q4 / q2 ** 2, rm, np.nanstd(rs, ddof=1) / math.sqrt(len(rs)), qn, kn,
                            math.sqrt(max(1 - (kn - 3) / 6, 0) * qn / 2), qa, ka)):
            r[k].append(v)
    return {k: np.array(v) for k, v in r.items()}


fig, ax = plt.subplots(2, 3, figsize=(16, 9))
say('# Correlation transfer for light in and out along the normal against the coherence-gated Monte Carlo')
say()
say(f'Blood (GK alpha 0.49, g 0.96), mu_s 35/mm, Poiseuille 2 mm, 5 mm/s. CTE: N = {a.N} ordinates per hemisphere, grid {a.dz:g} um, '
    f'{len(p)} points on the Bromwich line (T = {a.T / 1e3:g} mm, smoothing {a.s:g} um rms in path length); exit directions resolved at the last '
    f'collision with the exact phase function for backward scattering (cte_slab.rows_dir). Path length l and gate depth: Z_g = l / 2 '
    f'(geometric path length, as mc_gated.py).')
CT = {}
# ---------------------------------------------------------------------- 1. cones against the slab MC
say(); say('## 1. Exit cones about the normal against the slab MC'); say()
say('Photons leaving with direction cosine above the value given; CTE: Gauss nodes between the cone edge and the normal. Path lengths '
    '0.8-12 mm in 28 bins of 400 um; weighted mean of CTE / MC - 1 with the MC error (chi2 per bin).')
say(); say('| backdrop | exit directions | photons, 0.8-12 mm | G0 | <Omega^2> | kurtosis: mean of CTE - MC |'); say('|---|---|---|---|---|---|')
for b in ('matched', 'static'):
    l, P = load_cte(b); CT[b] = (l, P); S = load_cone_mc(b); nph = float(S['nphot']); ed = S['edges']
    sets = [('all', P['G0'], P['M2x'], P['M4x'], S['cnt'], S['s2x'], S['s4x'])]
    for ic, c in enumerate(S['cones']):
        js = 1 + NG * CONES.index(float(c)); sl = slice(js, js + NG)
        sets.append((f'cosine > {c:g}', P['G0d'][:, sl] @ wmu[sl], P['M2d'][:, sl] @ wmu[sl], P['M4d'][:, sl] @ wmu[sl], S['ccnt'][ic], S['cs2'][ic], S['cs4'][ic]))
    for name, g0, m2c, m4c, cnt, s2, s4 in sets:
        rr = {k: [] for k in ('l', 'g', 'eg', 'r', 'e', 'dk')}
        for lo in np.arange(800.0, 12000.0, 400.0):
            m = (ed[:-1] >= lo) & (ed[:-1] < lo + 400); n = cnt[m].sum(); sel = (l >= lo) & (l < lo + 400)
            m2 = s2[m].sum() / n; m4 = s4[m].sum() / n; c2 = m2c[sel].mean() / g0[sel].mean(); c4 = m4c[sel].mean() / g0[sel].mean()
            for k, v in zip(rr, (lo + 200, g0[sel].mean() / (n / nph / 400.0), 1 / math.sqrt(n), c2 / m2, math.sqrt((m4 - m2 * m2) / n) / m2, c4 / c2 ** 2 - m4 / m2 ** 2)):
                rr[k].append(v)
        sg = wstat(rr['g'], rr['eg']); s2_ = wstat(rr['r'], rr['e']); ntot = cnt[(ed[:-1] >= 800) & (ed[:-1] < 12000)].sum()
        say(f'| {b} ({nph / 1e6:g} million photons) | {name} | {int(ntot)} | {sg[0]:+.2f} +- {sg[1]:.2f} % ({sg[2]:.2f}) | {s2_[0]:+.2f} +- {s2_[1]:.2f} % ({s2_[2]:.2f}) | {np.mean(rr["dk"]):+.3f} |')
        if name in ('cosine > 0.9', 'cosine > 0.98'):
            mk = 'o' if name == 'cosine > 0.9' else 's'; off = (-0.06 if b == 'matched' else 0.02) + (0.04 if mk == 's' else 0.0)
            ax[0, 0].errorbar(np.array(rr['l']) / 1e3 + off, rr['r'], rr['e'], fmt=mk, color=COL[b], ms=3.5, lw=0.8,
                              mfc=COL[b] if mk == 'o' else 'white', label=f'{b}, direction {name}')

# ---------------------------------------------------------------------- 2. the normal against all exit directions
LS = (0.5, 1, 2, 3, 4, 6, 8, 10, 12)
say(); say('## 2. Exit along the normal against all exit directions (CTE, exit leg without phase)'); say()
say('| backdrop | path (mm) | ' + ' | '.join(f'{x:g}' for x in LS) + ' |'); say('|---|---|' + '---|' * len(LS))
for b in ('matched', 'static'):
    l, P = CT[b]; qn = P['M2d'][:, 0] / P['G0d'][:, 0]; qa = P['M2x'] / P['G0']
    kn = P['M4d'][:, 0] * P['G0d'][:, 0] / P['M2d'][:, 0] ** 2; ka = P['M4x'] * P['G0'] / P['M2x'] ** 2
    idx = [int(np.argmin(abs(l - x * 1e3))) for x in LS]
    say(f'| {b} | <Omega^2> normal / all | ' + ' | '.join(f'{qn[i] / qa[i]:.3f}' for i in idx) + ' |')
    say('| | kurtosis normal | ' + ' | '.join(f'{kn[i]:.3f}' for i in idx) + ' |')
    say('| | kurtosis all | ' + ' | '.join(f'{ka[i]:.3f}' for i in idx) + ' |')
    m = (l > 300) & (l < 12000)
    ax[0, 1].plot(l[m] / 1e3, (qn / qa)[m], '-', color=COL[b], lw=1.5, label=f'{b}: normal / all directions')
    js = 1 + NG * CONES.index(0.9); sl = slice(js, js + NG)
    ax[0, 1].plot(l[m] / 1e3, ((P['M2d'][:, sl] @ wmu[sl]) / (P['G0d'][:, sl] @ wmu[sl]) / qa)[m], '--', color=COL[b], lw=1.0, label=f'{b}: cosine > 0.9 / all')

# ---------------------------------------------------------------------- 3. against the gated MC and model C
say(); say('## 3. Against the coherence-gated MC (30 um single-mode beam) at the gate depth Z_g = l / 2'); say()
say('Gated MC: <Omega^2> and the kurtosis from the first lags of g(tau) (1 - g < 0.08, fit of 1 - <Omega^2> tau^2 / 2 + <Omega^4> tau^4 / 24), '
    '1/e rate from the curve, errors from the 8 groups of the run; gates within 50 um of Z_g. CTE: light in and out along the normal '
    '(laterally integrated), and all exit directions, mean over the same range of l / 2; rate from <Omega^2> and the kurtosis with the '
    'Pade shape. Model C (theta_c = 20 deg): share of the gate\'s signal with two or more wide events, and the exact second moment '
    'of that part from the frozen-path libraries (kernel_closure moments, Poiseuille; matched: 5 libraries of 2^22 chains and one of 2^24 pooled).')
RES = {}
for b in ('matched', 'static'):
    l, P = CT[b]; r = gate_rows(l, P, MCG[b, 'pois']); RES[b] = r
    fw = np.load(FWD[b]); wf = 1 - fw['G1'][:, 0] / fw['G'][:, 0]
    S0 = SQ = 0.0
    for f in KCM[b]:
        kc = np.load(f); S0 = S0 + kc['S0'].sum(0); SQ = SQ + kc['SQ_true'].sum(0)
    Zk = float(kc['edges0']) + float(kc['dZ']) * (np.arange(int(kc['nb'])) + 0.5)
    say(); say(f'### {b} backdrop'); say()
    say('| Z_g (um) | gated MC <Omega^2> (1e6 rad2/s2) | CTE normal / MC | CTE all directions / MC | kurtosis MC | CTE normal | rate MC (1/s) | '
        'CTE normal (Pade) / MC | model C: share with >= 2 wide events | its <Omega^2> / MC |')
    say('|---|---|---|---|---|---|---|---|---|---|')
    for zc in ZTAB:
        i = int(np.argmin(abs(r['Z'] - zc))); mc = ' | |'
        if zc <= 3000:
            j = int(np.argmin(abs(Zk - zc))); js = slice(j - 1, j + 2); w3 = np.array([0.5, 1.0, 0.5])[:len(S0[js])]
            mc = f' {wf[int(np.argmin(abs(fw["Zg"] - zc)))]:.3f} | {(SQ[js] * w3).sum() / (S0[js] * w3).sum() / r["q"][i]:.2f} |'
        say(f'| {zc} | {r["q"][i] / 1e6:.2f} +- {r["eq"][i] / 1e6:.2f} | {r["qn"][i] / r["q"][i]:.3f} | {r["qa"][i] / r["q"][i]:.3f} | {r["km"][i]:.2f} | {r["kn"][i]:.2f} | '
            f'{r["rm"][i]:.0f} +- {r["erm"][i]:.0f} | {r["rn"][i] / r["rm"][i]:.3f} |' + mc)
    say(); say('| Z_g band (mm) | ' + ' | '.join(f'{lo / 1e3:g}-{hi / 1e3:g}' for lo, hi in BANDS) + ' |'); say('|---|' + '---|' * len(BANDS))
    bm = [(r['Z'] >= lo) & (r['Z'] < hi) for lo, hi in BANDS]
    for nm, x in (('<Omega^2>, CTE normal / MC: mean', r['qn'] / r['q']), ('<Omega^2>, CTE all directions / MC: mean', r['qa'] / r['q']),
                  ('1/e rate, CTE normal (Pade) / MC: mean', r['rn'] / r['rm']), ('kurtosis, CTE normal - MC: mean', r['kn'] - r['km'])):
        say(f'| {nm} | ' + ' | '.join(f'{np.mean(x[m]):.3f}' for m in bm) + ' |')
    x = r['qn'] / r['q']
    say('| <Omega^2>, CTE normal / MC: range | ' + ' | '.join(f'{x[m].min():.3f}-{x[m].max():.3f}' for m in bm) + ' |')
    zz = r['Z'] / 1e3
    ax[0, 2].semilogy(zz, np.sqrt(r['q'] / 2), 'o', color=COL[b], ms=3, label=f'{b}: gated MC')
    ax[0, 2].semilogy(zz, np.sqrt(r['qn'] / 2), '-', color=COL[b], lw=1.5, label=f'{b}: CTE, in and out along the normal')
    ax[0, 2].semilogy(zz, np.sqrt(r['qa'] / 2), ':', color=COL[b], lw=1.2, label=f'{b}: CTE, all exit directions')
    ax[1, 0].errorbar(zz, r['qn'] / r['q'], r['eq'] / r['q'] * r['qn'] / r['q'], fmt='o-', color=COL[b], ms=3, lw=1.0, label=f'{b}: CTE normal / gated MC')
    ax[1, 0].plot(zz, r['qa'] / r['q'], ':', color=COL[b], lw=1.2, label=f'{b}: CTE all directions / gated MC')

# ---------------------------------------------------------------------- 4. lateral weight in the slab MC
ZL = (300, 500, 700, 1000, 1500, 2000, 3000); ZP = (500, 1000, 1500, 2000); CL = ('#1b64be', '#f47230', '#2a9d5c', '#8a4fbf')
for b in ('matched', 'static'):
    fl = sorted(glob.glob(f'{a.out}/mc/lat_{b}_s*.npz'))
    if not fl: continue
    keys = ('nphot', 'cnt', 's2x', 'ccnt', 'cs2', 'lw', 'l2', 'l4', 'lww', 'lw2', 'lw4'); S = None
    for f in fl:
        d = np.load(f)
        if S is None: S = {k: d[k].astype(float) for k in keys + ('edges', 'cones', 'wlat')}
        else:
            for k in keys: S[k] = S[k] + d[k]
    ed = S['edges']; wl = S['wlat']; r = RES[b]; i9 = int(np.argmin(abs(S['cones'] - 0.9)))
    say(); say(f'## 4. Slab MC with a lateral weight: from all returns to the beam ({b} backdrop, {S["nphot"] / 1e6:g} million photons)'); say()
    say('Each detected photon weighted by exp(-rho^2 / w^2), rho the lateral distance of its last collision from the point of entry: the overlap '
        'of an illuminating and a detecting Gaussian mode of radius w along the normal. <Omega^2> of the weighted photons relative to all '
        'photons of the same exit cone (w infinite), paths within 200 um of 2 Z_g; error from the weighted fourth moment; in brackets the '
        'effective number of photons. Last column: what the beam of the gated MC does, gated MC / CTE normal of section 3.')
    for ic, nm in ((1, 'exit cone with direction cosine above 0.9'), (0, 'all exit directions')):
        say(); say(f'{nm}:'); say()
        say('| Z_g (um) | ' + ' | '.join(f'w = {w:g} um' for w in wl[::-1]) + ' | gated MC (w = 30 um) / CTE normal |'); say('|---|' + '---|' * (len(wl) + 1))
        for zc in ZL:
            m = (ed[:-1] >= 2 * zc - 200) & (ed[:-1] < 2 * zc + 200)
            m0 = (S['cs2'][i9][m].sum() / S['ccnt'][i9][m].sum()) if ic else (S['s2x'][m].sum() / S['cnt'][m].sum())
            row = []; xs = []; ys = []; es = []
            for iw in range(len(wl) - 1, -1, -1):
                sw = S['lw'][iw, ic][m].sum(); mw = S['l2'][iw, ic][m].sum() / sw
                var = (S['lw4'][iw, ic][m].sum() - 2 * mw * S['lw2'][iw, ic][m].sum() + mw ** 2 * S['lww'][iw, ic][m].sum()) / sw ** 2
                row.append(f'{mw / m0:.3f} +- {math.sqrt(max(var, 0)) / m0:.3f} ({sw ** 2 / S["lww"][iw, ic][m].sum():.0f})')
                xs.append(wl[iw]); ys.append(mw / m0); es.append(math.sqrt(max(var, 0)) / m0)
            sel = abs(r['Z'] - zc) <= 100; tgt = np.mean(r['q'][sel]) / np.mean(r['qn'][sel])
            say(f'| {zc} | ' + ' | '.join(row) + f' | {tgt:.3f} |')
            if b == 'matched' and zc in ZP and (ic == 0 or zc == 500):   # figure: all exit directions; the cone too at 0.5 mm
                c = CL[ZP.index(zc)]
                kp = np.array(es) < 0.12                              # leave out the points with too few photons
                ax[1, 2].errorbar((np.array(xs) * (1 + 0.03 * (ZP.index(zc) - 1.5)))[kp], np.array(ys)[kp], np.array(es)[kp], fmt='o-' if ic == 0 else 's--',
                                  color=c, ms=3.5, lw=1.0, mfc=c if ic == 0 else 'white',
                                  label=f'$Z_g$ = {zc / 1e3:g} mm' + (', all exit directions' if ic == 0 else ', exit cosine > 0.9'))
                if ic == 0: ax[1, 2].plot([25.0], [tgt], '*', color=c, ms=12, mec='#191919', mew=0.6, zorder=5)

# ---------------------------------------------------------------------- 5. other flow profiles
PROFS = [k for k in MCG if k[1] != 'pois' and os.path.exists(MCG[k]) and glob.glob(tag(k[0], k[1], a.Np, a.dzp) + '*.npz')]
if PROFS:
    from invert_global import vprof
    from kernel_closure import xprofile
    zt = np.linspace(1.0, DCH - 1.0, 4001); hh = 1e-3
    for prof, fn in (('skew0.8', lambda z: vprof(z, DCH, VMAX, 0.8)), ('skewexp', xprofile('skewexp', VMAX)), ('blunt3', xprofile('blunt3', VMAX)),
                     ('D1000v10', lambda z: vprof(z, 1000.0, 1e4, 0.0))):
        if prof[0] == 'D': zt = np.linspace(1.0, 999.0, 4001)
        num = (fn(zt + hh) - fn(zt - hh)) / (2 * hh)
        assert abs(vprime(zt, prof) - num).max() < 2e-5 * abs(num).max(), f'{prof}: dv/dz does not match the profile of the gated MC'
    say(); say('## 5. Other flow profiles: is the factor of the lateral selection the same?'); say()
    say(f'F(Z_g) = <Omega^2> of the gated MC / <Omega^2> of the CTE for light in and out along the normal, each with the same flow profile '
        f'(maximum 5 mm/s in the 2 mm channel; skew0.8: (1 - u^2)(1 - 0.8 u); blunt3: 1 - |u|^3; skewexp: (1 - x)(1 - exp(-x / 0.1)), steep at the '
        f'near wall; D1000v10: Poiseuille in a 1 mm channel with 10 mm/s, four times the shear rate). '
        f'CTE of this section: N = {a.Np}, grid {a.dzp:g} um, for Poiseuille too. If F does not depend on the profile, the laterally integrated '
        f'moments times one calibrated F(Z_g) describe the gated light. Mean per band of Z_g.')
    ref = {}
    for b in ('matched', 'static'):
        c = load_cte(b, 'pois', a.Np, a.dzp)
        if c is None: continue
        ref[b] = gate_rows(c[0], c[1], MCG[b, 'pois']); r0 = RES[b]; bm = [(r0['Z'] >= lo) & (r0['Z'] < hi) for lo, hi in BANDS]
        say(); say(f'Poiseuille, {b}: <Omega^2> of the CTE normal at N = {a.Np}, grid {a.dzp:g} um relative to N = {a.N}, grid {a.dz:g} um, mean per band of Z_g: '
                   + ', '.join(f'{np.mean((ref[b]["qn"] / r0["qn"])[m]) - 1:+.1e}' for m in bm) + f'; largest deviation over the gates from 0.3 mm: '
                   f'{abs(ref[b]["qn"] / r0["qn"] - 1)[r0["Z"] >= 300].max():.1e}.')
    say(); say('| backdrop | profile | quantity | ' + ' | '.join(f'{lo / 1e3:g}-{hi / 1e3:g} mm' for lo, hi in BANDS) + ' |'); say('|---|---|---|' + '---|' * len(BANDS))
    LSY = {'skew0.8': '-', 'blunt3': '--', 'skewexp': ':', 'D1000v10': '-.'}
    for b, prof in sorted(PROFS):
        if b not in ref: continue
        c = load_cte(b, prof, a.Np, a.dzp); r = gate_rows(c[0], c[1], MCG[b, prof]); r0 = ref[b]
        bm = [(r['Z'] >= lo) & (r['Z'] < hi) for lo, hi in BANDS]; F = r['q'] / r['qn']; F0 = r0['q'] / r0['qn']
        eF = np.sqrt((r['eq'] / r['q']) ** 2 + (r0['eq'] / r0['q']) ** 2)
        say(f'| {b} | {prof} | <Omega^2> of the gated MC / Poiseuille | ' + ' | '.join(f'{np.mean((r["q"] / r0["q"])[m]):.3f}' for m in bm) + ' |')
        say('| | | F | ' + ' | '.join(f'{np.mean(F[m]):.3f}' for m in bm) + ' |')
        say('| | | F / F of Poiseuille | ' + ' | '.join(f'{np.mean((F / F0)[m]):.3f} +- {math.sqrt(np.sum(eF[m] ** 2)) / m.sum():.3f}' for m in bm) + ' |')
        say('| | | F / F of Poiseuille: range over the gates | ' + ' | '.join(f'{(F / F0)[m].min():.3f}-{(F / F0)[m].max():.3f}' for m in bm) + ' |')
        ax[1, 1].plot(r['Z'] / 1e3, F / F0, LSY[prof], color=COL[b], lw=1.4, label=f'{b}: {prof}')
    for prof in ('skewexp', 'blunt3', 'skew0.8'):                     # is the solver right away from the parabola?
        S = load_cone_mc('matched', prof); c = load_cte('matched', prof, a.Np, a.dzp)
        if S is None or c is None: continue
        say(); say(f'Check of the CTE with the {prof} profile against the slab MC with the same profile (cte_slab_mc.py --profile, matched, '
                   f'{float(S["nphot"]) / 1e6:g} million photons): <Omega^2>, weighted mean of CTE / MC - 1 (chi2 per bin of 400 um). '
                   + ' '.join(f'Paths {lo / 1e3:g}-{hi / 1e3:g} mm: ' + ', '.join(f'{x[0]} {x[1]:+.2f} +- {x[2]:.2f} % ({x[3]:.2f})' for x in cone_check(c[0], c[1], S, lo, hi)[:3]) + '.'
                              for lo, hi in ((800.0, 2000.0), (2000.0, 4000.0), (4000.0, 12000.0))))
    for b in ref:
        say(); say(f'F of Poiseuille, {b}, at Z_g = ' + ', '.join(f'{z} um' for z in ZTAB) + ': '
                   + ', '.join(f'{(ref[b]["q"] / ref[b]["qn"])[int(np.argmin(abs(ref[b]["Z"] - z)))]:.3f}' for z in ZTAB) + '.')

ax[0, 0].axhline(1, color='#666666', lw=0.8); ax[0, 0].axhspan(0.99, 1.01, color='#e7f1fb', zorder=0); ax[0, 0].set_ylim(0.9, 1.1)
ax[0, 0].set_xlabel('path length (mm)'); ax[0, 0].set_ylabel(r'$\langle\Omega^2\rangle$ of the exit cone, CTE / slab MC')
ax[0, 0].set_title(r'(a) check: exit cones against the slab MC (band: $\pm$1 %)', loc='left', fontsize=10); ax[0, 0].legend(fontsize=7.5, frameon=False, ncol=2)
ax[0, 1].axhline(1, color='#666666', lw=0.8); ax[0, 1].set_xlabel('path length (mm)'); ax[0, 1].set_ylabel(r'$\langle\Omega^2\rangle$ relative to all exit directions')
ax[0, 1].set_title('(b) CTE: exit along the normal against all directions', loc='left', fontsize=10); ax[0, 1].legend(fontsize=7.5, frameon=False)
ax[0, 2].set_xlabel(r'gate depth $Z_g$ = path length / 2 (mm)'); ax[0, 2].set_ylabel(r'$\sqrt{\langle\Omega^2\rangle / 2}$  (1/s)')
ax[0, 2].set_title('(c) Doppler width per gate: gated MC and CTE', loc='left', fontsize=10); ax[0, 2].legend(fontsize=7.5, frameon=False)
ax[1, 0].axhline(1, color='#666666', lw=0.8); ax[1, 0].set_xlabel(r'gate depth $Z_g$ (mm)'); ax[1, 0].set_yscale('log')
ax[1, 0].set_yticks([0.5, 0.7, 1, 1.5, 2, 3, 5, 10]); ax[1, 0].set_yticklabels(['0.5', '0.7', '1', '1.5', '2', '3', '5', '10']); ax[1, 0].minorticks_off()
ax[1, 0].set_ylim(0.5, 12)
ax[1, 0].set_ylabel(r'$\langle\Omega^2\rangle$, CTE / gated MC'); ax[1, 0].legend(fontsize=7.5, frameon=False)
ax[1, 1].axhline(1, color='#666666', lw=0.8); ax[1, 1].axhspan(0.98, 1.02, color='#e7f1fb', zorder=0); ax[1, 1].set_xlabel(r'gate depth $Z_g$ (mm)')
ax[1, 1].set_ylabel('gated MC / CTE normal, relative to Poiseuille 2 mm'); ax[1, 1].set_ylim(0.55, 1.25)
if PROFS: ax[1, 1].legend(fontsize=7.5, frameon=False, ncol=2, loc='lower right')
ax[1, 1].set_title(r'(e) other flow profiles: is the factor the same? (band: $\pm$2 %)', loc='left', fontsize=10)
ax[1, 0].set_title('(d) effect of the lateral selection on the phase variance', loc='left', fontsize=10)
ax[1, 2].plot([], [], '*', color='#bbbbbb', ms=12, mec='#191919', mew=0.6, label='gated MC (30 um beam) / CTE normal, same colours')
ax[1, 2].axhline(1, color='#666666', lw=0.8); ax[1, 2].set_xscale('log'); ax[1, 2].set_xlabel(r'radius w of the lateral weight ($\mu$m)')
ax[1, 2].set_xticks([30, 60, 120, 240, 480, 960]); ax[1, 2].set_xticklabels(['30', '60', '120', '240', '480', '960']); ax[1, 2].minorticks_off()
ax[1, 2].set_ylabel(r'$\langle\Omega^2\rangle$ with the lateral weight / without'); ax[1, 2].legend(fontsize=7.5, frameon=False, loc='upper right')
ax[1, 2].set_ylim(0.95, 1.85); ax[1, 2].set_xlim(21, 1150)
ax[1, 2].set_title('(f) slab MC with a lateral weight of radius w', loc='left', fontsize=10)
fig.tight_layout(); fig.savefig(f'{a.out}/compare_gate{a.tag}.png', dpi=140)
open(f'{a.out}/compare_gate{a.tag}.md', 'w', encoding='utf-8').write('\n'.join(out) + '\n')
print('wrote', f'{a.out}/compare_gate{a.tag}.md', f'{a.out}/compare_gate{a.tag}.png')
