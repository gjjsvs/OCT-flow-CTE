"""Power G(Z_g, 0) below the channel: model C against the gated MC for the three backdrops (Claude, 4 Dec 2026).
Asked by Gijs: before fitting the depth shape of G(Z_g, 0) for mu_2, check how well model C matches the MC power there.

Data: the gated MC runs of kernel_param_mu.DATA (matched bottom, static bottom of 17.5/mm, static bottom of 35/mm);
G(Z_g, 0) and its noise from the 8 independent photon groups of each run (band means per group, so neighbouring gates'
correlation is included). The MC runs share one normalisation; at gates shallower than 2 mm the power cannot depend on
the backdrop, which checks it.
Model, two forms:
  direct  model-C forward runs at the true backdrop (2^26 chains, theta_c 20): matched results_modelC/deep6_blood
          (seeds 2 and 3, gates to 6 mm), static results_modelC/case_static (seed 2, gates to 3 mm);
  kernel  the kernel model of the mu_2 fits (kernel_param_mu.MuModel with the eleven pooled libraries, as --pool
          --pool-static): n = 1 EHF with mu per layer + Delta scaled + W0 = W0ref * pooled library ratio; at tau = 0 none
          of it depends on the profile.
Chain noise of the wide power per band: the six static libraries (seed 2 with d, seeds 8-12; 2^22 chains each), each
library's S0 per chain, and the spread of the ratio S0(mu_2) / S0(35) between them.
Power-shape fit: chi2(mu_2) of s P_kernel(Z_g; mu_2) against the MC power with the scale s free (analytic), MC noise only,
over gate windows ending at 3 mm.
Usage: python results_kernel/mus/power_match.py  -> results_kernel/mus/power_match.md
"""
import os, sys, time
sys.path.insert(0, os.getcwd())
import math
import numpy as np
import invert_model_c as IMC
from invert_model_c import smooth_matrix
import kernel_analyse as KA, kernel_closure as KC, kernel_param_mu as KPM, kernel_mus as KMU
from concurrent.futures import ThreadPoolExecutor
from ehf_core import NIDX, LAM0
from model_b import p_per_sr
from run_model_c import _medium

IMC.POOL = ThreadPoolExecutor(4)
OUT = 'results_kernel/mus/power_match.md'
DS = ('matched', 'musb17.5', 'static')
B3 = [(300, 1000), (1000, 1500), (1500, 2000), (2000, 2250), (2250, 2500), (2500, 2750), (2750, 3000)]
B6 = B3[:3] + [(2000, 2500), (2500, 3000), (3000, 4000), (4000, 5000), (5000, 6000)]
L = []
w = L.append
t0 = time.time()


def lab(B):
    return ' | '.join(f'{lo / 1000:.2f}-{hi / 1000:.2f}' for lo, hi in B)


def bmean(x, Z, B):
    return np.array([np.mean(x[..., (Z > lo) & (Z <= hi)], axis=-1) for lo, hi in B]).T


def mc(f, Z):
    o = np.load(f)
    ix = np.array([int(np.argmin(np.abs(o['Z'] - z))) for z in Z]); assert np.allclose(o['Z'][ix], Z)
    P, Pg = np.real(o['G'][ix, 0]), np.real(o['Ggroups'][:, ix, 0])
    return P, Pg


def bstat(P, Pg, Z, B):
    """band mean and its relative standard error from the 8 photon groups"""
    m = bmean(P, Z, B); mg = bmean(Pg, Z, B)
    return m, mg.std(axis=0, ddof=1) / np.sqrt(len(Pg)) / np.abs(m)


def row(name, x, e=None, f='{:.3f}'):
    cells = [f.format(v) + ('' if e is None else f' ({ei:.3f})') for v, ei in zip(x, e if e is not None else x)]
    return f'| {name} | ' + ' | '.join(cells) + ' |'


# ---------------------------------------------------------------- MC
Z6 = np.arange(50.0, 6000.0 + 1e-6, 50.0); Z3 = Z6[Z6 <= 3000.0]
MC6 = {d: mc(KPM.DATA[d], Z6) for d in DS}
o = np.load(KPM.DATA['matched'])
pdf, med = _medium('blood', 0.49, 2000.0); sgate = float(o['fwhm_gate']) / (2 * math.sqrt(2 * math.log(2)))
SCALE = med.mus * 1e-3 * p_per_sr(pdf)[-1] * (LAM0 / NIDX) ** 2 * sgate * math.sqrt(2 * math.pi)   # EHF units -> MC
w('# Power G(Z_g, 0) below the channel: model C against the gated MC (Claude, 4 Dec 2026)\n')
w('Produced by `results_kernel/mus/power_match.py` (see its docstring). Power = Re G(Z_g, 0). The MC\'s G is a '
  'heterodyne efficiency (dimensionless: power returned into the detection mode per unit source power, integrated over '
  'the coherence gate). Model C and the EHF give G in EHF units, the MC quantity divided by the single-scattering '
  f'factor mu_s p(pi) (lambda/n)^2 sigma_gate sqrt(2 pi) = {SCALE:.4e} (blood, sigma_gate {sgate:.3f} um); model powers '
  'below are multiplied by it (as compare_legdiff.py, plot_thc_scan.py), no fitted factor. Bands: Z_g in mm, lower '
  'edge excluded; in brackets the relative standard error from the MC\'s 8 photon groups.\n')
w(f'Check: MC G = mean of its groups to {np.max(np.abs(o["Ggroups"].mean(0) - o["G"])) / np.max(np.abs(o["G"])):.1e} '
  '(relative to the peak).\n')
w('## 1. MC power: backdrops against the matched run\n')
w('| ratio | ' + lab(B6) + ' |'); w('|---' * (len(B6) + 1) + '|')
mM, eM = bstat(*MC6['matched'], Z6, B6)
RMC = {}
for d in ('musb17.5', 'static'):
    m, e = bstat(*MC6[d], Z6, B6); RMC[d] = m / mM
    w(row(f'{d} / matched', m / mM, np.sqrt(e ** 2 + eM ** 2)))
w('\nAbove 2 mm the ratios must be 1 (paths with Z_g < 2 mm cannot reach the backdrop): this checks the normalisation '
  'and the error bars.\n')

# ---------------------------------------------------------------- direct model-C runs
w('## 2. Direct model-C runs (theta_c 20 deg, 2^26 chains) against the MC at the true backdrop\n')
w('| run / MC data | ' + lab(B6) + ' |'); w('|---' * (len(B6) + 1) + '|')
RUN = {'matched s2': ('results_modelC/deep6_blood/modelC_blood_th20_n26.npz', 'matched'),
       'matched s3': ('results_modelC/deep6_blood/modelC_blood_th20_n26s3.npz', 'matched'),
       'static s2': ('results_modelC/case_static/modelC_blood_th20_n26.npz', 'static'),
       'matched, leg diffusion + end delay (2^25)': ('results_modelC/deep6_blood/modelC_blood_th20_n25lde.npz', 'matched'),
       'matched, leg diffusion only (2^25)': ('results_modelC/deep6_blood/modelC_blood_th20_n25ld.npz', 'matched')}
DIR, NRM = {}, {}
for nm, (f, d) in RUN.items():
    T = np.load(f); Zg = T['Zg']; Bx = B6 if Zg.max() > 3500 else B6[:5]
    ix = np.array([int(np.argmin(np.abs(Z6 - z))) for z in Zg]); assert np.allclose(Z6[ix], Zg)
    P, Pg = MC6[d][0][ix], MC6[d][1][:, ix]
    m, e = bstat(P, Pg, Zg, Bx); c = bmean(T['G'][:, 0], Zg, Bx) * SCALE
    DIR[nm] = (Zg, T['G'][:, 0], T['G1'][:, 0])
    cells = [f'{x:.3f} ({y:.3f})' for x, y in zip(c / m, e)] + [''] * (len(B6) - len(Bx))
    w(f'| {nm} / {d} | ' + ' | '.join(cells) + ' |')
    NRM[nm] = (c / m) / (c / m)[2]
w('\nThe same, normalised to the 1.5-2 mm band (the depth shape a fit with a free scale sees):\n')
w('| run / MC data | ' + lab(B6) + ' |'); w('|---' * (len(B6) + 1) + '|')
for nm, x in NRM.items():
    w(f'| {nm} | ' + ' | '.join([f'{v:.3f}' for v in x] + [''] * (len(B6) - len(x))) + ' |')
w('\nn = 1 share of the model-C power, G1(0) / G(0):\n')
w('| run | ' + lab(B6) + ' |'); w('|---' * (len(B6) + 1) + '|')
for nm, (Zg, G, G1) in DIR.items():
    Bx = B6 if Zg.max() > 3500 else B6[:5]
    x = bmean(G1, Zg, Bx) / bmean(G, Zg, Bx)
    w(f'| {nm} | ' + ' | '.join([f'{v:.3f}' for v in x] + [''] * (len(B6) - len(Bx))) + ' |')
Zs, Gs, _ = DIR['static s2']; Zm, Gm, _ = DIR['matched s2']; Zm3, Gm3, _ = DIR['matched s3']
ixs = np.array([int(np.argmin(np.abs(Zm - z))) for z in Zs])
w('\nDirect model-C response, static run / matched run (independent chains below 2 mm), against the MC\'s:\n')
w('| ratio | ' + lab(B6[:5]) + ' |'); w('|---' * 6 + '|')
w(row('model C static s2 / matched s2', bmean(Gs, Zs, B6[:5]) / bmean(Gm[ixs], Zs, B6[:5])))
w(row('model C static s2 / matched s3', bmean(Gs, Zs, B6[:5]) / bmean(Gm3[ixs], Zs, B6[:5])))
w(row('MC static / matched', RMC['static'][:5]))

# ---------------------------------------------------------------- library chain noise of the wide power
w('\n## 3. Chain noise of the wide power: six static libraries (2^22 chains each)\n')
LIBS = ['results_kernel/kc_n26_static'] + KPM.SPOOL_GRID
NM = ['seed 2'] + [f'seed {s}' for s in KPM.SPOOL_SEEDS]
M2 = [0.0, 8.75, 17.5, 26.25, 35.0]
S = {}
for p in LIBS:
    for m2 in M2:
        M = dict(np.load(f'{p}_{KMU.mu_tag(35.0, m2)}_moments.npz', allow_pickle=True))
        nb = int(M['nb']); Zc = float(M['edges0']) + float(M['dZ']) * (np.arange(nb) + 0.5)
        S[(p, m2)] = (Zc, M['S0'].sum(axis=0) / (int(M['nchain']) * float(M['dZ'])))      # G = Sum W / (dZ N)
Zc = S[(LIBS[0], 35.0)][0]
Bl = B3[2:]
W35 = np.array([bmean(S[(p, 35.0)][1], Zc, Bl) for p in LIBS])            # (6, nband)
T = np.load(KA.CASES['static']['CTRUE']); W0run = np.real(T['G'][:, 0] - T['G1'][:, 0])
ixr = np.array([int(np.argmin(np.abs(Zc - z))) for z in T['Zg']])
w('Wide power per chain at (35, 35)/mm, each library / the 2^26-chain seed-2 run (same normalisation expected):\n')
w('| library | ' + lab(Bl) + ' |'); w('|---' * (len(Bl) + 1) + '|')
Wrun = bmean(W0run, T['Zg'], Bl)
for nm, x in zip(NM, W35):
    w(row(nm, x / Wrun))
sd1 = W35.std(axis=0, ddof=1) / W35.mean(axis=0)
w(row('rel. sd of one library', sd1))
w(row('rel. sd scaled to 2^26 chains', sd1 / 4.0))
w('\nThe kernel model\'s mu_2 dependence: pooled ratio S0(35, mu_2) / S0(35, 35) per band, and the relative sd of that '
  'ratio between the six libraries (one library; divide by sqrt(6) for the pool):\n')
w('| mu_2 (1/mm) | ' + lab(Bl) + ' |'); w('|---' * (len(Bl) + 1) + '|')
for m2 in (0.0, 17.5):
    Wm = np.array([bmean(S[(p, m2)][1], Zc, Bl) for p in LIBS])
    r = Wm / W35; rp = Wm.sum(0) / W35.sum(0)
    w(row(f'{m2:g}: pooled ratio (sd one library)', rp, r.std(axis=0, ddof=1) / rp))

# ---------------------------------------------------------------- kernel model power at mu_2
KC.use_case('static'); KA.use_case('static')
Mm, Zp, taus, _, _, bins = KA.load_all(); sm = smooth_matrix(Zp, 1000.0, 200.0)
pm = [dict(np.load(f, allow_pickle=True)) for f in KPM.POOL_MOM]
grid = KPM.MuGrid([35.0], M2, bins, Zp, sm, 'results_kernel/kc_n26_static', pool=pm, spool=KPM.SPOOL_GRID)
Kc, fc = KA.kernel_arrays(Mm, bins, Zp, sm)
Delta = np.load(KA.MCFIT, allow_pickle=True)['Delta']
ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp]); W0ref = np.real(T['G'][ix, 0] - T['G1'][ix, 0])
from model_b import kernel_cut
KMd = KPM.MuModel(Zp, taus[:1], Kc, fc, W0ref, Delta[:, :1], 'pade', np.zeros(len(Zp)))
KMd.E1_kernel = kernel_cut(KMd.pdf, 20.0)
KMd.setup_mu(grid, W0ref, Delta[:, :1], 35.0); KMd.kappa_fixed = np.zeros(len(Zp))
vl, vp = np.zeros(len(KMd.zl)), np.zeros(len(Zp))


def kpower(m2):
    KMd.set_mu(35.0, m2)
    G = KMd.G(vl, vp)[:, 0]; n1 = KMd.last_g1[:, 0] + KMd.Delta[:, 0]
    return G, n1


MU = np.round(np.arange(0.0, 35.0 + 1e-6, 1.75), 2)
PK = {}
for m2 in MU:
    PK[float(m2)] = kpower(float(m2))
w(f'\n## 4. Kernel model of the mu_2 fits (eleven pooled libraries) against the MC\n')
w(f'Check at (35, 35)/mm: kernel-model power / direct static run, max over gates |ratio - 1| = '
  f'{np.max(np.abs(PK[35.0][0] / Gs[[int(np.argmin(np.abs(Zs - z))) for z in Zp]] - 1)):.2e}.\n')
MC3 = {d: (MC6[d][0][Z6 <= 3000.0], MC6[d][1][:, Z6 <= 3000.0]) for d in DS}
w('Power ratio model / MC data at each data set\'s own mu_2, and the same normalised to the 1.5-2 mm band:\n')
w('| data (mu_2) | ' + lab(B3) + ' |'); w('|---' * (len(B3) + 1) + '|')
TRUE = {'matched': 0.0, 'musb17.5': 17.5, 'static': 35.0}
RK = {}
for d in DS:
    m, e = bstat(*MC3[d], Zp, B3); k = bmean(PK[TRUE[d]][0], Zp, B3) * SCALE; RK[d] = k / m
    w(row(f'{d} ({TRUE[d]:g})', k / m, e))
for d in DS:
    w(row(f'{d}, / 1.5-2 mm band', RK[d] / RK[d][2]))
w('\nn = 1 share of the kernel-model power:\n')
w('| mu_2 (1/mm) | ' + lab(B3) + ' |'); w('|---' * (len(B3) + 1) + '|')
for m2 in (0.0, 17.5, 35.0):
    w(row(f'{m2:g}', bmean(PK[m2][1], Zp, B3) / bmean(PK[m2][0], Zp, B3)))
w('\nResponse to mu_2, power at mu_2 / power at 0, kernel model against the MC (MC: backdrop run / matched run):\n')
w('| ratio | ' + lab(B3) + ' |'); w('|---' * (len(B3) + 1) + '|')
mM3, eM3 = bstat(*MC3['matched'], Zp, B3)
for m2, d in ((17.5, 'musb17.5'), (35.0, 'static')):
    w(row(f'kernel model {m2:g} / 0', bmean(PK[m2][0], Zp, B3) / bmean(PK[0.0][0], Zp, B3)))
    m, e = bstat(*MC3[d], Zp, B3)
    w(row(f'MC {d} / matched', m / mM3, np.sqrt(e ** 2 + eM3 ** 2)))
    w(row(f'  excess (model / MC) - 1', (bmean(PK[m2][0], Zp, B3) / bmean(PK[0.0][0], Zp, B3)) / (m / mM3) - 1))

# ---------------------------------------------------------------- power-shape fit
w('\n## 5. mu_2 from the power shape alone (scale free, MC noise only, mu_1 = 35/mm)\n')
w('Grid 0-35/mm in steps of 1.75; best mu_2 by a parabola through the three lowest grid points (extrapolated when the '
  'minimum lies on the edge), sigma from the curvature (chi2 + 1). Per-gate MC noise from the 8 photon groups.\n')
w('| data (true mu_2) | window (mm) | best mu_2 | sigma | sigma x sqrt(chi2/n) | chi2/n at best grid point | chi2/n at true mu_2 | n |')
w('|---|---|---|---|---|---|---|---|')
for d in DS:
    P, Pg = MC3[d]; sig = Pg.std(axis=0, ddof=1) / np.sqrt(len(Pg))
    for lo, hi in ((1500, 3000), (1000, 3000), (500, 3000), (2000, 3000)):
        s = (Zp > lo) & (Zp <= hi)
        chi = []
        for m2 in MU:
            Pm = PK[float(m2)][0][s]; wt = 1 / sig[s] ** 2
            a = np.sum(wt * Pm * P[s]) / np.sum(wt * Pm ** 2)
            chi.append(np.sum(wt * (a * Pm - P[s]) ** 2))
        chi = np.array(chi); i = int(np.clip(np.argmin(chi), 1, len(MU) - 2))
        c2, c1, c0 = np.polyfit(MU[i - 1:i + 2], chi[i - 1:i + 2], 2)
        best = -c1 / (2 * c2) if c2 > 0 else np.nan; sg = 1 / np.sqrt(c2) if c2 > 0 else np.nan
        n = int(s.sum()); it = int(np.argmin(np.abs(MU - TRUE[d])))
        w(f'| {d} ({TRUE[d]:g}) | {lo / 1000:.1f}-{hi / 1000:.1f} | {best:.1f} | {sg:.1f} | {sg * math.sqrt(chi.min() / (n - 1)):.1f} | {chi.min() / (n - 1):.2f} | '
          f'{chi[it] / (n - 1):.2f} | {n} |')
w(f'\n(run time {time.time() - t0:.0f} s)')
open(OUT, 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('ok', OUT)
