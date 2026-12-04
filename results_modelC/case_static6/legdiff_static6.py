"""Static backdrop to 6 mm with narrow-angle transport in the model-C chains, against the gated MC (Claude, 4 Dec 2026).
Asked by Gijs: does --leg-diff --end-delay remove model C's over-response to the backdrop (power and rate, 1.4-3 times
the MC's at 2.25-3 mm with straight legs; results_kernel/mus/power_match.md)?

Runs (theta_c 20 deg, seed 2 unless noted): matched backdrop, straight legs (2^26, seeds 2 and 3) and leg diffusion +
end delay (2^25), results_modelC/deep6_blood; static backdrop, straight legs (2^26, medium to 3 mm), results_modelC/
case_static, and leg diffusion + end delay (2^25, medium to 6 mm), results_modelC/case_static6 (run_static_legdiff.bat).
MC references: results_mcG12 (matched), results_mcG12_cases (static), gates to 6 mm.
Per band (Z_g, lower edge excluded): power ratio C / MC on the MC's absolute scale (model C times mu_s p(pi) (lambda/n)^2
sigma_gate sqrt(2 pi), as compare_legdiff.py), its depth shape (normalised to 1.5-2 mm), the 1/e rate ratio C / MC
(geometric mean over gates), and the response to the backdrop, static / matched, of model and MC for power and rate.
MC errors from the 8 photon groups (band means per group); the model's chain noise is not in the brackets (seed spread
of the straight 2^26 runs: SUMMARY_deep6.md, about 2-8 % in power and 1.5-7 % in rate per band below 2 mm; the 2^25
runs about 1.4 times more).
Usage: python results_modelC/case_static6/legdiff_static6.py -> results_modelC/case_static6/legdiff_static6.md
"""
import os, sys, math
sys.path.insert(0, os.getcwd())
import numpy as np
from ehf_core import rate, NIDX, LAM0
from model_b import p_per_sr
from run_model_c import _medium

OUT = 'results_modelC/case_static6/legdiff_static6.md'
MCF = {'matched': 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz',
       'static': 'results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz',
       'musb17.5': 'results_mcG12_cases/mcC_GX_blood_static_musb17.5_zg6000_cap15.npz'}
RUNS = {'matched, straight, s2': ('results_modelC/deep6_blood/modelC_blood_th20_n26.npz', 'matched'),
        'matched, straight, s3': ('results_modelC/deep6_blood/modelC_blood_th20_n26s3.npz', 'matched'),
        'matched, leg diff + end delay': ('results_modelC/deep6_blood/modelC_blood_th20_n25lde.npz', 'matched'),
        'static, straight (to 3 mm)': ('results_modelC/case_static/modelC_blood_th20_n26.npz', 'static'),
        'static, leg diff + end delay': ('results_modelC/case_static6/modelC_blood_th20_n25lde.npz', 'static')}
PAIRS = {'straight (s2 / s2)': ('static, straight (to 3 mm)', 'matched, straight, s2'),
         'straight (s2 / s3)': ('static, straight (to 3 mm)', 'matched, straight, s3'),
         'leg diff + end delay': ('static, leg diff + end delay', 'matched, leg diff + end delay')}
NULL = ('matched, straight, s2', 'matched, straight, s3')     # seed pair, same medium: should be 1 (chain-noise check)
B = [(300, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000), (3000, 4000), (4000, 5000), (5000, 6000)]
Z = np.arange(50.0, 6000.0 + 1e-6, 50.0)
L = []
w = L.append


def bmask(Zx, lo, hi):
    return (Zx > lo) & (Zx <= hi)


def bmean(x, Zx):                 # arithmetic band means (nan where the band is not covered)
    return np.array([np.nanmean(x[..., bmask(Zx, lo, hi)], axis=-1) if bmask(Zx, lo, hi).any() and Zx.max() >= hi
                     else np.full(x.shape[:-1], np.nan) for lo, hi in B]).T


def gmean(x, Zx):                 # geometric band means
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.exp(bmean(np.log(x), Zx))


def fmt(x, e=None):
    return ' | '.join('' if not np.isfinite(v) else (f'{v:.3f}' + ('' if e is None or not np.isfinite(ei) else f' ({ei:.3f})'))
                      for v, ei in zip(x, e if e is not None else x))


def gsem(a, b, Zx):               # rough error of a band ratio of two model runs: scatter of the per-gate log ratio / sqrt(n)
    x = np.log(a / b)             # (independent gates assumed; chains span several gates, so this is only a guide)
    return np.array([np.nanstd(x[bmask(Zx, lo, hi)], ddof=1) / np.sqrt(np.isfinite(x[bmask(Zx, lo, hi)]).sum())
                     if np.isfinite(x[bmask(Zx, lo, hi)]).sum() > 2 else np.nan for lo, hi in B])


def hdr(first):
    zf = lambda x: f'{x / 1000:.2f}' if x % 100 else f'{x / 1000:.1f}'
    w(f'| {first} | ' + ' | '.join(f'{zf(lo)}-{zf(hi)}' for lo, hi in B) + ' |'); w('|---' * (len(B) + 1) + '|')


# MC: power, rate and their per-group band means
MC = {}
for d, f in MCF.items():
    o = np.load(f)
    ix = np.array([int(np.argmin(np.abs(o['Z'] - z))) for z in Z]); assert np.allclose(o['Z'][ix], Z)
    G, Gg, taus = o['G'][ix], o['Ggroups'][:, ix], o['taus']
    P, Pg = np.real(G[:, 0]), np.real(Gg[:, :, 0])
    r = rate(np.abs(G) / np.abs(G[:, :1]), taus)
    rg = np.array([rate(np.abs(g) / np.abs(g[:, :1]), taus) for g in Gg])
    MC[d] = dict(P=P, Pg=Pg, r=r, rg=rg, taus=taus, fwhm=float(o['fwhm_gate']))
pdf, med = _medium('blood', 0.49, 2000.0)
sg = MC['matched']['fwhm'] / (2 * math.sqrt(2 * math.log(2)))
SCALE = med.mus * 1e-3 * p_per_sr(pdf)[-1] * (LAM0 / NIDX) ** 2 * sg * math.sqrt(2 * math.pi)

# model C runs on the MC gate grid
MOD = {}
for nm, (f, d) in RUNS.items():
    if not os.path.exists(f):
        print('missing', f); continue
    T = np.load(f); Zg = T['Zg']
    ix = np.array([int(np.argmin(np.abs(Z - z))) for z in Zg]); assert np.allclose(Z[ix], Zg)
    P = np.full(len(Z), np.nan); P[ix] = T['G'][:, 0] * SCALE
    r = np.full(len(Z), np.nan); r[ix] = rate(np.abs(T['G']) / np.abs(T['G'][:, :1]), T['taus'])
    MOD[nm] = dict(P=P, r=r, d=d, nchain=int(T['nchain']) if 'nchain' in T.files else 0)

w('# Static backdrop to 6 mm with narrow-angle transport in model C, against the gated MC (Claude, 4 Dec 2026)\n')
w('Produced by `results_modelC/case_static6/legdiff_static6.py` (see its docstring). theta_c 20 deg. Bands Z_g in mm '
  '(lower edge excluded). In brackets: the MC\'s standard error from its 8 photon groups; the model\'s chain noise is '
  'not included (about 2-8 % per band in power and 1.5-7 % in rate below 2 mm for one 2^26-chain run, about 1.4 times '
  'more for the 2^25-chain leg-diffusion runs).\n')
w(f'Model power on the MC scale: G_C x {SCALE:.4e}. Chains per run: '
  + '; '.join(f'{nm} 2^{int(round(math.log2(m["nchain"])))}' for nm, m in MOD.items() if m['nchain']) + '.\n')

w('## Power C / MC (absolute)\n'); hdr('run')
for nm, m in MOD.items():
    w(f'| {nm} | ' + fmt(bmean(m['P'] / MC[m['d']]['P'], Z)) + ' |')
w('\n## Power C / MC, depth shape (normalised to the 1.5-2 mm band)\n'); hdr('run')
for nm, m in MOD.items():
    x = bmean(m['P'] / MC[m['d']]['P'], Z); w(f'| {nm} | ' + fmt(x / x[2]) + ' |')
w('\n## 1/e rate C / MC (geometric band mean)\n'); hdr('run')
for nm, m in MOD.items():
    w(f'| {nm} | ' + fmt(gmean(m['r'] / MC[m['d']]['r'], Z)) + ' |')

def responses():                 # response tables over the current band list B
    w('Power (band mean of static over band mean of matched):\n'); hdr('pair')
    pM, pS = bmean(MC['matched']['P'], Z), bmean(MC['static']['P'], Z)
    eM = bmean(MC['matched']['Pg'], Z).std(0, ddof=1) / np.sqrt(8) / pM
    eS = bmean(MC['static']['Pg'], Z).std(0, ddof=1) / np.sqrt(8) / pS
    for nm, (a, b) in list(PAIRS.items()) + [('null, matched s2 / s3', NULL)]:
        if a in MOD and b in MOD:
            w(f'| model, {nm} | ' + fmt(bmean(MOD[a]['P'], Z) / bmean(MOD[b]['P'], Z), gsem(MOD[a]['P'], MOD[b]['P'], Z)) + ' |')
    w(f'| MC static / matched | ' + fmt(pS / pM, np.sqrt(eM ** 2 + eS ** 2)) + ' |')
    pH = bmean(MC['musb17.5']['P'], Z)
    w(f'| MC musb17.5 / matched | ' + fmt(pH / pM) + ' |')
    w('\nModel response / MC response (power), and the share of the power from below the far wall, 1 - matched / static:\n')
    hdr('pair')
    for nm, (a, b) in PAIRS.items():
        if a in MOD and b in MOD:
            rm = bmean(MOD[a]['P'], Z) / bmean(MOD[b]['P'], Z)
            w(f'| model / MC, {nm} | ' + fmt(rm / (pS / pM)) + ' |')
            w(f'| share below 2 mm, model, {nm} | ' + fmt(1 - 1 / rm) + ' |')
    w(f'| share below 2 mm, MC | ' + fmt(1 - pM / pS) + ' |')

    w('\nRate (geometric band mean of the per-gate ratio static / matched):\n'); hdr('pair')
    for nm, (a, b) in list(PAIRS.items()) + [('null, matched s2 / s3', NULL)]:
        if a in MOD and b in MOD:
            w(f'| model, {nm} | ' + fmt(gmean(MOD[a]['r'] / MOD[b]['r'], Z), gsem(MOD[a]['r'], MOD[b]['r'], Z)) + ' |')
    rS = gmean(MC['static']['r'] / MC['matched']['r'], Z)
    rgS = np.array([gmean(a_ / b_, Z) for a_, b_ in zip(MC['static']['rg'], MC['matched']['rg'])])
    w(f'| MC static / matched | ' + fmt(rS, np.nanstd(np.log(rgS), axis=0, ddof=1) / np.sqrt(8)) + ' |')
    w(f'| MC musb17.5 / matched | ' + fmt(gmean(MC['musb17.5']['r'] / MC['matched']['r'], Z)) + ' |')


w('\n## Response to the backdrop: static / matched\n')
responses()
B = [(2000, 2250), (2250, 2500), (2500, 2750), (2750, 3000), (2000, 3000)]
w('\n## The same from 2 to 3 mm in quarter-millimetre bands, and 2-3 mm as one band\n')
responses()
w('\n(The MC rate error is from the 8 groups\' own rates, each from an eighth of the walks, as an error of the log; '
  'at the deepest gates a group\'s |g| can be noisy at the 1/e crossing. Model rows in the two response tables: in '
  'brackets a rough error of the log ratio, the gate-to-gate scatter of the per-gate log ratio over sqrt(number of '
  'gates); it assumes independent gates, which chains spanning several gates violate, so it is a guide only. The null '
  'row (two seeds, same medium) shows the chain noise directly. Static and matched runs with the same seed are not '
  'nested (their chains differ already above 2 mm, where the backdrop cannot act), so each pair is two independent '
  'estimates.)')
open(OUT, 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('ok', OUT)
