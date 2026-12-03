"""Validation of the mu_s reweighting of the kernel model (kernel_mus.py) on the full libraries (CPU; 3 Dec 2026).
(1) the libraries with d (run_lib_d.bat) hold the same chains as the seed-2 libraries used so far (bit-identical gid,
    z, ell, W);
(2) reweighting at the reference (35, 35) reproduces results_kernel/kc_n26_static_moments.npz;
(3) the static library reweighted to mu_2 = 0 (non-scattering bottom) against the matched library's moments
    (results_kernel/kc_n26_moments.npz, other chains): W0 = Sum W and <Q> at the true profile per gate band;
(4) the static library (35/mm) reweighted to a homogeneous 30/mm against the library sampled at 30/mm (seed 3):
    the same quantities;
(5) the spread of W0 and <Q> per band over five independent matched libraries (seeds 2, 4-7, 2^22 chains each;
    kernel_closure.py --moments), i.e. the chain noise of one library with 4 degrees of freedom (no per-chain error
    is available for <Q>), and (3) again against the mean of the five.
Errors in (3) and (4): chain noise from the two halves of each library (gid even / odd), combined in quadrature; this
estimate has one degree of freedom per band, so for W0 the standard error from the per-chain sums of each library is
also given (for the reweighted side that of the library it was reweighted from, an approximation).
Units (corrected 3 Dec after the first run): model C's signal is in units per mu_s of the first wide event (kernel_mus.py,
EHF units). The reweighted library stays in units of mu_ref = 35/mm, the library sampled at 30/mm is in units of 30/mm,
so its W0 is multiplied by 30/35 before the comparison. <Q> = Sum W Q / Sum W does not depend on the unit. The first run
compared W0 without this factor and found 0.81-0.91 in every band (0.857 = 30/35 at 0-0.5 mm).
Usage: python validate_kernel_mus.py [--reuse] -> results_kernel/mus/validate.md (and the log); --reuse loads the
moments of a previous run (results_kernel/mus/*_moments.npz) instead of recomputing them.
"""
import os, sys, argparse, time
sys.path.insert(0, os.getcwd())
import numpy as np
import kernel_closure as KC
import kernel_mus as KMU
from run_model_c import _medium
from model_c_path import WidePaths

OUT = 'results_kernel/mus'
LIBD = 'results_modelC/libd_static/paths/paths_blood_th20_n26.npz'
LIB30 = 'results_modelC/libd_static30/paths/paths_blood_th20_n22.npz'
BANDS = [(0, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000)]
os.makedirs(OUT, exist_ok=True)
REUSE = '--reuse' in sys.argv
L = ['# Validation of the mu_s reweighting (validate_kernel_mus.py)\n']
log = lambda s: (print(s, flush=True), L.append(s))
TARGETS = [(35.0, 35.0), (35.0, 0.0), (30.0, 30.0)]


def mu_moments(prefix, half, targets, profs):
    """moments_mu on LIBD (all chains or one half), saved under prefix; with --reuse loaded when all files exist."""
    fs = {t: f'{prefix}_{KMU.mu_tag(*t)}_moments.npz' for t in targets}
    if REUSE and all(os.path.exists(f) for f in fs.values()):
        return {t: dict(np.load(f, allow_pickle=True)) for t, f in fs.items()}
    return KMU.moments_mu(ns(LIBD, half, prefix), S, targets, profs, save=True, quiet=half >= 0)


def kc_moments(lib, half, out, S_):
    f = out + '_moments.npz'
    if not (REUSE and os.path.exists(f)):
        KC.moments(ns(lib, half, out), S_)
    return dict(np.load(f, allow_pickle=True))
# (1) same chains
A = np.load('results_modelC/case_static/paths/paths_blood_th20_n26.npz'); B = np.load(LIBD)
same = all(np.array_equal(A[k], B[k]) for k in ('gid', 'n', 'z', 'ell', 'sxo', 'W', 'Zg'))
log(f'(1) static library with d against the one used so far: {"identical" if same else "DIFFERENT"} '
    f'({len(B["z"])} vertices; d stored: {"d" in B.files})')
A = np.load('results_modelC/deep_blood/paths/paths_blood_th20_n26.npz'); Bm = np.load('results_modelC/libd_deep/paths/paths_blood_th20_n26.npz')
same = all(np.array_equal(A[k], Bm[k]) for k in ('gid', 'n', 'z', 'ell', 'sxo', 'W', 'Zg'))
log(f'    matched library with d against the one used so far: {"identical" if same else "DIFFERENT"}')
del A, B, Bm
out_static = KC.use_case('static'); S = KC.setup()
ns = lambda lib, half, out='': argparse.Namespace(lib=lib, out=out, half=half, chunk=300000)
# (2) identity at the reference, and the targets of (3), (4) on the halves
t0 = time.time()
full = mu_moments(f'{OUT}/kc_n26_static', -1, TARGETS, ['true', 'true_spl', 'mcfit'])
R = np.load('results_kernel/kc_n26_static_moments.npz')
F = full[(35.0, 35.0)]
for k in ('S0', 'SM', 'SQ_true', 'SR_true'):
    log(f'(2) reweighted at (35, 35) against the static moments: {k} max rel. difference '
        f'{np.abs(F[k] - R[k]).max() / np.abs(R[k]).max():.1e}')
halves = [mu_moments(f'{OUT}/kc_n26_static_h{h}', h, TARGETS[1:], ['true']) for h in (0, 1)]
log(f'    passes: {time.time() - t0:.0f} s')
nb = int(F['nb']); Zc = float(F['edges0']) + float(F['dZ']) * (np.arange(nb) + 0.5)


def bands(M, scale=1.0):
    s0 = M['S0'].sum(axis=0); q = M['SQ_true'].sum(axis=0)
    w = np.array([s0[(Zc > lo) & (Zc <= hi)].sum() for lo, hi in BANDS])
    mq = np.array([q[(Zc > lo) & (Zc <= hi)].sum() for lo, hi in BANDS]) / np.maximum(w, 1e-300)
    return scale * w / M['nchain'], mq


def chain_rel_se(lib):
    """relative standard error of W0 per band from the per-chain sums of the library's raw W (bins as the moments)."""
    P = np.load(lib); W = P['W'].astype(float); gid = P['gid'].astype(np.int64); N = int(P['nchain'])
    bi = np.clip(np.floor((P['Zg'] - float(P['edges0'])) / float(P['dZ'])).astype(np.int64), 0, nb - 1)
    out = []
    for lo, hi in BANDS:
        m = (W > 0) & (Zc[bi] > lo) & (Zc[bi] <= hi)
        wc = np.bincount(gid[m], weights=W[m]); mean = wc.sum() / N
        out.append(np.sqrt(((wc - mean) ** 2).sum() + (N - len(wc)) * mean ** 2) / N / mean)
    return np.array(out)


def compare(name, rw, rw_h, ref, ref_h, se_rw, se_ref, scale=1.0):
    (w1, q1), (w2, q2) = bands(rw), bands(ref, scale)
    hw = [bands(h) for h in rw_h]; hr = [bands(h, scale) for h in ref_h]
    # half-library noise: sigma of the full estimate = |half0 - half1| / 2 (one degree of freedom per band)
    sw = np.sqrt(((hw[0][0] - hw[1][0]) / 2) ** 2 + ((hr[0][0] - hr[1][0]) / 2) ** 2)
    sq = np.sqrt(((hw[0][1] - hw[1][1]) / 2) ** 2 + ((hr[0][1] - hr[1][1]) / 2) ** 2)
    sc = np.hypot(se_rw * w1, se_ref * w2)                       # per-chain standard errors, independent libraries
    log(f'\n{name} (bands 0-0.5 ... 2.5-3 mm; ratio | (difference) / sigma from the library halves | the same with '
        f'sigma from the per-chain sums{"; reference W0 times " + format(scale, ".4f") + " (units)" if scale != 1 else ""})')
    log('    W0 = Sum W per chain:   ' + ' '.join(f'{x:.3f}' for x in w1 / w2) + '  | ' + ' '.join(f'{x:+.1f}' for x in (w1 - w2) / sw)
        + '  | ' + ' '.join(f'{x:+.1f}' for x in (w1 - w2) / sc))
    log('    <Q> at the true profile: ' + ' '.join(f'{x:.3f}' for x in q1 / q2) + '  | ' + ' '.join(f'{x:+.1f}' for x in (q1 - q2) / sq))


SE = {k: chain_rel_se(f) for k, f in (('static', LIBD), ('deep', 'results_modelC/libd_deep/paths/paths_blood_th20_n26.npz'),
                                       ('s30', LIB30))}
log('\nrelative standard error of W0 per band from the per-chain sums: static 35/mm '
    + ' '.join(f'{x:.4f}' for x in SE['static']) + '; matched ' + ' '.join(f'{x:.4f}' for x in SE['deep'])
    + '; static 30/mm ' + ' '.join(f'{x:.4f}' for x in SE['s30']))


# (3) mu_2 = 0 against the matched library (its own moments and halves; kernel_closure.moments with the matched setup)
mref = dict(np.load('results_kernel/kc_n26_moments.npz', allow_pickle=True))
mh = [dict(np.load(f'results_kernel/kc_n26_h{h}_moments.npz', allow_pickle=True)) for h in (0, 1)]
for M in [mref] + mh:                                           # pad the matched moments (gates to 3 mm) to the same bins
    assert int(M['nb']) == nb, 'bin grids differ'
compare('(3) static library reweighted to mu_2 = 0 against the matched library', full[(35.0, 0.0)],
        [h[(35.0, 0.0)] for h in halves], mref, mh, SE['static'], SE['deep'])
# (4) 35 -> 30/mm against the library sampled at 30/mm
pdf, med = _medium('blood', 0.49, 3000.0)
KC.use_case('static'); S30 = KC.setup()
S30['C'] = WidePaths(30.0, pdf, lambda z: np.zeros_like(np.asarray(z, float)), thc_deg=20.0, zmed=3000.0, gpu=False)
d30, d30h0, d30h1 = [kc_moments(LIB30, h, f'{OUT}/kc_n22_static30' + (f'_h{h}' if h >= 0 else ''), S30) for h in (-1, 0, 1)]
compare('(4) static library reweighted 35 -> 30/mm against the library sampled at 30/mm', full[(30.0, 30.0)],
        [h[(30.0, 30.0)] for h in halves], d30, [d30h0, d30h1], SE['static'], SE['s30'], scale=30.0 / 35.0)
# (5) seed spread of the matched libraries
SEEDS = [('2', 'results_kernel/kc_n26_moments.npz')] + [(str(s), f'results_kernel/kc_n26s{s}_moments.npz') for s in (4, 5, 6, 7)]
bs = [bands(dict(np.load(f, allow_pickle=True))) for _, f in SEEDS]
bw = np.array([b[0] for b in bs]); bq = np.array([b[1] for b in bs])
log('\n(5) matched libraries, seeds ' + ', '.join(s for s, _ in SEEDS) + ' (2^22 chains each); per band 0-0.5 ... 2.5-3 mm')
for (s, _), w, q in zip(SEEDS, bw, bq):
    log(f'    seed {s}: W0 / mean ' + ' '.join(f'{x:.3f}' for x in w / bw.mean(0)) + '  | <Q> / mean '
        + ' '.join(f'{x:.3f}' for x in q / bq.mean(0)))
rsw, rsq = bw.std(0, ddof=1) / bw.mean(0), bq.std(0, ddof=1) / bq.mean(0)
log('    relative sd over the seeds (one library): W0 ' + ' '.join(f'{x:.4f}' for x in rsw) + '  (per-chain estimate, seed 2: '
    + ' '.join(f'{x:.4f}' for x in SE['deep']) + ');  <Q> ' + ' '.join(f'{x:.4f}' for x in rsq))
w1, q1 = bands(full[(35.0, 0.0)])
k5 = np.sqrt(1 + 1 / len(SEEDS))                                  # one library against the mean of five
log(f'    (3) again: static library reweighted to mu_2 = 0 against the mean of the five (ratio | difference / (seed sd x {k5:.3f}))')
log('    W0:  ' + ' '.join(f'{x:.3f}' for x in w1 / bw.mean(0)) + '  | '
    + ' '.join(f'{x:+.1f}' for x in (w1 / bw.mean(0) - 1) / (rsw * k5)))
log('    <Q>: ' + ' '.join(f'{x:.3f}' for x in q1 / bq.mean(0)) + '  | '
    + ' '.join(f'{x:+.1f}' for x in (q1 / bq.mean(0) - 1) / (rsq * k5)))
open(f'{OUT}/validate.md', 'w').write('\n'.join(L) + '\n')
