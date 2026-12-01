"""Which part of the forced estimator carries its variance? (CPU; Claude, 1 Dec 2026)
One seed, records every contribution: kind 0 = analog score kept for legs < R_ex, 1 = forced sample, 2 = analog score
(the present estimator, for comparison). Per band: variance of the batch sums of each part, and the geometry of the
largest contributions (r_k lateral offset of the vertex the forced sample comes from, z_k, z' and rho' of the sampled
next vertex, l the forced leg; for kinds 0/2 the scoring vertex itself).
Usage: python results_modelC/forced/diag_forced.py [--nchain 131072] [--R 50]
"""
import os, sys, math, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
from model_c_forced import ForcedPaths
from run_model_c import _medium
from invert_global import vprof
p = argparse.ArgumentParser(); p.add_argument('--nchain', type=int, default=131072); p.add_argument('--R', type=float, default=50.0)
p.add_argument('--seed', type=int, default=31)
a = p.parse_args()
pdf, med = _medium('blood', 0.49, 2000.0)
F = ForcedPaths(med.mus, pdf, lambda z: vprof(z), thc_deg=20.0, zmed=2000.0, gpu=False, R_ex=a.R)
o = F.run(np.array([0.0]), nchain=a.nchain, batch=1024, Lmax=6100.0, seed=a.seed, record=True)
r = o['recs']; nbat = a.nchain // 1024
kind, bat, W, Zg, rk, zk, zp, rho, l, z1 = r.T
print(f'{len(r)} records; R_ex {a.R:g} um, {a.nchain} chains')
for b0, b1 in [(300, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000)]:
    m = (Zg >= b0) & (Zg < b1)
    S = {}
    for kd in (0, 1, 2):
        mk = m & (kind == kd)
        S[kd] = np.bincount(bat[mk].astype(int), weights=W[mk], minlength=nbat)
    tot2 = S[2].mean(); va = S[2].var(); vf = (S[0] + S[1]).var()
    print(f'{b0 / 1e3:g}-{b1 / 1e3:g} mm: mean analog {S[2].mean():.3e} forced {(S[0] + S[1]).mean():.3e}; '
          f'batch variance analog {va / tot2 ** 2:.2e}, forced {vf / tot2 ** 2:.2e} = part l<R {S[0].var() / tot2 ** 2:.2e} '
          f'+ forced samples {S[1].var() / tot2 ** 2:.2e} + 2 cov {2 * np.cov(S[0], S[1])[0, 1] / tot2 ** 2:.2e}')
    for kd, name in ((1, 'forced samples'), (0, 'analog part l<R'), (2, 'analog (present)')):
        mk = m & (kind == kd)
        w = W[mk]
        if len(w) == 0:
            continue
        o_ = np.argsort(-np.abs(w)); w2 = w[o_] ** 2; cs = np.cumsum(w2) / w2.sum()
        top = o_[:max(1, int(0.001 * len(w)))]
        idx = np.nonzero(mk)[0][top]
        print(f'   {name}: n {len(w)}, top 0.1 % carry {cs[max(0, int(0.001 * len(w)) - 1)]:.2f} of Sum W^2; '
              f'top 0.1 %: median r_k {np.median(rk[idx]):.0f} z_k {np.median(zk[idx]):.0f} z\' {np.median(zp[idx]):.0f} '
              f'rho\' {np.median(rho[idx]):.0f} l {np.median(l[idx]):.0f} z1 {np.median(z1[idx]):.0f} um')
