"""Checks of forced detection in model C (model_c_forced.py) (CPU; Claude, 1 Dec 2026).

Stage quick: (1) the tabulated radial profiles of X integrate to I1(0) In(0) = exp(-mu_w (z1 + zn)); (2) the analog H
of ForcedPaths.run equals WidePaths.run with the same seed and batch (same chains, bit for bit up to summation order).
Stage run: one seed of blood, theta_c 20, matched, zmed 2000, Lmax 6100 (as results_modelC/deep_blood), returns the
analog H and the forced Hf on the same chains, with per-batch sums for the errors -> <out>/forced_s<seed>_R<R>.npz.
Stage report: band sums of forced / analog at tau = 0 and at the lag where |g| of the analog estimate is about 1/e,
with standard errors from the batches pooled over seeds, and the variance gain (analog / forced per chain).
Usage: python test_model_c_forced.py quick
       python test_model_c_forced.py run --seed 11 --nchain 65536 [--R 50]
       python test_model_c_forced.py report [--R 50]
"""
import os, sys, glob, math, time, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
from model_c_path import WidePaths
from model_c_forced import ForcedPaths
from run_model_c import _medium
from invert_global import vprof

p = argparse.ArgumentParser()
p.add_argument('stage', choices=['quick', 'run', 'report'])
p.add_argument('--seed', type=int, default=11)
p.add_argument('--nchain', type=int, default=65536)
p.add_argument('--batch', type=int, default=4096)
p.add_argument('--R', type=float, default=50.0)
p.add_argument('--out', default='results_modelC/forced')
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)
pdf, med = _medium('blood', 0.49, 2000.0)
vf = lambda z: vprof(z)
TAUS = np.r_[0, np.geomspace(2e-6, 2e-2, 26)]
LMAX = 6100.0

if a.stage == 'quick':
    F = ForcedPaths(med.mus, pdf, vf, thc_deg=20.0, zmed=2000.0, gpu=False, R_ex=a.R)
    c = F.tab_norm_check
    print(f'1. X profile tables: Int 2 pi rho X drho / (I1(0) In(0)) min {c.min():.5f} max {c.max():.5f} over {len(c)} node pairs')
    W = WidePaths(med.mus, pdf, vf, thc_deg=20.0, zmed=2000.0, gpu=False)
    t0 = time.time(); o1 = W.run(TAUS, nchain=2048, batch=1024, Lmax=LMAX, seed=5); t1 = time.time()
    o2 = F.run(TAUS, nchain=2048, batch=1024, Lmax=LMAX, seed=5); t2 = time.time()
    print(f'2. analog H, ForcedPaths vs WidePaths (same seed): max |diff| / max |H| = '
          f'{np.abs(o2["H"] - o1["H"]).max() / np.abs(o1["H"]).max():.2e}; time {t1 - t0:.1f} s vs {t2 - t1:.1f} s '
          f'(forced run, 2048 chains)')
    print(f'   forced / analog, all gates, tau = 0: {o2["Hf"][:, 0].sum() / o2["H"][:, 0].sum():.3f} (2048 chains only)')
elif a.stage == 'run':
    F = ForcedPaths(med.mus, pdf, vf, thc_deg=20.0, zmed=2000.0, gpu=False, R_ex=a.R)
    t0 = time.time()
    o = F.run(TAUS, nchain=a.nchain, batch=a.batch, Lmax=LMAX, seed=a.seed, log=lambda s: print(s, flush=True))
    np.savez(os.path.join(a.out, f'forced_s{a.seed}_R{a.R:g}.npz'), **o)
    print(f'seed {a.seed}: {a.nchain} chains in {time.time() - t0:.0f} s', flush=True)
else:
    fs = sorted(glob.glob(os.path.join(a.out, f'forced_s*_R{a.R:g}.npz')))
    O = [np.load(f) for f in fs]
    Zc = O[0]['Zc']; taus = O[0]['taus']
    H = np.mean([o['H'] for o in O], axis=0); Hf = np.mean([o['Hf'] for o in O], axis=0)
    Hb = np.concatenate([o['Hb'] for o in O]); Hbf = np.concatenate([o['Hbf'] for o in O])
    nb_ = len(Hb)
    BANDS = [(300, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000)]
    print(f'{len(fs)} seeds, {nb_} batches; R_ex {a.R:g} um')
    print('band | forced / analog, tau = 0 (+- 1 se) | rel. se analog / forced (per same chains) | variance gain')
    for b0, b1 in BANDS:
        m = (Zc >= b0) & (Zc < b1)
        sa = Hb[:, :, m].sum(axis=(1, 2)); sf = Hbf[:, :, m].sum(axis=(1, 2))
        ma, mf = sa.mean(), sf.mean()
        ea, ef = sa.std(ddof=1) / math.sqrt(nb_), sf.std(ddof=1) / math.sqrt(nb_)
        d = sf - sa; ed = d.std(ddof=1) / math.sqrt(nb_)
        print(f'{b0 / 1e3:g}-{b1 / 1e3:g} mm | {mf / ma:.3f} (+- {ed / ma:.3f}) | {ea / ma:.4f} / {ef / mf:.4f} | '
              f'{(ea / ma) ** 2 / (ef / mf) ** 2:.1f}')
    # g(tau) at the 1/e lag of the analog estimate, band sums
    G = H.sum(axis=0); Gf = Hf.sum(axis=0)
    print('band | lag (us) | |g| analog | |g| forced')
    for b0, b1 in BANDS:
        m = (Zc >= b0) & (Zc < b1)
        ga = np.abs(G[:, m].sum(axis=1)); ga = ga / ga[0]; gfz = np.abs(Gf[:, m].sum(axis=1)); gfz = gfz / gfz[0]
        it = int(np.argmin(np.abs(ga - math.exp(-1))))
        print(f'{b0 / 1e3:g}-{b1 / 1e3:g} mm | {taus[it] * 1e6:.0f} | {ga[it]:.3f} | {gfz[it]:.3f}')
