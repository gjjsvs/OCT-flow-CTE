"""Leg geometry with and without narrow-angle diffusion in the model-C chains (CPU; Claude, 1 Dec 2026).

For blood at theta_c 20 and 30 deg: rate of wide events mu_w, mean leg (arc length between wide events) 1 / mu_w,
narrow-angle diffusion D_th, the end-to-end distance of a leg with diffusion (same kick law as WidePaths._leg), the rms
change of direction over a leg, and the effect of that change on the score of the simplest chain (n = 2: down ->
wide event 1 -> leg -> wide event 2 into the detection direction, score p(cos angle between the arriving direction
and up) when that turn is wide). No medium boundaries, no dressed-beam overlap: geometry and the angular factor only.
Usage: python legdiff_geometry.py
"""
import os, sys, math
sys.path.insert(0, os.getcwd())
import numpy as np
from model_c_path import WidePaths
from run_model_c import _medium

pdf, med = _medium('blood', 0.49, 2000.0)
zero = lambda z: np.zeros_like(np.asarray(z, float))
rng = np.random.default_rng(5)
N, nsub = 2_000_000, 8
for thc in (20.0, 30.0):
    W = WidePaths(med.mus, pdf, zero, thc_deg=thc, zmed=2000.0, gpu=False)
    muw, Dth = W.muw, W.Dth                                        # per um
    ell = -np.log1p(-rng.random(N)) / muw                         # leg arc lengths
    s0 = np.tile([0.0, 0.0, 1.0], (N, 1))
    s1 = W._sample_dir(s0, rng)                                    # after wide event 1
    # leg with narrow-angle kicks, as WidePaths._leg (half steps at both ends)
    h = ell / nsub; s = s1.copy(); r = 0.5 * h[:, None] * s
    for i in range(nsub):
        th = np.sqrt(-Dth * h * np.log1p(-rng.random(N)))
        s = W._rotate(s, th, 2 * math.pi * rng.random(N))
        r = r + (h if i < nsub - 1 else 0.5 * h)[:, None] * s
    R = np.sqrt((r ** 2).sum(1))
    dang = np.degrees(np.arccos(np.clip((s * s1).sum(1), -1, 1)))
    # score of the n = 2 chain (angular factor only): arriving direction s1 (straight) or s (diffused) into up
    def score(sa):
        cup = -sa[:, 2]
        return np.where(cup < W.cthc, W._p(cup), 0.0)
    w_st, w_df = score(s1), score(s)
    print(f'theta_c {thc:g} deg: mu_w {muw * 1e3:.3f}/mm, mean leg 1/mu_w {1 / muw:.0f} um (median {np.median(ell):.0f} um); '
          f'D_th {Dth * 1e3:.3f} rad^2/mm (persistence 2/D_th {2 / Dth / 1e3:.1f} mm)', flush=True)
    print(f'  end-to-end distance / arc length: mean {np.mean(R / ell):.4f}; mean distance {R.mean():.0f} um against '
          f'arc {ell.mean():.0f} um ({100 * (1 - R.mean() / ell.mean()):.1f} % shorter); arc length (path delay) unchanged',
          flush=True)
    print(f'  direction change over a leg: rms {np.sqrt(np.mean(dang ** 2)):.1f} deg, median {np.median(dang):.1f} deg; '
          f'over a mean-length leg sqrt(D_th / mu_w) = {math.degrees(math.sqrt(Dth / muw)):.1f} deg', flush=True)
    print(f'  n = 2 angular score <p(arriving -> up)>: diffused / straight {w_df.mean() / w_st.mean():.3f}; '
          f'fraction of chains with a wide final turn {np.mean(-s1[:, 2] < W.cthc):.3f} straight, '
          f'{np.mean(-s[:, 2] < W.cthc):.3f} diffused', flush=True)
    # where the gain comes from: first-event angle classes
    th1 = np.degrees(np.arccos(np.clip(s1[:, 2], -1, 1)))
    for a0, a1 in ((thc, 60), (60, 90), (90, 120), (120, 180)):
        m = (th1 >= a0) & (th1 < a1)
        print(f'    first wide angle {a0:g}-{a1:g} deg: share {m.mean():.3f}, score straight {w_st[m].sum() / w_st.sum():.3f} '
              f'of the total, diffused / straight in this class {w_df[m].mean() / max(w_st[m].mean(), 1e-300):.3f}', flush=True)
