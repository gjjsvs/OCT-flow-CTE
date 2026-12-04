"""Checks of WidePaths.run(zbelow=...), the tag of scores whose path has been below a depth (Claude, 4 Dec 2026), CPU.
(1) zbelow off: bit for bit equal to the committed code (git HEAD), straight legs and leg_diff + end_delay.
(2) zbelow on: H, Hb, Hs and the stored paths unchanged (no effect on the sampling); group sums give H.
(3) per score, tag at 1 mm (so that 4096 chains give tagged scores): the run's tag of each score (captured from its
    histogram calls) against the running maximum of the stored vertex depths. Straight legs: equal for every score.
    leg_diff: a vertex-only tag implies the run's tag (legs can also dip below between two vertices above). Score
    weights are signed (X >= 0 exactly, but its numerical evaluation has a sign-indefinite floor where the true overlap
    is ~0; results_modelC/x_floor/SUMMARY_x_floor.md), so every W != 0 is a score.
(4) limits: zbelow >= zmed gives Hbelow = 0; zbelow < 0 gives Hbelow = H.
That H - Hbelow equals the matched-backdrop model is not testable at CPU sizes (2-3 mm bands carry 20-80 % chain
noise at 2^14 chains); it is checked on the GPU (results_modelC/tag_below: straight legs against the library
reweighting to mu_2 = 0 on the same chains, kernel_mus; leg_diff against the independent matched run).
Usage: python test_model_c_tag.py
"""
import sys, os, math, time, subprocess, tempfile
sys.path.insert(0, os.getcwd())
import numpy as np
import model_c_path as new
from run_model_c import _medium

tmp = tempfile.mkdtemp()
open(os.path.join(tmp, 'model_c_path_head.py'), 'wb').write(subprocess.run(['git', 'show', 'HEAD:model_c_path.py'],
                                                                           capture_output=True, check=True).stdout)
sys.path.insert(0, tmp)
import model_c_path_head as old

pdf, med = _medium('blood', 0.49, 2000.0)
vf = lambda z: np.where((z >= 0) & (z <= 2000), 5000 * 4 * z * (2000 - z) / 2000 ** 2, 0.0)
taus = np.array([0.0, 20.0, 50.0, 100.0])
ok_all = True


def check(name, cond):
    global ok_all
    ok_all &= bool(cond)
    print(f'  {name}: {"ok" if cond else "FAILED"}', flush=True)


def wp(mod, zmed, ld, ed):
    return mod.WidePaths(med.mus, pdf, vf, thc_deg=20, zmed=zmed, gpu=False, leg_diff=ld, end_delay=ed)


t0 = time.time()
kw = dict(nchain=4096, batch=1024, Lmax=6100, dZ=50, seed=5, nstore=4096)
for ld, ed in ((False, False), (True, True)):
    print(f'leg_diff={ld}, end_delay={ed} (3 mm medium; tag at 2 mm in (2), at 1 mm in (3))', flush=True)
    ra = wp(old, 3000.0, ld, ed).run(taus, **kw)
    rb = wp(new, 3000.0, ld, ed).run(taus, **kw)
    rt = wp(new, 3000.0, ld, ed).run(taus, zbelow=2000.0, ngrp=4, **kw)
    same = lambda r1, r2: all(np.array_equal(r1[k], r2[k]) for k in ('H', 'Hb', 'Hs')) and \
        all(np.array_equal(r1['paths'][k], r2['paths'][k]) for k in old.PATH_KEYS)
    check('(1) off: identical to HEAD', same(ra, rb))
    check('(2) on: H, Hb, Hs, paths unchanged', same(rb, rt))
    Hsum = (rt['Hg'] * rt['ngc'][:, None, None, None]).sum(0) / rt['ngc'].sum()
    check('(2) group sums give H', np.allclose(Hsum, rt['H'], rtol=1e-12, atol=1e-12 * np.abs(rt['H']).max()))
    # (3) per score, tag at 1 mm: the run's own tag (captured from its histogram calls) against the running maximum of
    # the stored vertex depths. Scores carry signed weights (X can be negative), so every W != 0 counts.
    ZB = 1000.0
    CAP = []; _bc = np.bincount

    def bc(x, weights=None, minlength=0):
        if weights is not None:
            CAP.append(np.array(weights).copy())
        return _bc(x, weights=weights, minlength=minlength)
    np.bincount = bc
    try:
        rt = wp(new, 3000.0, ld, ed).run(taus, zbelow=ZB, ngrp=4, **kw)
    finally:
        np.bincount = _bc
    nc = 2 * len(taus) + 1                                       # per scoring block: (H, Hbelow) per tau, then Hb
    assert len(CAP) % nc == 0
    blocks = [CAP[j:j + nc] for j in range(0, len(CAP), nc)]
    assert all(np.array_equal(b[0], b[-1]) for b in blocks)      # H at tau = 0 has the weights W themselves
    Wr = np.concatenate([b[-1] for b in blocks]); tag_r = np.concatenate([b[1] != 0 for b in blocks])
    P = rt['paths']; gid, n, z, W = P['gid'], P['n'], P['z'].astype(float), P['W']
    start = np.r_[True, gid[1:] != gid[:-1]]                     # paths are sorted by chain and vertex
    zm = z.copy()
    for i in range(1, len(z)):                                   # running maximum within each chain
        if not start[i]:
            zm[i] = max(zm[i - 1], z[i])
    nz = Wr != 0
    lut = dict(zip(W[W != 0].tolist(), (zm[W != 0] > ZB).tolist()))   # score weight -> vertex-only tag
    check(f'(3) every scored weight is in the stored paths ({int(nz.sum())} scores, {int((Wr < 0).sum())} negative)',
          len(lut) == int(nz.sum()) and all(w in lut for w in Wr[nz].tolist()))
    tag_p = np.array([lut[w] for w in Wr[nz].tolist()]); tr = tag_r[nz]
    if not ld:
        check(f'(3) straight: run tag = vertex-only tag for every score ({int(tr.sum())} tagged)', np.array_equal(tr, tag_p))
    else:
        check(f'(3) leg_diff: vertex-only tag implies run tag for every score ({int(tag_p.sum())} by vertices, '
              f'{int((tr & ~tag_p).sum())} more by legs dipping below)', not np.any(tag_p & ~tr))
    print(f'      share of H from below 1 mm (tau = 0, all gates): {rt["Hbelow"][:, 0].sum() / rt["H"][:, 0].sum():.4f}')
    # (4) limits
    r0 = wp(new, 3000.0, ld, ed).run(taus, zbelow=3000.0, **kw)
    r1 = wp(new, 3000.0, ld, ed).run(taus, zbelow=-1.0, **kw)
    check('(4) zbelow = zmed: Hbelow = 0', not np.any(r0['Hbelow']))
    check('(4) zbelow < 0: Hbelow = H', np.array_equal(r1['Hbelow'], r1['H']))
print(f'(1)-(4) {time.time() - t0:.0f} s', flush=True)

print('all ok' if ok_all else 'SOME CHECKS FAILED', f'({time.time() - t0:.0f} s)')
