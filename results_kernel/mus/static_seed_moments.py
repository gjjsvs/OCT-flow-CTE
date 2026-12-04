"""Seed spread of the six static libraries (seed 2 and 8-12) at (35, mu_2): W0 per chain and <Q> (true profile) per band;
where the seed-2 library lies against the other five (z with the sd of one library, times sqrt(1 + 1/5))."""
import os, sys
sys.path.insert(0, os.getcwd())
import numpy as np

BANDS = [(0, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000)]
L = []
for tag in ('mu35_35', 'mu35_17.5', 'mu35_0'):
    fs = [f'results_kernel/kc_n26_static_{tag}_moments.npz'] + [f'results_kernel/mus/kc_n22s{s}_static_{tag}_moments.npz' for s in (8, 9, 10, 11, 12)]
    Ms = [dict(np.load(f, allow_pickle=True)) for f in fs]
    nb = int(Ms[0]['nb']); Zc = float(Ms[0]['edges0']) + float(Ms[0]['dZ']) * (np.arange(nb) + 0.5)
    W, Q = [], []
    for M in Ms:
        s0 = M['S0'].sum(axis=0); q = M['SQ_true'].sum(axis=0)
        w = np.array([s0[(Zc > lo) & (Zc <= hi)].sum() for lo, hi in BANDS])
        W.append(w / int(M['nchain'])); Q.append(np.array([q[(Zc > lo) & (Zc <= hi)].sum() for lo, hi in BANDS]) / w)
    W, Q = np.array(W), np.array(Q)
    L.append(f'\n## {tag}: bands ' + ' / '.join(f'{lo / 1000:g}-{hi / 1000:g}' for lo, hi in BANDS) + ' mm')
    for nm, A in (('W0 per chain', W), ('<Q> true', Q)):
        o = A[1:]; m, sd = o.mean(0), o.std(0, ddof=1)
        L.append(f'{nm}: rel sd of one library (seeds 8-12) ' + ' '.join(f'{x:.3f}' for x in sd / m))
        L.append(f'  seed 2 / mean(8-12) ' + ' '.join(f'{x:.3f}' for x in A[0] / m)
                 + '   z ' + ' '.join(f'{x:+.1f}' for x in (A[0] - m) / (sd * np.sqrt(1.2))))
        L.append(f'  per seed (rel. to mean of 8-12): ' + '; '.join(' '.join(f'{x:.3f}' for x in r / m) for r in o))
        L.append(f'  mean of all six / mean(8-12): ' + ' '.join(f'{x:.3f}' for x in A.mean(0) / m))
open('results_kernel/mus/static_seed_moments.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('ok')
