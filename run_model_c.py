"""Forward runs of model C (model_c_path.py: wide events to all orders) for PS 5/mm, PS 10/mm and blood, true flow
profile (Claude, 27 Nov 2026). n = 1 (model A with b_<60) and the plain EHF are taken from results_modelB.
Output <out>/modelC_<medium>.npz: Zg (B grid, 50 um), taus, G (total = G1 + G2 + G3 + G4p), G1, G2, G3, G4p (n >= 4),
se (standard errors at tau = 0 of G2, G3, G4p from batch scatter), Gehf, mean_order, nchain, seconds.
Usage: python run_model_c.py --media ps5 ps10 blood [--nchain 16777216]
"""
import os, time, argparse
import numpy as np


def run_one(a, name):
    from invert_global import Medium, vtrue
    from ehf_core import NIDX, LAM0
    from model_c_path import WidePaths
    t0 = time.time()
    if name.startswith('blood'):
        from phasefn import GK, _TH
        pdf = GK.matched(a.gk_alpha, 0.96).pdf(_TH); med = Medium('blood', a.gk_alpha, zdata=a.zmax)
    else:
        from phasefn import mie_table
        n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
        pdf = mie_table(4.0, n_ps, NIDX, LAM0, cv=0.02).p; med = Medium(name)
    B = np.load(os.path.join(a.modelb, f'modelB_{name}.npz'))
    taus, Zg = B['taus'], B['Zg']
    assert float(B['thc']) == a.thc
    C = WidePaths(med.mus, pdf, vtrue, thc_deg=a.thc, zmed=2000.0)
    print(f'{name}: mu_w {C.muw * 1e3:.4f}/mm, wide fraction {C.wide_frac:.5f} (1 - b_f(0) = {1 - C.bf0:.5f})', flush=True)
    r = C.run(taus, nchain=a.nchain, batch=a.batch, Lmax=2 * a.zmax + 100.0, dZ=a.dZ, seed=a.seed,
              log=lambda s: print(f'{name}: {s}, {time.time() - t0:.0f} s', flush=True))
    ix = np.array([int(np.argmin(np.abs(r['Zc'] - z))) for z in Zg])
    assert np.allclose(r['Zc'][ix], Zg)
    H = r['H'][:, :, ix]                                                   # (3, tau, Zg)
    se = r['Hb'][:, :, ix].std(axis=0) / np.sqrt(r['Hb'].shape[0])        # (3, Zg)
    G2, G3, G4p = (H[c].T for c in range(3))
    os.makedirs(a.out, exist_ok=True)
    np.savez(os.path.join(a.out, f'modelC_{name}.npz'), Zg=Zg, taus=taus, G=B['G1'] + G2 + G3 + G4p, G1=B['G1'],
             G2=G2, G3=G3, G4p=G4p, se=se, Gehf=B['Gehf'], G2B=B['G2'], G3B=B['G3'], mean_order=r['mean_order'],
             nchain=a.nchain, dZ=a.dZ, thc=a.thc, mus=med.mus, seconds=time.time() - t0)
    print(f'{name}: done in {time.time() - t0:.0f} s, mean wide order (n >= 2) {r["mean_order"]:.2f}', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--media', nargs='+', default=['ps5', 'ps10', 'blood'])
    p.add_argument('--out', default='results_modelC')
    p.add_argument('--modelb', default='results_modelB')
    p.add_argument('--zmax', type=float, default=2000.0)
    p.add_argument('--thc', type=float, default=60.0)
    p.add_argument('--dZ', type=float, default=50.0, help='Z_g bin width; bins centred on the model B grid')
    p.add_argument('--nchain', type=int, default=2 ** 24)
    p.add_argument('--batch', type=int, default=2 ** 16)
    p.add_argument('--seed', type=int, default=1)
    p.add_argument('--gk-alpha', type=float, default=0.49)
    a = p.parse_args()
    for m in a.media:
        run_one(a, m)
