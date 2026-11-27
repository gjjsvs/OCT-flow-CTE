"""Forward runs of model C (model_c_path.py: wide events to all orders) for PS 5/mm, PS 10/mm and blood, true flow
profile, for one or more split angles theta_c (Claude, 27 Nov 2026).

Stages (default 'all' runs them as separate processes and then combines):
  n1     CPU: n = 1 term = model A (ehf_delay, Gaussian-cumulant delay) with the forward kernel b_<theta_c, and the
         plain EHF; -> <out>/n1_<medium>_th<thc>.npz. One process per (medium, theta_c), --jobs in parallel.
  wide   GPU: wide-event chains (orders n >= 2); -> <out>/wide_<medium>_th<thc>.npz, plus the pruned path library of
         the first --nstore chains in <out>/paths/paths_<medium>_th<thc>.npz (frozen paths for inversion), checked
         against the run's own histogram of the same chains. One process, serial over media and angles.
  combine -> <out>/modelC_<medium>_th<thc>.npz: Zg (50 um), taus, G = G1 + G2 + G3 + G4p, G1, G2, G3, G4p, se (tau = 0
         standard errors of G2, G3, G4p), Gehf, thc, mean_order, wide_frac.
The first run (26-27 Nov, theta_c = 60 with G1 taken from results_modelB) is modelC_<medium>.npz; not overwritten.
Usage: python run_model_c.py --media ps5 ps10 blood --thc 60 45 30 20 --jobs 12
"""
import os, sys, time, argparse, subprocess
import numpy as np


def _medium(name, gk_alpha, zmax):
    from invert_global import Medium
    from ehf_core import NIDX, LAM0
    if name.startswith('blood'):
        from phasefn import GK, _TH
        return GK.matched(gk_alpha, 0.96).pdf(_TH), Medium('blood', gk_alpha, zdata=zmax)
    from phasefn import mie_table
    n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
    return mie_table(4.0, n_ps, NIDX, LAM0, cv=0.02).p, Medium(name)


def _tag(name, thc):
    return f'{name}_th{thc:g}'


def stage_n1(a, name, thc):
    from invert_global import vtrue
    from ehf_delay import EHFdelay, gate_profile
    from ehf_fast import EHFfast
    from model_b import kernel_cut
    t0 = time.time()
    pdf, med = _medium(name, a.gk_alpha, a.zmax)
    taus = np.load(os.path.join(a.ref, f'mcC_GX_{name}{a.suffix}.npz'))['taus']
    v = vtrue(med.zc)
    rho, bf = kernel_cut(pdf, thc)
    E = EHFdelay(med.mus, med.g, med.dz, med.nz, kernel=(rho, bf), kind='real')
    step = max(1, int(round(a.dzp / med.dz)))
    js = np.arange(step - 1, int(round(a.zmax / med.dz)), step)
    u = np.arange(-20.0, a.zmax + 0.5, 0.5)
    Zp = E.Zb[js]
    D = np.zeros((len(js), len(taus), len(u)))
    for i, j in enumerate(js):
        D[i] = E.delay_density(j, v, float(vtrue(Zp[i])), taus, u)[0]
        if i % 20 == 0:
            print(f'{name} thc {thc:g} n=1 plane {i + 1}/{len(js)}, {time.time() - t0:.0f} s', flush=True)
    Zg = np.arange(a.dzc, a.zmax + 0.1, a.dzc)
    G1 = gate_profile(Zp, D, u, Zg)
    Eh = EHFfast(med.mus, med.g, med.dz, med.nz, kernel=med.table)
    Gehf = np.array([Eh.curve(int(round(z / med.dz)) - 1, v, float(vtrue(z)), taus) for z in Zg])
    np.savez(os.path.join(a.out, f'n1_{_tag(name, thc)}.npz'), Zg=Zg, taus=taus, G1=G1, Gehf=Gehf, thc=thc,
             bf0=bf[0], seconds=time.time() - t0)
    print(f'{name} thc {thc:g} n=1 done in {time.time() - t0:.0f} s', flush=True)


def stage_wide(a, name, thc):
    from invert_global import vtrue
    from model_c_path import WidePaths
    t0 = time.time()
    pdf, med = _medium(name, a.gk_alpha, a.zmax)
    taus = np.load(os.path.join(a.ref, f'mcC_GX_{name}{a.suffix}.npz'))['taus']
    C = WidePaths(med.mus, pdf, vtrue, thc_deg=thc, zmed=a.zmax)
    tag = _tag(name, thc)
    print(f'{tag}: mu_w {C.muw * 1e3:.4f}/mm, wide fraction {C.wide_frac:.5f} (1 - b_f(0) = {1 - C.bf0:.5f})', flush=True)
    r = C.run(taus, nchain=a.nchain, batch=a.batch, Lmax=2 * a.zmax + 100.0, dZ=a.dZ, seed=a.seed, nstore=a.nstore,
              log=lambda s: print(f'{tag}: {s}, {time.time() - t0:.0f} s', flush=True))
    se = r['Hb'].std(axis=0) / np.sqrt(r['Hb'].shape[0])
    extra = {}
    if 'paths' in r:
        args = (r['edges0'], r['dZ'], r['nb'])
        P = r['paths']; Hs = r['Hs'].sum(axis=0)
        E = C.eval_paths(P, vtrue, taus, *args).sum(axis=0)
        Pp = C.prune_paths(P, *args, frac=a.frac)
        Ep = C.eval_paths(Pp, vtrue, taus, *args).sum(axis=0)
        sc = np.abs(Hs).max()
        extra = dict(lib_err_unpruned=np.abs(E - Hs).max() / sc, lib_err_pruned=np.abs(Ep - Hs).max() / sc,
                     lib_vertices=len(P['z']), lib_vertices_pruned=len(Pp['z']), lib_nchain=P['nchain'], Hs=r['Hs'])
        os.makedirs(os.path.join(a.out, 'paths'), exist_ok=True)
        np.savez(os.path.join(a.out, 'paths', f'paths_{tag}.npz'), gid=Pp['gid'].astype(np.int32), n=Pp['n'].astype(np.int16),
                 z=Pp['z'], ell=Pp['ell'], sxo=Pp['sxo'], W=Pp['W'].astype(np.float32), Zg=Pp['Zg'],
                 nchain=Pp['nchain'], edges0=r['edges0'], dZ=r['dZ'], nb=r['nb'], thc=thc, frac=a.frac,
                 mus=med.mus, seed=a.seed, taus=taus)
        print(f'{tag}: library {len(P["z"])} -> {len(Pp["z"])} vertices; max |eval - run| / max: unpruned '
              f'{extra["lib_err_unpruned"]:.1e}, pruned {extra["lib_err_pruned"]:.1e}', flush=True)
    np.savez(os.path.join(a.out, f'wide_{tag}.npz'), Zc=r['Zc'], H=r['H'], se=se, taus=taus, thc=thc,
             mean_order=r['mean_order'], wide_frac=r['wide_frac'], nchain=a.nchain, dZ=a.dZ, seed=a.seed,
             seconds=time.time() - t0, **extra)
    print(f'{tag}: wide done in {time.time() - t0:.0f} s, mean wide order (n >= 2) {r["mean_order"]:.2f}', flush=True)


def stage_combine(a, name, thc):
    tag = _tag(name, thc)
    N = np.load(os.path.join(a.out, f'n1_{tag}.npz')); W = np.load(os.path.join(a.out, f'wide_{tag}.npz'))
    Zg = N['Zg']
    ix = np.array([int(np.argmin(np.abs(W['Zc'] - z))) for z in Zg])
    assert np.allclose(W['Zc'][ix], Zg)
    H = W['H'][:, :, ix]
    G2, G3, G4p = (H[c].T for c in range(3))
    np.savez(os.path.join(a.out, f'modelC_{tag}.npz'), Zg=Zg, taus=N['taus'], G=N['G1'] + G2 + G3 + G4p,
             G1=N['G1'], G2=G2, G3=G3, G4p=G4p, se=W['se'][:, ix], Gehf=N['Gehf'], thc=thc,
             mean_order=W['mean_order'], wide_frac=W['wide_frac'], nchain=W['nchain'])
    print(f'{tag}: combined', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--stage', default='all', choices=['all', 'n1', 'wide', 'combine'])
    p.add_argument('--media', nargs='+', default=['ps5', 'ps10', 'blood'])
    p.add_argument('--thc', nargs='+', type=float, default=[60.0])
    p.add_argument('--out', default='results_modelC')
    p.add_argument('--ref', default='results_mcG12')
    p.add_argument('--suffix', default='_zg6000_cap15')
    p.add_argument('--zmax', type=float, default=2000.0)
    p.add_argument('--dzp', type=float, default=20.0, help='plane spacing of the n = 1 delay densities')
    p.add_argument('--dzc', type=float, default=50.0, help='gate spacing of the output')
    p.add_argument('--dZ', type=float, default=50.0, help='Z_g bin width of the chains; bins centred on the output grid')
    p.add_argument('--nchain', type=int, default=2 ** 24)
    p.add_argument('--batch', type=int, default=2 ** 16)
    p.add_argument('--nstore', type=int, default=2 ** 22, help='chains kept in the path library (0: none)')
    p.add_argument('--frac', type=float, default=0.999, help='weight fraction kept per Z_g bin in the library')
    p.add_argument('--seed', type=int, default=1)
    p.add_argument('--gk-alpha', type=float, default=0.49)
    p.add_argument('--jobs', type=int, default=12, help='parallel n1 processes')
    a = p.parse_args()
    os.makedirs(os.path.join(a.out, 'logs'), exist_ok=True)
    pairs = [(m, t) for t in a.thc for m in a.media]
    if a.stage != 'all':
        fn = dict(n1=stage_n1, wide=stage_wide, combine=stage_combine)[a.stage]
        for m, t in pairs:
            fn(a, m, t)
        sys.exit(0)
    t0 = time.time()
    common = ['--out', a.out, '--ref', a.ref, '--suffix', a.suffix, '--zmax', str(a.zmax), '--dzp', str(a.dzp),
              '--dzc', str(a.dzc), '--dZ', str(a.dZ), '--nchain', str(a.nchain), '--batch', str(a.batch),
              '--nstore', str(a.nstore), '--frac', str(a.frac), '--seed', str(a.seed), '--gk-alpha', str(a.gk_alpha)]
    env1 = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1')
    logs = os.path.join(a.out, 'logs')
    thc_args = [f'{t:g}' for t in a.thc]
    gpu = subprocess.Popen([sys.executable, '-u', __file__, '--stage', 'wide', '--media', *a.media, '--thc', *thc_args]
                           + common, stdout=open(os.path.join(logs, 'wide.log'), 'w'), stderr=subprocess.STDOUT)
    queue = list(pairs); running = []; codes = {}
    while queue or running:
        while queue and len(running) < a.jobs:
            m, t = queue.pop(0)
            lg = open(os.path.join(logs, f'n1_{_tag(m, t)}.log'), 'w')
            running.append(((m, t), subprocess.Popen([sys.executable, '-u', __file__, '--stage', 'n1', '--media', m,
                                                      '--thc', f'{t:g}'] + common, stdout=lg, stderr=subprocess.STDOUT,
                                                     env=env1)))
        time.sleep(5)
        for item in list(running):
            if item[1].poll() is not None:
                codes[item[0]] = item[1].returncode; running.remove(item)
    gpu.wait()
    print('n1 exit codes', codes, '; wide exit code', gpu.returncode, f'; {time.time() - t0:.0f} s', flush=True)
    if gpu.returncode == 0 and all(c == 0 for c in codes.values()):
        for m, t in pairs:
            stage_combine(a, m, t)
