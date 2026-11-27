"""Forward runs of model B (model_b.py: model A with b_<60 + 2 and 3 wide events) for PS 5/mm, PS 10/mm and blood,
true flow profile (Claude, 26 Nov 2026). Gate depths every --dzc um. Output <out>/modelB_<medium>.npz with Zg, taus,
G (total), G1 (model A part, b_<60), G2, G3, Gehf (plain EHF, forward-hemisphere b, Z = Z_g).
Usage: python run_model_b.py --media ps5 ps10 blood --jobs 3
"""
import os, sys, time, argparse, subprocess
import numpy as np


def run_one(a, name):
    from invert_global import Medium, vtrue
    from ehf_core import NIDX, LAM0
    from ehf_delay import EHFdelay, gate_profile
    from ehf_fast import EHFfast
    from model_b import WideEvents
    t0 = time.time()
    blood = name.startswith('blood')
    if blood:
        from phasefn import GK, _TH
        pdf = GK.matched(a.gk_alpha, 0.96).pdf(_TH); med = Medium('blood', a.gk_alpha, zdata=a.zmax)
    else:
        from phasefn import mie_table
        n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
        pdf = mie_table(4.0, n_ps, NIDX, LAM0, cv=0.02).p; med = Medium(name)
    v = vtrue(med.zc)
    taus = np.load(os.path.join(a.ref, f'mcC_GX_{name}.npz'))['taus']
    WE = WideEvents(med.mus, pdf, vtrue, thc_deg=a.thc, zmed=2000.0)
    E = EHFdelay(med.mus, med.g, med.dz, med.nz, kernel=(WE.rho, WE.bf), kind='real')
    step = max(1, int(round(a.dzp / med.dz)))
    js = np.arange(step - 1, int(round(a.zmax / med.dz)), step)
    u = np.arange(-20.0, a.zmax + 0.5, 0.5)
    Zp = E.Zb[js]
    D = np.zeros((len(js), len(taus), len(u)))
    for i, j in enumerate(js):
        D[i] = E.delay_density(j, v, float(vtrue(Zp[i])), taus, u)[0]
        if i % 20 == 0:
            print(f'{name} n=1 plane {i + 1}/{len(js)}, {time.time() - t0:.0f} s', flush=True)
    Zg = np.arange(a.dzc, a.zmax + 0.1, a.dzc)
    G1 = gate_profile(Zp, D, u, Zg)
    G2 = np.zeros_like(G1); G3 = np.zeros_like(G1)
    for i, zg in enumerate(Zg):
        G2[i] = WE.G(2, zg, taus, a.npts)[0]
        G3[i] = WE.G(3, zg, taus, a.npts, seed=1)[0]
        if i % 5 == 0:
            print(f'{name} wide events Zg={zg:.0f}: G2/G1 {G2[i, 0] / G1[i, 0]:.3f} G3/G1 {G3[i, 0] / G1[i, 0]:.3f}, '
                  f'{time.time() - t0:.0f} s', flush=True)
    Eh = EHFfast(med.mus, med.g, med.dz, med.nz, kernel=med.table)
    Gehf = np.array([Eh.curve(int(round(z / med.dz)) - 1, v, float(vtrue(z)), taus) for z in Zg])
    os.makedirs(a.out, exist_ok=True)
    np.savez(os.path.join(a.out, f'modelB_{name}.npz'), Zg=Zg, taus=taus, G=G1 + G2 + G3, G1=G1, G2=G2, G3=G3,
             Gehf=Gehf, thc=a.thc, npts=a.npts, mus=med.mus, g=med.g, seconds=time.time() - t0)
    print(f'{name}: done in {time.time() - t0:.0f} s', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--media', nargs='+', default=['ps5', 'ps10', 'blood'])
    p.add_argument('--out', default='results_modelB')
    p.add_argument('--ref', default='results_mcG')
    p.add_argument('--dzp', type=float, default=20.0)
    p.add_argument('--dzc', type=float, default=50.0)
    p.add_argument('--zmax', type=float, default=2000.0)
    p.add_argument('--thc', type=float, default=60.0)
    p.add_argument('--npts', type=int, default=2 ** 14)
    p.add_argument('--gk-alpha', type=float, default=0.49)
    p.add_argument('--jobs', type=int, default=1)
    a = p.parse_args()
    if a.jobs > 1 and len(a.media) > 1:
        os.makedirs(os.path.join(a.out, 'logs'), exist_ok=True)
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1')
        common = ['--out', a.out, '--ref', a.ref, '--dzp', str(a.dzp), '--dzc', str(a.dzc), '--zmax', str(a.zmax),
                  '--thc', str(a.thc), '--npts', str(a.npts), '--gk-alpha', str(a.gk_alpha)]
        procs = []
        for m in a.media:
            log = open(os.path.join(a.out, 'logs', f'modelB_{m}.log'), 'w')
            procs.append(subprocess.Popen([sys.executable, '-u', __file__] + common + ['--media', m, '--jobs', '1'],
                                          stdout=log, stderr=subprocess.STDOUT, env=env))
        for pr in procs:
            pr.wait()
        print('exit codes', [pr.returncode for pr in procs])
    else:
        for m in a.media:
            run_one(a, m)
