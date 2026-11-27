"""Forward runs of model A (EHF with path delay, ehf_delay.py) for PS 5/mm, PS 10/mm and blood (Claude, 26 Nov 2026).

For each medium: per plane z_j (spacing --dzp) the delay density D(z_j, u; tau) with the real-b kernel ('cum'), then
G(Z_g, tau) on a 10 um gate grid; also the plain EHF (same kernel) at Z = Z_g. Lags = those of the gated MC.
Optional --kind quad adds the quadratic-structure-function check (cum and exact).
Output: <out>/modelA_<medium>[_<kind>].npz with Zg, taus, G (gated, model A), Gehf (plain EHF at Z_g), planes Zp,
per-plane diagnostics (EHF value, mean and sd of u = sigma/2, fraction of weight with negative variance).
Runs one process per medium (Windows: no fork): python run_model_a.py --media ps5 ps10 blood --jobs 3
"""
import os, sys, time, argparse, subprocess
import numpy as np


def run_one(a, name):
    from invert_global import Medium, vtrue
    from ehf_delay import EHFdelay, gate_profile
    t0 = time.time()
    base = name.split('_')[0]
    med = Medium('blood', gk_alpha=a.gk_alpha, zdata=a.zmax) if base == 'blood' else Medium(base)
    v = vtrue(med.zc)
    taus = np.load(os.path.join(a.ref, f'mcC_GX_{base}.npz'))['taus']
    kinds = ['real'] if a.kind == 'real' else ['quad']
    step = max(1, int(round(a.dzp / med.dz)))
    js = np.arange(step - 1, med.nz, step)
    u = np.arange(-20.0, a.zmax + 0.5, 0.5)
    Zg = np.arange(10.0, a.zmax + 0.1, 10.0)
    res = {}
    for kind in kinds:
        E = EHFdelay(med.mus, med.g, med.dz, med.nz, kernel=med.table, kind=kind)
        Zp = E.Zb[js]
        D = np.zeros((len(js), len(taus), len(u)), np.float32); diag = np.zeros((len(js), len(taus), 4))
        for i, j in enumerate(js):
            D[i], diag[i] = E.delay_density(j, v, float(vtrue(Zp[i])), taus, u)
            if i % 10 == 0:
                print(f'{name} {kind}: plane {i + 1}/{len(js)} Z={Zp[i]:.0f} um, {time.time() - t0:.0f} s', flush=True)
        G = gate_profile(Zp, D.astype(float), u, Zg)
        C = np.nan_to_num(diag[:, :, 0])
        Gehf = np.array([[np.interp(z, Zp, C[:, it]) for it in range(len(taus))] for z in Zg])
        res.update({f'G_{kind}': G, f'Gehf_{kind}': Gehf, f'diag_{kind}': diag})
        if kind == 'quad' and a.exact:
            Dx = np.array([E.delay_density_exact(j, v, float(vtrue(Zp[i])), taus, u) for i, j in enumerate(js)])
            res['G_quad_exact'] = gate_profile(Zp, Dx, u, Zg)
    os.makedirs(a.out, exist_ok=True)
    tag = name if a.kind == 'real' else f'{name}_{a.kind}'
    np.savez(os.path.join(a.out, f'modelA_{tag}.npz'), Zg=Zg, taus=taus, Zp=E.Zb[js], mus=med.mus, g=med.g,
             gk_alpha=a.gk_alpha if base == 'blood' else np.nan, dzp=a.dzp, seconds=time.time() - t0, **res)
    print(f'{name}: done in {time.time() - t0:.0f} s', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--media', nargs='+', default=['ps5', 'ps10', 'blood'])
    p.add_argument('--out', default='results_modelA')
    p.add_argument('--ref', default='results_mcG', help='gated MC folder (lags only)')
    p.add_argument('--dzp', type=float, default=20.0, help='plane spacing (um)')
    p.add_argument('--zmax', type=float, default=2000.0)
    p.add_argument('--gk-alpha', type=float, default=0.49)
    p.add_argument('--kind', default='real', choices=['real', 'quad'])
    p.add_argument('--exact', action='store_true', help='with --kind quad: also the exact (Riccati) version')
    p.add_argument('--jobs', type=int, default=1)
    a = p.parse_args()
    if a.jobs > 1 and len(a.media) > 1:
        os.makedirs(os.path.join(a.out, 'logs'), exist_ok=True)
        env = dict(os.environ, OPENBLAS_NUM_THREADS='2', MKL_NUM_THREADS='2', OMP_NUM_THREADS='2')
        common = ['--out', a.out, '--ref', a.ref, '--dzp', str(a.dzp), '--zmax', str(a.zmax),
                  '--gk-alpha', str(a.gk_alpha), '--kind', a.kind] + (['--exact'] if a.exact else [])
        procs = []
        for m in a.media:
            cmd = [sys.executable, '-u', __file__] + common + ['--media', m, '--jobs', '1']
            log = open(os.path.join(a.out, 'logs', f'modelA_{m}_{a.kind}.log'), 'w')
            procs.append(subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, env=env))
        for pr in procs:
            pr.wait()
        print('exit codes', [pr.returncode for pr in procs])
    else:
        for m in a.media:
            run_one(a, m)
