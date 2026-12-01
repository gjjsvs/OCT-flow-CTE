"""Driver: plain-EHF and model-C inversions of gated MC data, one GPU job at a time (Claude, 30 Nov 2026).

Each case: (1) plain-EHF fit (CPU; start = an existing fit or the generic shape), (2) model-C fit (invert_model_c.py)
started from the plain-EHF estimate, with the frozen-path library, the n = 1 correction from model A and the
control-variate chain run per outer iteration. Cases run one after another (the model-C fits use the GPU).
Usage: python run_invert_c.py --cases blood ps5 ps10 [--thc 20] [--label _n26] [--outer 3] [--wide-chains 33554432]
       python run_invert_c.py --spec <json file with a list of case dicts>   (new geometries)
Case dict keys: name, medium, data, zfit, [zmod], lib, ctrue, [start], [lobe], [ehf_start].
--smooth-wide w1 [--smooth-from z0]: model-C fits with the wide part smoothed over gates (invert_model_c.smooth_matrix).
"""
import os, sys, json, time, argparse, subprocess

p = argparse.ArgumentParser()
p.add_argument('--cases', nargs='+', default=['blood', 'ps5', 'ps10'])
p.add_argument('--spec', default=None)
p.add_argument('--thc', type=float, default=20.0)
p.add_argument('--label', default='_n26')
p.add_argument('--outer', type=int, default=3)
p.add_argument('--maxit', type=int, default=15)
p.add_argument('--wide-chains', type=int, default=2 ** 25)
p.add_argument('--out', default='results_modelC/fits')
p.add_argument('--skip-ehf', action='store_true')
p.add_argument('--smooth-wide', type=float, default=0.0, help='passed to invert_model_c.py (0: off)')
p.add_argument('--smooth-from', type=float, default=1000.0)
p.add_argument('--lib-chunk', type=int, default=0, help='passed to invert_model_c.py (0: off)')
p.add_argument('--model-noise', type=float, default=0.0, help='passed to invert_model_c.py (0: off)')
p.add_argument('--generic', action='store_true', help='model C from the generic shape with depth continuation '
               '(instead of the plain-EHF estimate)')
a = p.parse_args()
PY = sys.executable
os.makedirs(a.out, exist_ok=True)
T = f'{a.thc:g}'
if a.spec:
    cases = json.load(open(a.spec))
else:
    old = {'blood': 'results_mcG12/fits/invg_blood_zg6000_cap15_GX_real_results_mcG12_0.49_z2000.npz',
           'ps5': 'results_mcG12/fits/invg_ps5_zg6000_cap15_GX_real_results_mcG12_z2000.npz',
           'ps10': 'results_mcG12/fits/invg_ps10_zg6000_cap15_GX_real_results_mcG12_z2000.npz'}
    cases = []
    for m in a.cases:
        lobe = m.startswith('ps')
        cases.append(dict(name=m, medium=m, data=f'results_mcG12/mcC_GX_{m}_zg6000_cap15.npz', zfit=2000.0,
                          lib=f'results_modelC/paths/paths_{m}_th{T}{a.label}.npz',
                          ctrue=f'results_modelC/modelC_{m}_th{T}{a.label}{"_lobe" if lobe else ""}.npz',
                          lobe=lobe, ehf_start=old[m]))
t0 = time.time()
for c in cases:
    tag = os.path.basename(c['data'])[len('mcC_GX_'):-4]
    z = f"{c['zfit']:g}"
    ehf = f"{a.out}/invc_{tag}_ehf_z{z}.npz"
    common = ['--data', c['data'], '--medium', c['medium'], '--zfit', z, '--out', a.out]
    if 'zmod' in c:
        common += ['--zmod', f"{c['zmod']:g}"]
    if not a.skip_ehf and not c.get('start') and not os.path.exists(ehf):
        cmd = [PY, '-u', 'invert_model_c.py', *common, '--model', 'ehf'] + (['--start', c['ehf_start']] if c.get('ehf_start')
                                                                           else ['--continuation'])
        print(f'{time.time() - t0:7.0f} s  {c["name"]}: plain EHF', flush=True)
        subprocess.check_call(cmd, stdout=open(f"{a.out}/run_ehf_{c['name']}.log", 'w'), stderr=subprocess.STDOUT)
    st = ['--continuation'] if a.generic else ['--start', c.get('start', ehf)]
    lab = a.label + ('g' if a.generic else '')
    cmd = [PY, '-u', 'invert_model_c.py', *common, '--model', 'C', '--thc', T, '--lib', c['lib'], *st,
           '--outer', str(a.outer), '--maxit', str(a.maxit), '--wide-chains', str(a.wide_chains), '--label', lab]
    if c.get('ctrue'):
        cmd += ['--ctrue', c['ctrue']]
    if c.get('lobe'):
        cmd += ['--lobe']
    if a.smooth_wide > 0:
        cmd += ['--smooth-wide', f'{a.smooth_wide:g}', '--smooth-from', f'{a.smooth_from:g}']
    if a.lib_chunk > 0:
        cmd += ['--lib-chunk', str(a.lib_chunk)]
    if a.model_noise > 0:
        cmd += ['--model-noise', f'{a.model_noise:g}']
    print(f'{time.time() - t0:7.0f} s  {c["name"]}: model C', flush=True)
    rc = subprocess.call(cmd, stdout=open(f"{a.out}/run_C_{c['name']}{lab}.log", 'w'), stderr=subprocess.STDOUT)
    print(f'{time.time() - t0:7.0f} s  {c["name"]}: model C exit {rc}', flush=True)
print(f'done in {time.time() - t0:.0f} s', flush=True)
