"""Inversion with angle-dependent backscatter by iterated correction (Claude, 26 Nov 2026).

The EHF with the backscatter lobe (ehf_backscatter.EHFback, panel quadrature) costs ~100 plain EHF evaluations, too
slow inside the global fit. Instead:
  1. C(Z, tau) = |g_lobe| / |g_EHF|, both computed with the CURRENT velocity estimate (start: plain-EHF global fit;
     no knowledge of the true profile), on planes every `dzc` um; C = 1 at Z = 0; linear interpolation in Z.
  2. Corrected data G / C written as mode 'GXL<it>' to results_mcG_lobe/, then refitted with the plain EHF
     (invert_global.py), which is equivalent to fitting g_EHF * C with C held fixed.
  3. Repeat with the new estimate.
Usage: python iterate_lobe.py <medium> <start invg npz> <iterations> [zfit] [stride] [procs] [src_dir] [src_tag] [out_dir]
  e.g. python iterate_lobe.py ps5 results_invgated/invg_ps5_GX_real_results_mcG.npz 1 0 2 2
  src_dir/src_tag: gated MC data <src_dir>/mcC_GX_<src_tag>.npz (default results_mcG, <medium>);
  corrected data go to <src_dir>_lobe, fits to out_dir (default results_invgated).
"""
import sys, os, math, subprocess, time
import numpy as np
from invert_global import Medium
from ehf_backscatter import EHFback, lobe_from_pf, lobe_kernel, panel_nodes
from phasefn import mie_table, GK
from mc_core import LAM0, NIDX

name, start, nit = sys.argv[1], sys.argv[2], int(sys.argv[3])
zfit = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
stride = sys.argv[5] if len(sys.argv) > 5 else '2'
procs = sys.argv[6] if len(sys.argv) > 6 else '1'
src_dir = sys.argv[7] if len(sys.argv) > 7 else 'results_mcG'
src_tag = sys.argv[8] if len(sys.argv) > 8 else name
outdir = sys.argv[9] if len(sys.argv) > 9 else 'results_invgated'
lobe_dir = src_dir + '_lobe'
dzc = 100.0
k = 2 * math.pi * NIDX / LAM0
blood = name.startswith('blood')
if blood:
    pf = GK.matched(0.49, 0.96); med = Medium('blood', 0.49, zdata=2000.0)
else:
    n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
    pf = mie_table(4.0, n_ps, NIDX, LAM0, cv=0.02); med = Medium(name)
EB = EHFback(med.mus, med.g, med.dz, med.nz, kernel=med.table)
nodes_lobe = panel_nodes(lobe_kernel(*lobe_from_pf(pf, k)), nang=2, panel=1.0, npan=3)
src = np.load(f'{src_dir}/mcC_GX_{src_tag}.npz', allow_pickle=True)
os.makedirs(lobe_dir, exist_ok=True); os.makedirs(outdir, exist_ok=True)
est = np.load(start)
zmax = zfit if zfit > 0 else min(float(src['Z'].max()), 2000.0)
for it in range(1, nit + 1):
    t0 = time.time()
    vz = np.interp(med.zc, est['zc'], est['v_est'])
    Zc = np.arange(dzc / 2, zmax + 1e-6, dzc)
    taus = src['taus']; C = np.ones((len(Zc) + 1, len(taus)))
    for i, z in enumerate(Zc):
        j = int(round(z / med.dz)) - 1; vp = float(np.interp(z, med.zc, vz))
        EB.nodes = [(1.0, 0.0, 0.0)]; G0 = EB.curve(j, vz, vp, taus)
        EB.nodes = nodes_lobe; GL = EB.curve(j, vz, vp, taus)
        C[i + 1] = np.clip((np.abs(GL) / abs(GL[0])) / np.maximum(np.abs(G0) / abs(G0[0]), 1e-12), 0.0, 10.0)
    Zn = np.concatenate([[0.0], Zc])
    Cd = np.array([[np.interp(z, Zn, C[:, t]) for t in range(len(taus))] for z in src['Z']])   # flat beyond zmax
    out = {kk: src[kk] for kk in src.files}
    out['G'] = src['G'] / Cd; out['corr'] = Cd; out['corr_Z'] = Zn; out['corr_C'] = C
    tag = f'GXL{it}'
    np.savez(f'{lobe_dir}/mcC_{tag}_{src_tag}.npz', **out)
    print(f'iteration {it}: correction computed in {time.time() - t0:.0f} s; C at tau_1/e-ish, Z = 0.5/1/1.5 mm: ' +
          ' '.join(f'{np.interp(z, Zn, C[:, 20]):.3f}' for z in (500, 1000, 1500)), flush=True)
    case = f'{src_tag}:{tag}:real:{lobe_dir}' + (':0.49' if blood else '')
    cmd = [sys.executable, 'invert_global.py', '--cases', case, '--stride', stride, '--maxit', '15', '--procs', procs,
           '--out', outdir] + ['--zfit', f'{zfit if zfit > 0 else zmax:g}']
    subprocess.check_call(cmd)
    fn = f'{outdir}/invg_{case.replace(":", "_")}_z{(zfit if zfit > 0 else zmax):g}.npz'
    est = np.load(fn)
    print(f'iteration {it}: fit -> {fn}', flush=True)
