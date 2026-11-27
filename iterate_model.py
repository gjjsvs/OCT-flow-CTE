"""Inversion with model A or B by iterated correction of the gated data (Claude, 26 Nov 2026; cf. iterate_lobe.py).

Models A (ehf_delay: EHF + path delay) and B (model_b: A with b_<60 + 2 and 3 wide events) are too slow inside the
global LM fit. As in iterate_lobe.py:
  1. D(Z_g, tau) = |g_model| - |g_EHF| at the CURRENT velocity estimate (start: plain-EHF global fit; the true profile
     is not used), on gate depths every --dzc um; D = 0 at Z = 0; linear interpolation in Z. (A ratio, as in
     iterate_lobe.py, is ill-conditioned where both curves have decorrelated: it reached the clip value 10 in blood.)
  2. Data |g| - D written to <src_dir>_<model>/mcC_GX<model><it>_<tag>.npz, refitted with the plain EHF (invert_global.py),
     i.e. a fit of g_EHF + D with D held fixed.
  3. Repeat with the new estimate.
Usage: python iterate_model.py <A|B> <medium> <start invg npz> <iterations> [--zfit Z] [--stride 2] [--procs 2]
       [--src results_mcG] [--out results_modelfits]
"""
import os, sys, time, argparse, subprocess
import numpy as np
from invert_global import Medium, vtrue
from ehf_core import NIDX, LAM0
from ehf_delay import EHFdelay, gate_profile
from ehf_fast import EHFfast


def forward(model, med, pdf, vz_layers, vfun, taus, Zc, zmax, dzp=20.0, npts=2 ** 14):
    """|g| of the model and of the plain EHF at gate depths Zc for the velocity profile (layers vz, function vfun)."""
    step = max(1, int(round(dzp / med.dz)))
    js = np.arange(step - 1, int(round(zmax / med.dz)), step)
    u = np.arange(-20.0, zmax + 0.5, 0.5)
    if model == 'A':
        E = EHFdelay(med.mus, med.g, med.dz, med.nz, kernel=med.table, kind='real')
    else:
        from model_b import WideEvents
        WE = WideEvents(med.mus, pdf, vfun, thc_deg=60.0, zmed=2000.0)
        E = EHFdelay(med.mus, med.g, med.dz, med.nz, kernel=(WE.rho, WE.bf), kind='real')
    Zp = E.Zb[js]
    D = np.zeros((len(js), len(taus), len(u))); C0 = np.zeros((len(js), len(taus)))
    for i, j in enumerate(js):
        D[i], dg = E.delay_density(j, vz_layers, float(vfun(Zp[i])), taus, u)
        C0[i] = np.nan_to_num(dg[:, 0])
    G = gate_profile(Zp, D, u, Zc)
    if model == 'B':
        for i, zg in enumerate(Zc):
            G[i] += WE.G(2, zg, taus, npts)[0] + WE.G(3, zg, taus, npts)[0]
    Eh = EHFfast(med.mus, med.g, med.dz, med.nz, kernel=med.table)
    Gh = np.array([Eh.curve(int(round(z / med.dz)) - 1, vz_layers, float(vfun(z)), taus) for z in Zc])
    return np.abs(G) / np.abs(G[:, :1]), Gh / Gh[:, :1], G, Gh


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('model', choices=['A', 'B'])
    p.add_argument('medium')
    p.add_argument('start')
    p.add_argument('nit', type=int)
    p.add_argument('--zfit', type=float, default=0.0)
    p.add_argument('--stride', default='2')
    p.add_argument('--procs', default='1')
    p.add_argument('--src', default='results_mcG')
    p.add_argument('--tag', default=None, help='source tag (default: medium)')
    p.add_argument('--out', default='results_modelfits')
    p.add_argument('--dzc', type=float, default=100.0)
    a = p.parse_args()
    tag = a.tag or a.medium
    blood = a.medium.startswith('blood')
    if blood:
        from phasefn import GK, _TH
        pf = GK.matched(0.49, 0.96); pdf = pf.pdf(_TH); med = Medium('blood', 0.49, zdata=2000.0)
    else:
        from phasefn import mie_table
        n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
        pdf = mie_table(4.0, n_ps, NIDX, LAM0, cv=0.02).p; med = Medium(a.medium)
    src = np.load(f'{a.src}/mcC_GX_{tag}.npz', allow_pickle=True)
    corr_dir = f'{a.src}_{a.model}'
    os.makedirs(corr_dir, exist_ok=True); os.makedirs(a.out, exist_ok=True)
    est = np.load(a.start)
    zmax = a.zfit if a.zfit > 0 else min(float(src['Z'].max()), 2000.0)
    taus = src['taus']
    for it in range(1, a.nit + 1):
        t0 = time.time()
        vz = np.interp(med.zc, est['zc'], est['v_est'])
        vfun = lambda z, vz=vz: np.interp(np.asarray(z, float), med.zc, vz, left=0.0, right=float(vz[-1]))
        Zc = np.arange(a.dzc / 2, zmax + 1e-6, a.dzc)
        gm, gh, G, Gh = forward(a.model, med, pdf, vz, vfun, taus, Zc, zmax)
        # additive correction (a ratio |g_model|/|g_EHF| is ill-conditioned where both have decorrelated):
        # |g|_corr = |g_data| - (|g_model| - |g_EHF|); the imaginary part (MC noise estimate) is kept
        C = np.zeros((len(Zc) + 1, len(taus)))
        C[1:] = gm - gh
        Zn = np.concatenate([[0.0], Zc])
        Cd = np.array([[np.interp(z, Zn, C[:, t]) for t in range(len(taus))] for z in src['Z']])
        out = {kk: src[kk] for kk in src.files}
        G0 = src['G'][:, :1]; gn = src['G'] / G0
        out['G'] = G0 * (np.clip(np.abs(gn) - Cd, 1e-4, None) + 1j * np.imag(gn))
        out['corr'] = Cd; out['corr_Z'] = Zn; out['corr_C'] = C
        out['model_G'] = G; out['ehf_G'] = Gh; out['model_Z'] = Zc
        mode = f'GX{a.model}{it}'
        np.savez(f'{corr_dir}/mcC_{mode}_{tag}.npz', **out)
        print(f'{a.model} iteration {it}: correction in {time.time() - t0:.0f} s; |g_model|-|g_EHF| at tau index 20, Z = 0.5/1/1.5 mm: '
              + ' '.join(f'{np.interp(z, Zn, C[:, 20]):.3f}' for z in (500, 1000, 1500)), flush=True)
        case = f'{tag}:{mode}:real:{corr_dir}' + (':0.49' if blood else '')
        cmd = [sys.executable, 'invert_global.py', '--cases', case, '--stride', a.stride, '--maxit', '15',
               '--procs', a.procs, '--out', a.out, '--zfit', f'{zmax:g}']
        subprocess.check_call(cmd)
        fn = f'{a.out}/invg_{case.replace(":", "_")}_z{zmax:g}.npz'
        est = np.load(fn)
        print(f'{a.model} iteration {it}: fit -> {fn}', flush=True)
