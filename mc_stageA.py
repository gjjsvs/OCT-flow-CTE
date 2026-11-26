"""Stage A of the Monte Carlo verification: phase-space Monte Carlo (mc_core.py) with exactly the split-step
physics (paraxial rays, Gaussian small-angle kernel, scattering at the screen planes), in 2D (x, z) and 3D
(x, y, z), against the full-structure-function EHF model in the same geometry (ehf_core.py, geom 2d/3d) and
against the 2D split-step runs in results_focus.

Purpose: (1) validate the Monte Carlo code before changing the physics (stage B: exact 3D kinematics,
stage C: real phase functions); (2) quantify the 2D -> 3D change of the decorrelation rate over full depth.

Geometry, beam and flow are read from the independent-screen paraxial split-step runs in results_focus
(mus 1, 5, 10: dz 10 um, 2 mm; blood: dz 5 um, 0.6 mm).

Output in results_mc/:
  mc_<geom>_mus<m>.npz        Monte Carlo correlation per plane (reused unless --rerun)
  ehf_<geom>_mus<m>.npz       EHF model at the same planes (reused unless --rerun)
  mc_stageA.png               rate vs depth, MC/EHF rate and power ratios, 3D/2D rate ratio
  mc_stageA_g1.png            |g(tau)| at four depths, MC vs EHF, 2D and 3D
  SUMMARY_mc_stageA.md
Usage: python mc_stageA.py [--mus 1 5 10 35] [--geom 2d 3d] [--nphot 1000000] [--batch 262144]
                           [--stride 2] [--cpu] [--rerun] [--analyse]
"""
import os, glob, time, argparse
import numpy as np
from typing import Any
from ehf_core import EHF, get_xp, meta, rate, bands, medium_label
from mc_core import MC

p = argparse.ArgumentParser()
p.add_argument('--mus', type=float, nargs='+', default=[1.0, 5.0, 10.0, 35.0])
p.add_argument('--geom', nargs='+', default=['2d', '3d'])
p.add_argument('--nphot', type=int, default=1000000, help='photons per population (in and det)')
p.add_argument('--batch', type=int, default=262144)
p.add_argument('--stride', type=int, default=2, help='use every n-th backscattering plane')
p.add_argument('--src', default='results_focus')
p.add_argument('--out', default='results_mc')
p.add_argument('--seed', type=int, default=1)
p.add_argument('--cpu', action='store_true')
p.add_argument('--rerun', action='store_true')
p.add_argument('--analyse', action='store_true', help='only analyse existing files')
a = p.parse_args()
xp = get_xp(a.cpu)
os.makedirs(a.out, exist_ok=True)
GD = {'2d': 2, '3d': 3}


def splitstep_run(mus) -> dict[str, Any] | None:
    l = [f for f in sorted(glob.glob(os.path.join(a.src, f'mus{mus:g}_indep_nk1_*_ftrue.npz'))) if '_wide' not in f]
    if not l:
        return None
    z = np.load(l[0], allow_pickle=True)
    return dict(name=os.path.basename(l[0]), md=meta(z), taus=z['taus'], vz=z['vz'], zc=z['zc'],
                G=np.abs(z['acc'] / z['p0'][:, None]))


def defaults(mus) -> dict[str, Any]:
    blood = mus > 20
    g, dz, zmax = (0.96, 5.0, 600.0) if blood else (0.98, 10.0, 2000.0)
    nz = int(round(zmax / dz)); zc = (np.arange(nz) + 0.5) * dz
    return dict(g=g, dz=dz, nz=nz, w0=30.0, zf=1000.0, vz=5e3 * (1 - (2 * zc / 2000 - 1) ** 2),
                taus=np.concatenate([[0], np.logspace(np.log10(2e-6), np.log10(2e-2), 26)]))


res = {}
for mus in a.mus:
    ss = splitstep_run(mus); pr = defaults(mus)
    if ss is not None:
        md = ss['md']
        pr.update(g=md['g'], dz=md['dz'], nz=len(ss['zc']), w0=md['w0'], zf=md['zf'], vz=ss['vz'], taus=ss['taus'])
    else:
        print(f'mus={mus:g}: no split-step run found in {a.src}; using default geometry')
    planes = list(range(a.stride - 1, pr['nz'], a.stride))
    if pr['nz'] - 1 not in planes:
        planes.append(pr['nz'] - 1)
    R: dict[str, Any] = dict(pr=pr, ss=ss, planes=np.array(planes))
    for geom in a.geom:
        fmc = os.path.join(a.out, f'mc_{geom}_mus{mus:g}.npz')
        if os.path.exists(fmc) and not a.rerun:
            mc = dict(np.load(fmc)); print(f'mus={mus:g} {geom}: Monte Carlo loaded from {fmc}')
        elif a.analyse:
            print(f'mus={mus:g} {geom}: no Monte Carlo file, skipped'); continue
        else:
            t0 = time.time()
            M = MC(mus, pr['g'], pr['dz'], pr['nz'], pr['vz'], pr['w0'], pr['zf'], dim=GD[geom], xp=xp)
            print(f'mus={mus:g} g={pr["g"]:g} {geom}: Monte Carlo, {a.nphot} photons x 2, {len(planes)} planes, '
                  f'{M.nb} bins', flush=True)
            mc = M.run(planes, pr['taus'], a.nphot, a.batch, seed=a.seed + int(mus * 10) + GD[geom])
            mc['seconds'] = time.time() - t0; mc['nphot'] = a.nphot
            np.savez(fmc, **mc)
            print(f'  done in {mc["seconds"]:.0f} s; max lost fraction {mc["lost"].max():.2e}', flush=True)
        fm = os.path.join(a.out, f'ehf_{geom}_mus{mus:g}.npz')
        if os.path.exists(fm) and not a.rerun and np.array_equal(np.load(fm)['planes'], np.array(planes)):
            C = np.load(fm)['C']
        else:
            t0 = time.time()
            E = EHF(mus, pr['g'], pr['dz'], pr['nz'], pr['w0'], pr['zf'], 'true', xp, geom=geom)
            C = np.array([E.curve(j, pr['vz'], pr['taus'], ('full',))[0] for j in planes])
            np.savez(fm, C=C, planes=np.array(planes), taus=pr['taus'])
            print(f'mus={mus:g} {geom}: EHF model at {len(planes)} planes in {time.time() - t0:.0f} s', flush=True)
        Gm = np.abs(mc['G']) / mc['P0'][:, None]
        R[geom] = dict(Gm=Gm, rm=rate(Gm, pr['taus']), Pm=mc['P0'], Ge=C / C[:, :1], re=rate(C / C[:, :1], pr['taus']),
                       Pe=C[:, 0], lost=mc['lost'], sec=float(mc.get('seconds', np.nan)), nphot=int(mc.get('nphot', 0)))
    R['Z'] = (R['planes'] + 1) * pr['dz']
    res[mus] = R

# ---------------------------------------------------------------- figures
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

cols = sorted(res); nc = len(cols)
fig, ax = plt.subplots(4, nc, figsize=(4.6 * nc, 13), squeeze=False)
C2, C3 = 'tab:blue', 'tab:red'
for c, mus in enumerate(cols):
    R = res[mus]; pr = R['pr']; Z = R['Z'] / 1000; mz = mus * R['Z'] / 1000
    for row in range(4):
        A = ax[row, c]
        for lo, hi, nm in bands(pr['g']):
            A.axvspan(lo / mus, min(hi / mus, Z.max() * 1.02), color={'single': '#eee', 'weak': '#e3eedd', 'gap': '#f5ead6',
                      'EHF small-angle': '#dde6f4', 'transport': '#eadff0'}[nm], lw=0, zorder=0)
        A.set_xlim(0, Z.max() * 1.02)
    A = ax[0, c]
    if R['ss'] is not None:
        zs = (np.arange(len(R['ss']['zc'])) + 1) * pr['dz'] / 1000
        A.semilogy(zs, rate(R['ss']['G'], R['ss']['taus']), color='0.6', lw=1, label='split-step 2D (indep)')
    for geom, col in (('2d', C2), ('3d', C3)):
        if geom in R:
            A.semilogy(Z, R[geom]['re'], '-', color=col, lw=1.2, label=f'EHF full {geom.upper()}')
            A.semilogy(Z, R[geom]['rm'], 'o', color=col, ms=2.5, label=f'Monte Carlo {geom.upper()}')
    A.set_title(medium_label(mus, pr['g'])); A.set_ylabel('1/τc (1/s)'); A.legend(fontsize=7)
    A = ax[1, c]
    for geom, col in (('2d', C2), ('3d', C3)):
        if geom in R:
            A.plot(Z, R[geom]['rm'] / R[geom]['re'], 'o-', color=col, ms=2, lw=0.6, label=f'rate MC/EHF {geom.upper()}')
    A.axhspan(0.98, 1.02, color='0.85', zorder=0.5); A.axhline(1, color='k', lw=0.5)
    A.set_ylim(0.9, 1.1); A.set_ylabel('rate ratio'); A.legend(fontsize=7)
    A = ax[2, c]
    for geom, col in (('2d', C2), ('3d', C3)):
        if geom in R:
            A.plot(Z, R[geom]['Pm'] / R[geom]['Pe'], 'o-', color=col, ms=2, lw=0.6, label=f'power MC/EHF {geom.upper()}')
    A.axhspan(0.98, 1.02, color='0.85', zorder=0.5); A.axhline(1, color='k', lw=0.5)
    A.set_ylim(0.9, 1.1); A.set_ylabel('power ratio'); A.legend(fontsize=7)
    A = ax[3, c]
    if '2d' in R and '3d' in R:
        A.plot(Z, R['3d']['re'] / R['2d']['re'], '-', color='k', lw=1.2, label='EHF 3D/2D')
        A.plot(Z, R['3d']['rm'] / R['2d']['rm'], 'o', color='tab:green', ms=2.5, label='MC 3D/2D')
    A.axhline(1, color='k', lw=0.5); A.set_ylim(0, 1.2); A.set_ylabel('rate 3D / 2D'); A.set_xlabel('depth z (mm)')
    A.legend(fontsize=7)
fig.suptitle('Stage A: phase-space Monte Carlo vs full EHF (same physics), 2D and 3D; '
             'shading: single | weak | gap | EHF small-angle | transport')
fig.tight_layout(); fig.savefig(os.path.join(a.out, 'mc_stageA.png'), dpi=130); plt.close(fig)

fig, ax = plt.subplots(2, nc, figsize=(4.6 * nc, 7.5), squeeze=False)
for c, mus in enumerate(cols):
    R = res[mus]; t = R['pr']['taus'][1:] * 1e6; Z = R['Z']
    sel = [int(np.argmin(np.abs(Z - f * Z.max()))) for f in (0.1, 0.3, 0.6, 0.95)]
    for row, geom in enumerate(('2d', '3d')):
        A = ax[row, c]
        if geom not in R:
            continue
        for i, s in enumerate(sel):
            col = plt.cm.viridis(i / 3)
            A.semilogx(t, R[geom]['Ge'][s, 1:], '-', color=col, lw=1.2, label=f'z = {Z[s]:.0f} µm')
            A.semilogx(t, R[geom]['Gm'][s, 1:], 'o', color=col, ms=2.5)
        A.axhline(np.exp(-1), color='0.5', lw=0.5, ls=':')
        A.set_title(f'{medium_label(mus, R["pr"]["g"])}, {geom.upper()}', fontsize=9)
        A.set_ylim(-0.02, 1.02); A.set_ylabel('|g(τ)|'); A.legend(fontsize=7)
        if row == 1: A.set_xlabel('τ (µs)')
fig.suptitle('|g(τ)|: EHF full (lines) vs Monte Carlo (dots)')
fig.tight_layout(); fig.savefig(os.path.join(a.out, 'mc_stageA_g1.png'), dpi=130); plt.close(fig)

# ---------------------------------------------------------------- summary
L = ['# Stage A: phase-space Monte Carlo vs full EHF, 2D and 3D\n',
     'Monte Carlo with the split-step physics (paraxial rays, Gaussian small-angle kernel, scattering at the screen',
     'planes, independent in/out paths). Rate = 1/τ at the 1/e crossing of |g|; medians per regime band over the',
     f'planes used (stride {a.stride}). "-" = no finite rates in that band.\n']
for mus in cols:
    R = res[mus]; pr = R['pr']; mz = mus * R['Z'] / 1000
    L.append(f'## {medium_label(mus, pr["g"])}\n')
    for geom in ('2d', '3d'):
        if geom in R:
            L.append(f'- {geom.upper()} Monte Carlo: {R[geom]["nphot"]} photons per population, {R[geom]["sec"]:.0f} s, '
                     f'max fraction outside the bins {R[geom]["lost"].max():.1e}')
    L.append('\n| band | µs z | rate MC/EHF 2D | rate MC/EHF 3D | power MC/EHF 2D | power MC/EHF 3D | rate 3D/2D (EHF) | rate 3D/2D (MC) |')
    L.append('|---|---|---|---|---|---|---|---|')
    med = lambda x, m: f'{np.nanmedian(x[m]):.3f}' if m.any() and np.isfinite(x[m]).any() else '-'
    for lo, hi, nm in bands(pr['g']):
        m = (mz >= lo) & (mz < hi)
        if not m.any():
            continue
        g2, g3 = R.get('2d'), R.get('3d')
        cells = [med(g2['rm'] / g2['re'], m) if g2 else '-', med(g3['rm'] / g3['re'], m) if g3 else '-',
                 med(g2['Pm'] / g2['Pe'], m) if g2 else '-', med(g3['Pm'] / g3['Pe'], m) if g3 else '-',
                 med(g3['re'] / g2['re'], m) if g2 and g3 else '-', med(g3['rm'] / g2['rm'], m) if g2 and g3 else '-']
        L.append(f'| {nm} | {lo:g}-{min(hi, mz.max()):.3g} | ' + ' | '.join(cells) + ' |')
    if '2d' in R and '3d' in R:
        L.append('\n| z (µm) | µs z | EHF 2D | MC 2D | EHF 3D | MC 3D | 3D/2D (EHF) |')
        L.append('|---|---|---|---|---|---|---|')
        Z = R['Z']
        for s in sorted({int(np.argmin(np.abs(Z - f * Z.max()))) for f in (0.05, 0.1, 0.25, 0.5, 0.75, 0.95)}):
            q = R['3d']['re'][s] / R['2d']['re'][s]
            L.append(f'| {Z[s]:.0f} | {mus * Z[s] / 1000:.2f} | {R["2d"]["re"][s]:.0f} | {R["2d"]["rm"][s]:.0f} | '
                     f'{R["3d"]["re"][s]:.0f} | {R["3d"]["rm"][s]:.0f} | {q:.3f} |')
    L.append('')
open(os.path.join(a.out, 'SUMMARY_mc_stageA.md'), 'w', encoding='utf-8').write('\n'.join(L))
print('wrote', os.path.join(a.out, 'SUMMARY_mc_stageA.md'))
