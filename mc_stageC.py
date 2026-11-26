"""Stage C of the Monte Carlo verification (3D, exact kinematics): realistic phase functions.

Media (geometry, beam and flow as in results_focus):
  ps     4 um polystyrene spheres in the model medium (n_m = 1.326 as in the simulations; n_PS(1310 nm) = 1.5744 from
         the Cauchy fit of Ma et al., Phys Med Biol 48, 4165 (2003), valid 390-1310 nm), size spread cv = 2 %,
         mus = 1, 5, 10 /mm. Mie gives g = 0.925 (not 0.98 as used so far), so all models here use the Mie g.
  blood  whole blood, mus = 35 /mm, g = 0.96 (as before); Gegenbauer kernel with alpha = 1 (Roggan et al., J Biomed
         Opt 4, 36 (1999)) and gGK chosen so that <cos> = 0.96. HG (alpha = 1/2) is close to the alpha = 0.49 that
         Hammer et al. (Phys Med Biol 46, N65 (2001)) found for whole blood at physiological haematocrit.

Models per medium (same mus and g everywhere; only the phase-function shape and the kinematics differ):
  EHF   paraxial EHF 3D, Gaussian kernel, plane velocity v(Z) (layering fix of stage B)  - paraxial forward model
  P     continuous paraxial Monte Carlo, Gaussian kernel                                  - check of EHF (P/EHF = 1)
  XG    exact kinematics, Gaussian-Born phase function                                    - X/P: kinematics
  XH    exact kinematics, Henyey-Greenstein                                               - XH/XG: HG tail
  XM    exact kinematics, Mie (ps) or Gegenbauer kernel (blood)                           - XM/XG: realistic shape
  XM/EHF is the total error of the paraxial EHF forward model for that medium.

Output in results_mcC/: mcC_<model>_<medium>.npz, ehf_<medium>.npz, mc_stageC.png, mc_stageC_g1.png,
  mc_stageC_pf.png (phase functions), SUMMARY_mc_stageC.md
Usage: python mc_stageC.py [--media ps1 ps5 ps10 blood] [--nphot 1000000] [--batch 262144] [--stride 2]
          [--zstop <um>] [--mua <1/mm>] [--gk-alpha 1.0] [--cv 0.02] [--cpu] [--rerun] [--analyse]
"""
import os, glob, time, math, argparse
import numpy as np
from typing import Any
from ehf_core import EHF, get_xp, meta, rate, bands
from mc_core import LAM0, NIDX
from mc_transport import MCT
from phasefn import GaussBorn, HG, GK, mie_table, _trapz

p = argparse.ArgumentParser()
p.add_argument('--media', nargs='+', default=['ps1', 'ps5', 'ps10', 'blood'])
p.add_argument('--nphot', type=int, default=1000000)
p.add_argument('--batch', type=int, default=262144)
p.add_argument('--stride', type=int, default=2)
p.add_argument('--zstop', type=float, default=0.0, help='um; 0 = deepest plane')
p.add_argument('--zmax', type=float, default=0.0, help='deepest backscattering plane (um); 0 = as in results_focus')
p.add_argument('--mua', type=float, default=0.0, help='absorption (1/mm) in the Monte Carlo runs; EHF/P without')
p.add_argument('--gk-alpha', type=float, default=1.0)
p.add_argument('--blood-g', type=float, default=0.96)
p.add_argument('--d', type=float, default=4.0, help='sphere diameter (um)')
p.add_argument('--cv', type=float, default=0.02, help='relative size spread of the spheres')
p.add_argument('--nm', type=float, default=NIDX, help='refractive index of the medium for Mie')
p.add_argument('--src', default='results_focus')
p.add_argument('--out', default='results_mcC')
p.add_argument('--seed', type=int, default=1)
p.add_argument('--cpu', action='store_true')
p.add_argument('--rerun', action='store_true')
p.add_argument('--analyse', action='store_true')
a = p.parse_args()
xp = get_xp(a.cpu)
os.makedirs(a.out, exist_ok=True)
k = 2 * math.pi * NIDX / LAM0
n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
PF_MIE = mie_table(a.d, n_ps, a.nm, LAM0, cv=a.cv)


def setup(name):
    blood = name == 'blood'
    mus = 35.0 if blood else float(name[2:])
    pr: dict[str, Any] = dict(mus=mus, dz=5.0 if blood else 10.0, w0=30.0, zf=1000.0, Dch=2000.0, vmax=5e3,
              taus=np.concatenate([[0], np.logspace(np.log10(2e-6), np.log10(2e-2), 26)]))
    pr['nz'] = int(round((600.0 if blood else 2000.0) / pr['dz']))
    l = [f for f in sorted(glob.glob(os.path.join(a.src, f'mus{mus:g}_indep_nk1_*_ftrue.npz'))) if '_wide' not in f]
    if l:
        z = np.load(l[0], allow_pickle=True); md = meta(z)
        pr.update(dz=md['dz'], nz=len(z['zc']), w0=md['w0'], zf=md['zf'], Dch=md['Dch'], vmax=md['vmax'], taus=z['taus'])
    if a.zmax > 0:
        pr['nz'] = int(round(a.zmax / pr['dz']))
    if blood:
        pr['g'] = a.blood_g; pfm = GK.matched(a.gk_alpha, a.blood_g)
        pr['label'] = f'whole blood (µs = 35/mm, g = {a.blood_g:g})'
    else:
        pr['g'] = float(PF_MIE.g); pfm = PF_MIE
        pr['label'] = f'{a.d:g} µm PS spheres (µs = {mus:g}/mm, g = {PF_MIE.g:.3f})'
    rho0 = 2 / (k * math.sqrt(2 * (1 - pr['g'])))
    pr['pf'] = dict(XG=GaussBorn(k, rho0), XH=HG(pr['g']), XM=pfm)
    zc = (np.arange(pr['nz']) + 0.5) * pr['dz']
    pr['vz'] = pr['vmax'] * (1 - (2 * zc / pr['Dch'] - 1) ** 2)
    return pr


def vprof(pr, z):
    u = 2 * np.asarray(z) / pr['Dch'] - 1
    return np.where((z > 0) & (z < pr['Dch']), pr['vmax'] * (1 - u * u), 0.0)


res = {}
for name in a.media:
    pr = setup(name)
    planes = list(range(a.stride - 1, pr['nz'], a.stride))
    if pr['nz'] - 1 not in planes:
        planes.append(pr['nz'] - 1)
    planes = np.array(planes); Zp = (planes + 1) * pr['dz']
    zstop = a.zstop if a.zstop > 0 else Zp.max()
    R: dict[str, Any] = dict(pr=pr, Z=Zp, zstop=zstop)
    for mode, kin in (('P', 'parax'), ('XG', 'exact'), ('XH', 'exact'), ('XM', 'exact')):
        f = os.path.join(a.out, f'mcC_{mode}_{name}.npz')
        if os.path.exists(f) and not a.rerun and np.array_equal(np.load(f)['Z'], Zp):
            R[mode] = dict(np.load(f)); print(f'{name} {mode}: loaded {f}'); continue
        if a.analyse:
            continue
        pf = pr['pf'].get(mode)
        t0 = time.time()
        print(f'{name} {mode} ({kin}{", " + pf.name if pf is not None and kin == "exact" else ""}): {a.nphot} photons x 2, '
              f'{len(planes)} planes, zstop {zstop:.0f} um', flush=True)
        M = MCT(pr['mus'], pr['g'], Zp, pr['Dch'], pr['vmax'], pr['w0'], pr['zf'], zstop=zstop, kin=kin, xp=xp,
                pf=pf if kin == 'exact' else None, mua=a.mua if kin == 'exact' else 0.0)
        o = M.run(pr['taus'], a.nphot, a.batch, seed=a.seed + 100 * len(name) + int(pr['mus']) + 7 * len(mode))
        o['seconds'] = time.time() - t0; o['nphot'] = a.nphot; o['zstop'] = zstop
        o['pf'] = pf.name if (pf is not None and kin == 'exact') else 'Gaussian kernel (paraxial)'
        np.savez(f, **o); R[mode] = o
        print(f'  done in {o["seconds"]:.0f} s; events/photon {float(o["events_per_photon"]):.1f}, out top '
              f'{float(o["frac_top"]):.3f}, bottom {float(o["frac_bottom"]):.3f}, side {float(o["frac_side"]):.4f}', flush=True)
    fm = os.path.join(a.out, f'ehf_{name}.npz')
    if os.path.exists(fm) and not a.rerun and np.array_equal(np.load(fm)['planes'], planes):
        C = np.load(fm)['C']
    else:
        t0 = time.time()
        E = EHF(pr['mus'], pr['g'], pr['dz'], pr['nz'], pr['w0'], pr['zf'], 'true', xp, geom='3d')
        C = np.array([E.curve(j, pr['vz'], pr['taus'], ('full',), vplane=float(vprof(pr, Zp[i])))[0]
                      for i, j in enumerate(planes)])
        np.savez(fm, C=C, planes=planes, taus=pr['taus'])
        print(f'{name}: EHF 3D (plane velocity v(Z)) in {time.time() - t0:.0f} s', flush=True)
    R['EHF'] = dict(G=C, P0=C[:, 0])
    for key in ('EHF', 'P', 'XG', 'XH', 'XM'):
        if key in R:
            G = np.abs(R[key]['G']); R[key]['g1'] = G / G[:, :1]; R[key]['r'] = rate(R[key]['g1'], pr['taus'])
            R[key]['Pw'] = np.real(np.asarray(R[key]['P0']))
    res[name] = R

# ---------------------------------------------------------------- figures
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

names = [n for n in a.media if n in res]; nc = len(names)
lab_m = lambda n: 'Mie' if n != 'blood' else f'GK α={a.gk_alpha:g}'
STY = dict(EHF=('k', '-'), P=('tab:orange', 's'), XG=('tab:blue', 'o'), XH=('tab:green', 'v'), XM=('tab:red', '^'))
SH = {'single': '#eee', 'weak': '#e3eedd', 'gap': '#f5ead6', 'EHF small-angle': '#dde6f4', 'transport': '#eadff0'}


def mlabel(key, n):
    return dict(EHF='EHF 3D paraxial (v(Z) fix)', P='MC paraxial, Gauss', XG='MC exact, Gauss-Born',
                XH='MC exact, HG', XM=f'MC exact, {lab_m(n)}')[key]


fig, ax = plt.subplots(4, nc, figsize=(4.6 * nc, 13.5), squeeze=False)
for c, n in enumerate(names):
    R = res[n]; pr = R['pr']; Z = R['Z'] / 1000; mus = pr['mus']
    for row in range(4):
        A = ax[row, c]
        for lo, hi, nm in bands(pr['g']):
            A.axvspan(lo / mus, min(hi / mus, Z.max() * 1.02), color=SH[nm], lw=0, zorder=0)
        A.set_xlim(0, Z.max() * 1.02)
    A = ax[0, c]
    for key in ('EHF', 'P', 'XG', 'XH', 'XM'):
        if key in R:
            col, mk = STY[key]; A.semilogy(Z, R[key]['r'], mk, color=col, ms=2.5, lw=1.2, label=mlabel(key, n))
    A.set_title(pr['label'], fontsize=10); A.set_ylabel('1/τc (1/s)'); A.legend(fontsize=7)
    for row, qty, lab, yl in ((1, 'r', 'rate ratio', (0.3, 1.6)), (2, 'Pw', 'power ratio', (0.5, 2.8))):
        A = ax[row, c]
        for num, den, col in (('P', 'EHF', 'tab:orange'), ('XG', 'P', 'tab:blue'), ('XH', 'XG', 'tab:green'),
                              ('XM', 'XG', 'tab:red'), ('XM', 'EHF', 'k')):
            if num in R and den in R:
                A.plot(Z, R[num][qty] / R[den][qty], 'o-', color=col, ms=2, lw=0.6 if num != 'XM' or den != 'EHF' else 1.4,
                       label=f'{num}/{den}')
        A.axhline(1, color='k', lw=0.5); A.axhspan(0.98, 1.02, color='0.85', zorder=0.5)
        A.set_ylim(*yl); A.set_ylabel(lab); A.legend(fontsize=7, ncol=2)
    A = ax[3, c]
    for key in ('P', 'XG', 'XH', 'XM'):
        if key in R:
            col, mk = STY[key]; A.plot(Z, R[key]['rms_angle'], mk, color=col, ms=2.5, label=mlabel(key, n))
    A.set_ylabel('rms sin θ at plane'); A.set_xlabel('depth z (mm)'); A.legend(fontsize=7)
fig.suptitle('Stage C (3D): phase-function shape at fixed µs and g; XM/EHF = error of the paraxial EHF forward model. '
             'Shading: single | weak | gap | EHF small-angle | transport', fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(a.out, 'mc_stageC.png'), dpi=130); plt.close(fig)

fig, ax = plt.subplots(1, nc, figsize=(4.6 * nc, 4.2), squeeze=False)
for c, n in enumerate(names):
    R = res[n]; t = R['pr']['taus'][1:] * 1e6; Z = R['Z']; A = ax[0, c]
    sel = sorted({int(np.argmin(np.abs(Z - f * Z.max()))) for f in (0.1, 0.3, 0.6, 0.95)})
    for i, s in enumerate(sel):
        col = plt.cm.viridis(i / max(len(sel) - 1, 1))
        A.semilogx(t, R['EHF']['g1'][s, 1:], '-', color=col, lw=1.2, label=f'z = {Z[s]:.0f} µm')
        if 'XG' in R: A.semilogx(t, R['XG']['g1'][s, 1:], '--', color=col, lw=0.8)
        if 'XM' in R: A.semilogx(t, R['XM']['g1'][s, 1:], 'o', color=col, ms=2.5)
    A.axhline(np.exp(-1), color='0.5', lw=0.5, ls=':'); A.set_ylim(-0.02, 1.02)
    A.set_title(R['pr']['label'], fontsize=9); A.set_xlabel('τ (µs)'); A.set_ylabel('|g(τ)|'); A.legend(fontsize=7)
fig.suptitle(f'|g(τ)|: EHF paraxial (solid), MC exact Gauss-Born (dashed), MC exact Mie / GK (dots)')
fig.tight_layout(); fig.savefig(os.path.join(a.out, 'mc_stageC_g1.png'), dpi=130); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
th = np.linspace(1e-4, np.pi, 4000)
for A, n in zip(ax, [m for m in ('ps5', 'blood') if m in res] or names[:2]):
    for key, col in (('XG', 'tab:blue'), ('XH', 'tab:green'), ('XM', 'tab:red')):
        pf = res[n]['pr']['pf'][key]
        if hasattr(pf, 'pdf'):
            pv = pf.pdf(th)
        elif hasattr(pf, 'rho0'):
            pv = np.exp(-(2 * pf.k * np.sin(th / 2) * pf.rho0) ** 2 / 4)
        else:
            pv = np.interp(th, pf.theta, pf.p)
        pv = pv / (2 * np.pi * _trapz(pv * np.sin(th), th))
        A.semilogy(np.degrees(th), pv, color=col, lw=1.2,
                   label=f'{pf.name}: g = {pf.g:.3f}, γ = {(1 - pf.g2) / (1 - pf.g):.2f}')
    A.set_xlabel('scattering angle (deg)'); A.set_ylabel('p(θ) (1/sr)'); A.set_title(res[n]['pr']['label'], fontsize=9)
    A.set_ylim(1e-5, None); A.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(a.out, 'mc_stageC_pf.png'), dpi=130); plt.close(fig)

# ---------------------------------------------------------------- summary
med = lambda x, m: f'{np.nanmedian(x[m]):.3f}' if m.any() and np.isfinite(x[m]).any() else '-'
L = ['# Stage C (3D, exact kinematics): phase-function shape at fixed µs and g\n',
     f'Spheres: {a.d:g} µm PS, n_PS = {n_ps:.4f} (Ma et al. 2003), n_m = {a.nm:.4f}, size spread {a.cv:g}: '
     f'Mie g = {PF_MIE.g:.4f}, g2 = {PF_MIE.g2:.4f}, γ = {(1 - PF_MIE.g2) / (1 - PF_MIE.g):.2f}, size parameter {PF_MIE.x:.2f}.',
     f'Blood: Gegenbauer kernel α = {a.gk_alpha:g} matched to <cos> = {a.blood_g:g}. Absorption in the MC runs: µa = {a.mua:g}/mm.',
     'EHF = paraxial EHF 3D with plane velocity v(Z). Rates at the 1/e crossing; medians per regime band.',
     'Photons deeper than zstop are dropped (biases the planes just above zstop).\n']
for n in names:
    R = res[n]; pr = R['pr']; mz = pr['mus'] * R['Z'] / 1000
    L.append(f'## {pr["label"]}\n')
    for key in ('XG', 'XH', 'XM'):
        pf = pr['pf'][key]
        L.append(f'- {key}: {pf.name}, g = {pf.g:.4f}, γ = (1-g2)/(1-g) = {(1 - pf.g2) / (1 - pf.g):.2f}')
    for key in ('P', 'XG', 'XH', 'XM'):
        if key in R:
            o = R[key]
            L.append(f'- {key} run: {int(o["nphot"])} photons, {float(o["seconds"]):.0f} s, events/photon '
                     f'{float(o["events_per_photon"]):.1f}, top {float(o["frac_top"]):.3f}, bottom {float(o["frac_bottom"]):.3f}')
    L.append('\n| band | µs z | rate P/EHF | rate XG/P | rate XH/XG | rate XM/XG | rate XM/EHF | power XM/EHF |')
    L.append('|---|---|---|---|---|---|---|---|')
    q = lambda nu, de, kk: R[nu][kk] / R[de][kk] if nu in R and de in R else np.full(len(mz), np.nan)
    for lo, hi, nm in bands(pr['g']):
        m = (mz >= lo) & (mz < hi)
        if not m.any():
            continue
        L.append(f'| {nm} | {lo:g}-{min(hi, mz.max()):.3g} | ' + ' | '.join(
            med(q(nu, de, kk), m) for nu, de, kk in (('P', 'EHF', 'r'), ('XG', 'P', 'r'), ('XH', 'XG', 'r'),
                                                     ('XM', 'XG', 'r'), ('XM', 'EHF', 'r'), ('XM', 'EHF', 'Pw'))) + ' |')
    L.append('\n| z (µm) | µs z | EHF | P | XG | XH | XM | XM/EHF | rms sin θ XG | rms sin θ XM |')
    L.append('|---|---|---|---|---|---|---|---|---|---|')
    Z = R['Z']
    for s in sorted({int(np.argmin(np.abs(Z - f * Z.max()))) for f in (0.05, 0.1, 0.25, 0.5, 0.75, 0.95, 1.0)}):
        g_ = lambda kk: format(R[kk]['r'][s], '.0f') if kk in R else '-'
        ra = lambda kk: f"{R[kk]['rms_angle'][s]:.3f}" if kk in R else '-'
        xr = f"{R['XM']['r'][s] / R['EHF']['r'][s]:.3f}" if 'XM' in R else '-'
        L.append(f'| {Z[s]:.0f} | {mz[s]:.2f} | {g_("EHF")} | {g_("P")} | {g_("XG")} | {g_("XH")} | {g_("XM")} | {xr} | '
                 f'{ra("XG")} | {ra("XM")} |')
    L.append('')
open(os.path.join(a.out, 'SUMMARY_mc_stageC.md'), 'w', encoding='utf-8').write('\n'.join(L))
print('wrote', os.path.join(a.out, 'SUMMARY_mc_stageC.md'))
