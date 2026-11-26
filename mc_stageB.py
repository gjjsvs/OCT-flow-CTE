"""Stage B of the Monte Carlo verification, 3D: what changes when the split-step kinematics are replaced by exact
3D ray kinematics, with the scattering medium unchanged (Gaussian index correlation, same rho0, same g).

Three Monte Carlo models (all 3D, independent in/out paths, same beam and parabolic flow):
  A  screens     mc_core.py: paraxial, scattering only at the screen planes z_l = (l+1/2) dz, layer velocities,
                 plane j moves with v[j] = v(Z_j - dz/2)  (= split-step physics; matches EHF 3D)
  P  continuous  mc_transport.py kin='parax': paraxial, events anywhere along z, local velocity v(z), plane moves
                 with v(Z_j). P/A isolates the 10 um layering.
  X  exact       mc_transport.py kin='exact': 3D rays, rotation at fixed |k| with the exact Gaussian-Born phase
                 function, events per unit path length, upward light, fluence weight 1/|s_z|. X/P isolates the
                 kinematics (the wide-angle question).
EHF 3D (ehf_core geom='3d') is shown as the reference for A.

Output in results_mc/ (A reuses mc_3d_mus<m>.npz from mc_stageA.py when the planes match):
  mcB_<P|X>_mus<m>.npz, mc_stageB.png, mc_stageB_g1.png, SUMMARY_mc_stageB.md
Usage: python mc_stageB.py [--mus 1 5 10 35] [--nphot 1000000] [--batch 262144] [--stride 2]
                           [--zstop <um>] [--cpu] [--rerun] [--analyse]
"""
import os, glob, time, argparse
import numpy as np
from typing import Any
from ehf_core import EHF, get_xp, meta, rate, bands, medium_label
from mc_core import MC
from mc_transport import MCT

p = argparse.ArgumentParser()
p.add_argument('--mus', type=float, nargs='+', default=[1.0, 5.0, 10.0, 35.0])
p.add_argument('--nphot', type=int, default=1000000, help='photons per population (in and det)')
p.add_argument('--batch', type=int, default=262144)
p.add_argument('--stride', type=int, default=2)
p.add_argument('--zstop', type=float, default=0.0, help='photons deeper than this are dropped (um); 0 = deepest plane')
p.add_argument('--src', default='results_focus')
p.add_argument('--out', default='results_mc')
p.add_argument('--seed', type=int, default=1)
p.add_argument('--cpu', action='store_true')
p.add_argument('--rerun', action='store_true')
p.add_argument('--analyse', action='store_true')
a = p.parse_args()
xp = get_xp(a.cpu)
os.makedirs(a.out, exist_ok=True)


def setup(mus):
    blood = mus > 20
    pr: dict[str, Any] = dict(g=0.96 if blood else 0.98, dz=5.0 if blood else 10.0, w0=30.0, zf=1000.0, Dch=2000.0, vmax=5e3,
              taus=np.concatenate([[0], np.logspace(np.log10(2e-6), np.log10(2e-2), 26)]))
    pr['nz'] = int(round((600.0 if blood else 2000.0) / pr['dz']))
    l = [f for f in sorted(glob.glob(os.path.join(a.src, f'mus{mus:g}_indep_nk1_*_ftrue.npz'))) if '_wide' not in f]
    if l:
        z = np.load(l[0], allow_pickle=True); md = meta(z)
        pr.update(g=md['g'], dz=md['dz'], nz=len(z['zc']), w0=md['w0'], zf=md['zf'], Dch=md['Dch'], vmax=md['vmax'],
                  taus=z['taus'])
    zc = (np.arange(pr['nz']) + 0.5) * pr['dz']
    pr['vz'] = pr['vmax'] * (1 - (2 * zc / pr['Dch'] - 1) ** 2)
    return pr


res = {}
for mus in a.mus:
    pr = setup(mus)
    planes = list(range(a.stride - 1, pr['nz'], a.stride))
    if pr['nz'] - 1 not in planes:
        planes.append(pr['nz'] - 1)
    planes = np.array(planes); Zp = (planes + 1) * pr['dz']
    zstop = a.zstop if a.zstop > 0 else Zp.max()
    R: dict[str, Any] = dict(pr=pr, planes=planes, Z=Zp, zstop=zstop)
    # A: screens (stage A file if available)
    fA = os.path.join(a.out, f'mc_3d_mus{mus:g}.npz')
    if os.path.exists(fA) and not a.rerun and np.array_equal(np.load(fA)['planes'], planes):
        mA = dict(np.load(fA)); print(f'mus={mus:g} A: loaded {fA}')
    elif a.analyse:
        print(f'mus={mus:g}: no A file, skipped'); continue
    else:
        t0 = time.time(); print(f'mus={mus:g} A (screens): {a.nphot} photons x 2, {len(planes)} planes', flush=True)
        M = MC(mus, pr['g'], pr['dz'], pr['nz'], pr['vz'], pr['w0'], pr['zf'], dim=3, xp=xp)
        mA = M.run(list(planes), pr['taus'], a.nphot, a.batch, seed=a.seed + int(mus * 10) + 3)
        mA['seconds'] = time.time() - t0; mA['nphot'] = a.nphot; np.savez(fA, **mA)
    R['A'] = mA
    for mode, kin in (('P', 'parax'), ('X', 'exact')):
        f = os.path.join(a.out, f'mcB_{mode}_mus{mus:g}.npz')
        if os.path.exists(f) and not a.rerun and np.array_equal(np.load(f)['Z'], Zp):
            R[mode] = dict(np.load(f)); print(f'mus={mus:g} {mode}: loaded {f}'); continue
        if a.analyse:
            continue
        t0 = time.time(); print(f'mus={mus:g} {mode} ({kin}): {a.nphot} photons x 2, {len(planes)} planes, '
                                f'zstop {zstop:.0f} um', flush=True)
        M = MCT(mus, pr['g'], Zp, pr['Dch'], pr['vmax'], pr['w0'], pr['zf'], zstop=zstop, kin=kin, xp=xp)
        o = M.run(pr['taus'], a.nphot, a.batch, seed=a.seed + int(mus * 10) + (5 if kin == 'parax' else 7))
        o['seconds'] = time.time() - t0; o['nphot'] = a.nphot; o['zstop'] = zstop
        np.savez(f, **o); R[mode] = o
        print(f'  done in {o["seconds"]:.0f} s; events/photon {float(o["events_per_photon"]):.1f}, '
              f'out top {float(o["frac_top"]):.3f}, bottom {float(o["frac_bottom"]):.3f}, side {float(o["frac_side"]):.4f}, '
              f'capped {float(o["frac_capped"]):.1e}', flush=True)
    # EHF 3D reference for A
    fm = os.path.join(a.out, f'ehf_3d_mus{mus:g}.npz')
    if os.path.exists(fm) and not a.rerun and np.array_equal(np.load(fm)['planes'], planes):
        C = np.load(fm)['C']
    else:
        E = EHF(mus, pr['g'], pr['dz'], pr['nz'], pr['w0'], pr['zf'], 'true', xp, geom='3d')
        C = np.array([E.curve(j, pr['vz'], pr['taus'], ('full',))[0] for j in planes])
        np.savez(fm, C=C, planes=planes, taus=pr['taus'])
    R['E'] = dict(G=C, P0=C[:, 0])
    for key in ('A', 'P', 'X', 'E'):
        if key in R:
            G = np.abs(R[key]['G']); R[key]['g1'] = G / G[:, :1]; R[key]['r'] = rate(R[key]['g1'], pr['taus'])
            R[key]['P'] = np.real(np.asarray(R[key]['P0']))
    res[mus] = R

# ---------------------------------------------------------------- figures
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

cols = sorted(res); nc = len(cols)
STY = dict(E=('k', '-', 'EHF 3D (screens)'), A=('tab:blue', 'o', 'MC A: screens'),
           P=('tab:orange', 's', 'MC P: continuous paraxial'), X=('tab:red', '^', 'MC X: exact kinematics'))
SH = {'single': '#eee', 'weak': '#e3eedd', 'gap': '#f5ead6', 'EHF small-angle': '#dde6f4', 'transport': '#eadff0'}
fig, ax = plt.subplots(4, nc, figsize=(4.6 * nc, 13.5), squeeze=False)
for c, mus in enumerate(cols):
    R = res[mus]; pr = R['pr']; Z = R['Z'] / 1000
    for row in range(4):
        A = ax[row, c]
        for lo, hi, nm in bands(pr['g']):
            A.axvspan(lo / mus, min(hi / mus, Z.max() * 1.02), color=SH[nm], lw=0, zorder=0)
        A.set_xlim(0, Z.max() * 1.02)
    A = ax[0, c]
    for key in ('E', 'A', 'P', 'X'):
        if key in R:
            col, mk, lb = STY[key]
            A.semilogy(Z, R[key]['r'], mk, color=col, ms=2.5, lw=1.2, label=lb)
    A.set_title(medium_label(mus, pr['g'])); A.set_ylabel('1/τc (1/s)'); A.legend(fontsize=7)
    for row, qty, lab in ((1, 'r', 'rate ratio'), (2, 'P', 'power ratio')):
        A = ax[row, c]
        for num, den, col in (('A', 'E', 'tab:blue'), ('P', 'A', 'tab:orange'), ('X', 'P', 'tab:red'), ('X', 'A', 'tab:purple')):
            if num in R and den in R:
                A.plot(Z, R[num][qty] / R[den][qty], 'o-', color=col, ms=2, lw=0.6, label=f'{num}/{den}')
        A.axhline(1, color='k', lw=0.5); A.axhspan(0.98, 1.02, color='0.85', zorder=0.5)
        A.set_ylim(*((0.5, 1.2) if qty == 'r' else (0.8, 1.5))); A.set_ylabel(lab); A.legend(fontsize=7, ncol=2)
    A = ax[3, c]
    th = np.sqrt(2 * (1 - pr['g']) * mus * R['Z'] / 1000 + 2 / (2 * np.pi * 1.326 / 1.31 * pr['w0']) ** 2)
    A.plot(Z, th, '-', color='0.5', lw=1, label='paraxial √(2(1-g)µs z)')
    for key in ('P', 'X'):
        if key in R:
            col, mk, lb = STY[key]
            A.plot(Z, R[key]['rms_angle'], mk, color=col, ms=2.5, label=lb)
    A.set_ylabel('rms angle at plane (rad)'); A.set_xlabel('depth z (mm)'); A.legend(fontsize=7)
fig.suptitle('Stage B (3D): screens (A) → continuous paraxial (P) → exact kinematics (X), same medium; '
             'shading: single | weak | gap | EHF small-angle | transport')
fig.tight_layout(); fig.savefig(os.path.join(a.out, 'mc_stageB.png'), dpi=130); plt.close(fig)

fig, ax = plt.subplots(1, nc, figsize=(4.6 * nc, 4.2), squeeze=False)
for c, mus in enumerate(cols):
    R = res[mus]; t = R['pr']['taus'][1:] * 1e6; Z = R['Z']; A = ax[0, c]
    sel = sorted({int(np.argmin(np.abs(Z - f * Z.max()))) for f in (0.1, 0.3, 0.6, 0.95)})
    for i, s in enumerate(sel):
        col = plt.cm.viridis(i / max(len(sel) - 1, 1))
        A.semilogx(t, R['A']['g1'][s, 1:], '-', color=col, lw=1.2, label=f'z = {Z[s]:.0f} µm')
        if 'P' in R: A.semilogx(t, R['P']['g1'][s, 1:], '--', color=col, lw=0.8)
        if 'X' in R: A.semilogx(t, R['X']['g1'][s, 1:], 'o', color=col, ms=2.5)
    A.axhline(np.exp(-1), color='0.5', lw=0.5, ls=':'); A.set_ylim(-0.02, 1.02)
    A.set_title(medium_label(mus, R['pr']['g']), fontsize=9); A.set_xlabel('τ (µs)'); A.set_ylabel('|g(τ)|')
    A.legend(fontsize=7)
fig.suptitle('|g(τ)|: A screens (solid), P continuous paraxial (dashed), X exact kinematics (dots)')
fig.tight_layout(); fig.savefig(os.path.join(a.out, 'mc_stageB_g1.png'), dpi=130); plt.close(fig)

# ---------------------------------------------------------------- summary
med = lambda x, m: f'{np.nanmedian(x[m]):.3f}' if m.any() and np.isfinite(x[m]).any() else '-'
L = ['# Stage B (3D): screens (A), continuous paraxial (P), exact kinematics (X)\n',
     'Same medium throughout (Gaussian index correlation, g as listed). A = split-step physics (checked against',
     'EHF 3D); P/A = effect of the 10 um layering (plane moving with the last layer velocity); X/P = effect of exact',
     '3D kinematics (rotation at fixed |k|, path-length scattering, upward light, fluence weighting).',
     'Rates: 1/τ at the 1/e crossing of |g|; medians per regime band. Photons deeper than zstop are dropped, so',
     'X lacks light returning from below zstop; this biases the planes just above zstop (use --zstop to test).\n']
for mus in cols:
    R = res[mus]; pr = R['pr']; mz = mus * R['Z'] / 1000
    L.append(f'## {medium_label(mus, pr["g"])}\n')
    for key in ('P', 'X'):
        if key in R:
            o = R[key]
            L.append(f'- {key}: {int(o["nphot"])} photons per population, {float(o["seconds"]):.0f} s, events/photon '
                     f'{float(o["events_per_photon"]):.1f}, leaving through top {float(o["frac_top"]):.3f}, bottom '
                     f'(z > {float(o["zstop"]):.0f} um) {float(o["frac_bottom"]):.3f}, side {float(o["frac_side"]):.4f}, '
                     f'capped {float(o["frac_capped"]):.1e}')
    L.append('\n| band | µs z | rate A/EHF | rate P/A | rate X/P | rate X/A | power P/A | power X/P |')
    L.append('|---|---|---|---|---|---|---|---|')
    q = lambda n, d, k_: R[n][k_] / R[d][k_] if n in R and d in R else np.full(len(mz), np.nan)
    for lo, hi, nm in bands(pr['g']):
        m = (mz >= lo) & (mz < hi)
        if not m.any():
            continue
        L.append(f'| {nm} | {lo:g}-{min(hi, mz.max()):.3g} | ' + ' | '.join(
            med(q(n, d, k_), m) for n, d, k_ in (('A', 'E', 'r'), ('P', 'A', 'r'), ('X', 'P', 'r'), ('X', 'A', 'r'),
                                                 ('P', 'A', 'P'), ('X', 'P', 'P'))) + ' |')
    L.append('\n| z (µm) | µs z | EHF 3D | A | P | X | X/A | rms angle P | rms angle X |')
    L.append('|---|---|---|---|---|---|---|---|---|')
    Z = R['Z']
    for s in sorted({int(np.argmin(np.abs(Z - f * Z.max()))) for f in (0.05, 0.1, 0.25, 0.5, 0.75, 0.95, 1.0)}):
        g_ = lambda k_, f_='.0f': format(R[k_]['r'][s], f_) if k_ in R else '-'
        ra = lambda k_: f"{R[k_]['rms_angle'][s]:.3f}" if k_ in R else '-'
        xa = f"{R['X']['r'][s] / R['A']['r'][s]:.3f}" if 'X' in R else '-'
        L.append(f'| {Z[s]:.0f} | {mus * Z[s] / 1000:.2f} | {g_("E")} | {g_("A")} | {g_("P")} | {g_("X")} | {xa} | '
                 f'{ra("P")} | {ra("X")} |')
    L.append('')
open(os.path.join(a.out, 'SUMMARY_mc_stageB.md'), 'w', encoding='utf-8').write('\n'.join(L))
print('wrote', os.path.join(a.out, 'SUMMARY_mc_stageB.md'))
