"""Velocity retrieval with the plain EHF (real phase function) from coherence-gated MC data (results_mcG), compared with
the same inversions on plane-model MC data. Rows: ps5, ps10, blood. Left: v(z); right: error in % of v_max.
Inputs: results_invgated/invg_*GX*.npz, results_peelreal/peel_*GX*.npz (gated); results_invglobal, results_peelreal,
results_blooddeep_s1 (plane model). Writes results_invgated/invgated_compare.png and SUMMARY_invgated.md."""
import os, glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from invert_global import vtrue

V = 5000.0
C = dict(true='#444441', g='#1f6fd1', gp='#1f6fd1', p='#e8710a', pp='#e8710a', l='#1d9e75')


def ld(f):
    return np.load(f) if os.path.exists(f) else None


def gl(o):
    """global fit: keep only the depth range that was fitted (zfit runs stop at max(Z))"""
    k = o['zc'] <= float(np.max(o['Z'])) + 1e-6
    return o['zc'][k], o['v_est'][k]


def curves(m):
    G, P, L_ = [], [], []                 # (label, z, v): gated, plane-model, gated with lobe-corrected EHF
    if m == 'blood':
        for zf, lab in (('_z600', 'fit to 0.6 mm'), ('_z1000', 'fit to 1 mm'), ('', 'fit to 2 mm')):
            o = ld(f'results_invgated/invg_blood_GX_real_results_mcG_0.49{zf}.npz')
            if o is not None:
                G.append((f'global, gated, {lab}', *gl(o)))
            o = ld(f'results_blooddeep_s1/invg_blood_XM_real_results_mcC_deep_0.49{zf}.npz')
            if o is not None:
                P.append((f'global, plane model, {lab}', *gl(o)))
        o = ld('results_peelreal/peel_blood_GX_real_results_mcG_0.49_smooth100.npz')
        if o is not None:
            G.append(('peeling, gated', o['Z'], o['v_est']))
    else:
        o = ld(f'results_invgated/invg_{m}_GX_real_results_mcG.npz')
        if o is not None:
            G.append(('global, gated', *gl(o)))
        o = ld(f'results_invgated/invg_{m}_GX_real_results_mcG_z1300.npz')
        if o is not None:
            G.append(('global, gated, fit to 1.3 mm', *gl(o)))
        for zf in ('', '_z1300'):
            o = ld(f'results_invgated/invg_{m}_GXL1_real_results_mcG_lobe{zf}.npz')
            if o is not None:
                L_.append((f'global, gated, EHF + backscatter lobe' + (' (to 1.3 mm)' if zf else ''), *gl(o)))
        o = ld(f'results_invgated/invg_{m}_pconst_GX_real_results_mcG.npz')
        if o is not None:
            G.append(('global, gated, backscatter p = p(180 deg)', *gl(o)))
        o = ld(f'results_peelreal/peel_{m}_GX_real_results_mcG_smooth100.npz')
        if o is not None:
            G.append(('peeling, gated', o['Z'], o['v_est']))
        o = ld(f'results_invglobal/invg_{m}_XM_real.npz')
        if o is not None:
            P.append(('global, plane model', *gl(o)))
        o = ld(f'results_invglobal/invg_{m}_XM_real_z1300.npz')
        if o is not None:
            P.append(('global, plane model, fit to 1.3 mm', *gl(o)))
        o = ld(f'results_peelreal/peel_{m}_XM_real_smooth100.npz')
        if o is not None:
            P.append(('peeling, plane model', o['Z'], o['v_est']))
    return G, P, L_


media = ['ps1', 'ps5', 'ps10', 'blood']
fig, ax = plt.subplots(len(media), 2, figsize=(13, 3.9 * len(media)), squeeze=False)
L = ['# Plain EHF (real phase function) inversions on coherence-gated MC data\n',
     'Errors in % of v_max = 5 mm/s: median (rms) per depth band; gated data use the gate depth as z.\n']
dash = [(0, ()), (0, (6, 2)), (0, (2, 2)), (0, (8, 2, 2, 2))]
for r, m in enumerate(media):
    G, P, LB = curves(m)
    zt = np.linspace(0, 2000, 401)
    ax[r, 0].plot(zt, vtrue(zt), color=C['true'], lw=2.2, label='true')
    for k, (lab, z, v) in enumerate(G):
        ax[r, 0].plot(z, v, color=C['g'], lw=1.5, ls=dash[k % 4], label=lab)
        ax[r, 1].plot(z, 100 * (v - vtrue(z)) / V, color=C['g'], lw=1.5, ls=dash[k % 4], label=lab)
    for k, (lab, z, v) in enumerate(P):
        ax[r, 0].plot(z, v, color=C['p'], lw=1.2, ls=dash[k % 4], label=lab)
        ax[r, 1].plot(z, 100 * (v - vtrue(z)) / V, color=C['p'], lw=1.2, ls=dash[k % 4], label=lab)
    for k, (lab, z, v) in enumerate(LB):
        ax[r, 0].plot(z, v, color=C['l'], lw=1.8, ls=dash[k % 4], label=lab)
        ax[r, 1].plot(z, 100 * (v - vtrue(z)) / V, color=C['l'], lw=1.8, ls=dash[k % 4], label=lab)
    ax[r, 0].set_ylabel('velocity (um/s)'); ax[r, 0].set_title(f'{m}: retrieved profile', fontsize=10, loc='left')
    ax[r, 1].axhline(0, color=C['true'], lw=0.6)
    ax[r, 1].set_ylim(-60, 60); ax[r, 1].set_ylabel('error (% of v_max)')
    ax[r, 1].set_title(f'{m}: error (blue: gated, green: gated + lobe EHF, orange: plane model)', fontsize=10, loc='left')
    for c in range(2):
        ax[r, c].set_xlabel('depth (um)'); ax[r, c].grid(alpha=0.3)
    ax[r, 0].legend(fontsize=7, frameon=False, loc='lower center', ncol=2)
    L.append(f'\n## {m}\n\n| method | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm |\n|---|---|---|---|---|')
    for lab, z, v in G + LB + P:
        e = 100 * (v - vtrue(z)) / V; row = []
        for lo, hi in ((0, 500), (500, 1000), (1000, 1500), (1500, 2001)):
            k = (z > lo) & (z <= hi) & (z > 15) & (z < 1985)
            row.append(f'{np.median(e[k]):+.1f} ({np.sqrt(np.mean(e[k] ** 2)):.1f})' if k.any() else '-')
        L.append(f'| {lab} | ' + ' | '.join(row) + ' |')
fig.tight_layout()
os.makedirs('results_invgated', exist_ok=True)
fig.savefig('results_invgated/invgated_compare.png', dpi=130)
open('results_invgated/SUMMARY_invgated.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('wrote results_invgated/invgated_compare.png')
