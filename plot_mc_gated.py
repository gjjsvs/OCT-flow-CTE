"""Overview of the coherence-gated MC (results_mcG) against the plane-model MC (stage C, XM) and the EHF with the real
phase function. One row per medium:
  (a) decorrelation rate (1/e) vs depth: gated MC at gate depth Z_g, plane-model MC at plane depth, EHF (Z = Z_g)
  (b) mean OCT power G(Z,0) vs depth (gated MC, EHF scaled to the gated MC at the shallowest plane)
  (c) where the light turned around: mean deepest vertex <z_m>/Z_g, and the mean number of scattering events
Writes results_mcG/mc_gated_overview.png and SUMMARY_mc_gated.md.
Usage: python plot_mc_gated.py [--dir results_mcG] [--media ps5 ps10 blood blood_static]"""
import os, argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ehf_core import rate
from invert_global import Medium, vtrue

p = argparse.ArgumentParser()
p.add_argument('--dir', default='results_mcG')
p.add_argument('--media', nargs='+', default=['ps5', 'ps10', 'blood', 'blood_static', 'ps5_pconst'])
p.add_argument('--out', default='mc_gated_overview')
a = p.parse_args()
C = dict(gated='#1f6fd1', plane='#e8710a', ehf='#2a9d5c', zm='#7b4fc9', order='#666666')
PLANE = dict(ps5='results_mcC/mcC_XM_ps5.npz', ps10='results_mcC/mcC_XM_ps10.npz', blood='results_mcC_deep/mcC_XM_blood.npz')
rows = [m for m in a.media if os.path.exists(os.path.join(a.dir, f'mcC_GX_{m}.npz'))]
if not rows:
    raise SystemExit('no gated results found in ' + a.dir)
fig, ax = plt.subplots(len(rows), 3, figsize=(15, 3.9 * len(rows)), squeeze=False)
L = ['# Coherence-gated MC: summary\n', 'Rates: 1/e decorrelation rate (1/s). Ratios gated / plane-model MC and gated / EHF '
     '(real phase function, Z = Z_g).\n']
for r, m in enumerate(rows):
    o = np.load(os.path.join(a.dir, f'mcC_GX_{m}.npz'), allow_pickle=True)
    Z, taus, G = o['Z'], o['taus'], o['G']
    gd = np.abs(G) / np.abs(G[:, :1])
    rg = rate(gd, taus)
    Gg = o['Ggroups']
    with np.errstate(invalid='ignore', divide='ignore'):
        rgg = np.array([rate(np.abs(x) / np.abs(x[:, :1]), taus) for x in Gg])
    sr = np.nanstd(rgg, axis=0) / np.sqrt(max(len(Gg) - 1, 1))
    base = m.split('_')[0]
    med = Medium('blood', 0.49, zdata=2000.0) if base == 'blood' else Medium(base)
    sel = np.arange(len(Z))[::max(1, int(round(50.0 / (Z[1] - Z[0]))))]
    sel = sel[Z[sel] <= min(2000.0, med.nz * med.dz)]                      # EHF only inside the channel
    js = np.round(Z[sel] / med.dz).astype(int) - 1
    M = med.model('real')
    ge, G0e = M.g1(list(js), vtrue(med.zc), list(vtrue(Z[sel])), taus)
    re = rate(ge, taus)
    x = ax[r, 0]
    x.semilogy(Z, rg, color=C['gated'], lw=1.6, label='gated MC (Z = gate depth)')
    x.fill_between(Z, np.clip(rg - 2 * sr, 1e-3, None), rg + 2 * sr, color=C['gated'], alpha=0.2, lw=0)
    rp = None
    if os.path.exists(PLANE[base]):
        pl = np.load(PLANE[base]); rp = rate(np.abs(pl['G']) / np.abs(pl['G'][:, :1]), pl['taus'])
        x.semilogy(pl['Z'], rp, color=C['plane'], lw=1.4, ls=(0, (5, 2)), label='plane-model MC (Z = plane depth)')
    x.semilogy(Z[sel], re, color=C['ehf'], lw=1.4, ls=(0, (1, 1.5)), label='EHF, real phase function')
    lo_ = np.nanmin([np.nanpercentile(rg, 2), np.nanmin(re)]); hi_ = np.nanmax([np.nanpercentile(rg, 99.5), np.nanmax(re)])
    x.set_ylim(0.5 * lo_, 2 * hi_)
    x.set_ylabel('decorrelation rate (1/s)'); x.set_title(f'{m}: decorrelation rate', fontsize=10, loc='left')
    x.legend(fontsize=8, frameon=False); x.grid(alpha=0.3)
    x = ax[r, 1]
    P0 = o['P0']; sp = o['sigG'][:, 0].real
    x.semilogy(Z, P0, color=C['gated'], lw=1.6, label='gated MC')
    x.fill_between(Z, np.clip(P0 - 2 * sp, P0 * 1e-3, None), P0 + 2 * sp, color=C['gated'], alpha=0.2, lw=0)
    x.semilogy(Z[sel], G0e * P0[sel][0] / G0e[0], color=C['ehf'], lw=1.4, ls=(0, (1, 1.5)), label='EHF (scaled at first plane)')
    if Z.max() > 2000:
        for x_ in ax[r]:
            x_.axvline(2000, color='#888780', lw=0.8, ls=(0, (3, 3)))
    x.set_ylim(0.3 * np.nanmin(P0[P0 > 0]), 3 * np.nanmax(P0))
    x.set_ylabel('mean OCT power G(Z,0)'); x.set_title(f'{m}: signal vs depth', fontsize=10, loc='left')
    x.legend(fontsize=8, frameon=False); x.grid(alpha=0.3)
    x = ax[r, 2]
    zc = (np.arange(len(o['zmax_mean'])) + 0.5) * float(o['coarse'])
    ok = (o['W0c'] > 0) & (zc <= Z.max())
    x.plot(zc[ok], o['zmax_mean'][ok] / zc[ok], color=C['zm'], lw=1.6, label='mean deepest vertex / gate depth')
    x.set_ylim(0, 1.05); x.set_ylabel('<z_m> / Z_g', color=C['zm'])
    x2 = x.twinx(); x2.plot(zc[ok], o['order'][ok], color=C['order'], lw=1.2, ls=(0, (4, 2)), label='mean number of events')
    x2.set_ylabel('mean number of scattering events', color=C['order'])
    x.set_title(f'{m}: where the light turned around', fontsize=10, loc='left'); x.grid(alpha=0.3)
    for c in range(3):
        ax[r, c].set_xlabel('depth (um)')
    L.append(f'\n## {m}\n{o["pf"]}, mus {float(o["mus"]):g}/mm, bottom {o["bottom"]}, {int(o["nphot"])} walk pairs, '
             f'{float(o["seconds"]):.0f} s\n\n| Z (um) | rate gated | +- | rate plane | gated/plane | rate EHF | gated/EHF | '
             '<z_m>/Z_g | events |\n|---|---|---|---|---|---|---|---|---|')
    for z in (100, 200, 300, 500, 700, 1000, 1300, 1600, 1900) + ((2500, 3000, 4000, 5000, 5900) if Z.max() > 2000 else ()):
        i = np.argmin(abs(Z - z)); k = np.argmin(abs(Z[sel] - z)); kc = np.argmin(abs(zc - z))
        ehf_ok = z <= Z[sel].max() + 1
        rpl = np.nan if rp is None or z > pl['Z'].max() + 1 else rp[np.argmin(abs(pl['Z'] - z))]
        L.append(f'| {z} | {rg[i]:.0f} | {sr[i]:.0f} | {rpl:.0f} | {rg[i] / rpl:.2f} | {re[k]:.0f} | {rg[i] / re[k]:.2f} | '
                 f'{o["zmax_mean"][kc] / zc[kc]:.2f} | {o["order"][kc]:.1f} |')
fig.tight_layout()
fig.savefig(os.path.join(a.dir, a.out + '.png'), dpi=130)
open(os.path.join(a.dir, 'SUMMARY_' + a.out + '.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('wrote', os.path.join(a.dir, a.out + '.png'))
