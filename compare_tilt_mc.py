"""Tilted beam: the gated MC (run_mc_gated.py --tilt) processed as the correlation transfer's report (run_cte_tilt.py
--stage report), and the two compared.

The MC's gates are 5 um apart along the beam (Z_g, a disc perpendicular to the beam axis, gate FWHM 4 um); the transfer
model's report smooths in path length l = 2 Z_g with a Gaussian (S rms in l, times the Bromwich weight exp(12 l / T))
and averages over a bin Z_g +- half, after removing the carrier exp(i w0 l), w0 = -tau d wbar / dl, wbar(Z_g) the
Doppler frequency of the gate. The MC is treated here in the same way (`gates_mc`), with its own carrier, so that the
loss of modulus by averaging a phase gradient over the coarse gate is the same small remainder on both sides. The same
processing with a narrow window (--fine S half; default S = 20 um, bins of +-10 um) shows what the coarse gates do
to the MC itself: there the only phase gradient left inside a gate is the real one of the 4 um gate and the beam's
width (the term exp[-(n k w dv_z/dx tau)^2 / 4] of Uribe-Patarroyo and Bouma, Phys. Rev. E 94, 022604 (2016)),
which the transfer model does not have.

Per gate and angle: depth Z_g cos(theta); |g| at the lag --tref with its error (8 groups of walks); Doppler frequency
(slope of -arg g against the lag where |g| > 0.8) and its ratio to the single-scattering value 2 K0 sin(theta)
v(Z_g cos(theta)); lags at which |g| crosses 0.9 / 0.7 / 0.5 relative to the 0 degree MC at the same Z_g; the narrow
window against the coarse one; and, if the model's report exists (results_cte/tilt/tilt_<set>_N<N>.npz), model
against MC: crossing lags, Doppler frequency, largest difference of |g|.

    python compare_tilt_mc.py --set mid|shallow [--N 32] [--tag ..] [--fine 20 10] [--tref 5e-5] [--depth] [--zg 2600]
        -> results_cte/tilt/tilt_mc_<set>_N<N>[_zg2600][_depth].md / .npz / .png
--zg 2600: the tilted runs with gates to 2600 um along the beam (through the far wall) instead of those to 2000 um.
--depth: the gates of the tilted runs are placed at Z_g = z / cos(theta), z the set's gate centres, so that every angle
is compared at the same depth z in the channel (MC only; the model's gates are at fixed Z_g). After both sets have been
run in one mode, tilt_mc_lags[_depth].png shows the change of the crossing lags against depth.
CPU, seconds."""
import os, math, argparse
import numpy as np

MCF = {('pois', 0.0): 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz',
       ('skewexp', 0.0): 'results_mcG12_cases/mcC_GX_blood_skewexp_zg6000_cap15.npz',
       ('pois', 10.0): 'results_mcG12_tilt/mcC_GX_blood_cap15_tilt10.npz',
       ('pois', 20.0): 'results_mcG12_tilt/mcC_GX_blood_cap15_tilt20.npz',
       ('skewexp', 10.0): 'results_mcG12_tilt/mcC_GX_blood_skewexp_cap15_tilt10.npz',
       ('skewexp', 20.0): 'results_mcG12_tilt/mcC_GX_blood_skewexp_cap15_tilt20.npz'}
LEV = np.array([0.9, 0.7, 0.5])


def doppler(g, taus, lim=0.8):
    """Doppler frequency per gate (rad/s): least-squares slope of -arg g against the lag where |g| > lim. The lags
    are taken in increasing order and the phase relative to the estimate so far, so that no unwrapping is needed."""
    wb = np.zeros(g.shape[0])
    for j in range(1, g.shape[1] + 1):
        t = taus[:j]; ok = abs(g[:, :j]) > lim; res = np.angle(g[:, :j] * np.exp(1j * wb[:, None] * t))
        wb = wb - np.where(ok, res * t, 0.0).sum(1) / np.maximum(np.where(ok, t * t, 0.0).sum(1), 1e-300)
    return wb


def gates_mc(Z, G, ZZ, half, T, S, W0):
    """g per gate bin from the MC's G (nz, nt; first lag 0), as the transfer model's report: for each gate centre zc
    and lag, G exp(-i w0 (l - 2 zc)) (l = 2 Z, carrier w0 = W0[gate, lag], rad/um) smoothed with the Gaussian of rms
    S in l times exp(12 (l - l') / T), then the mean over the bin zc +- half (each MC gate weighted by its overlap with the bin)."""
    out = np.zeros((len(ZZ), G.shape[-1]), complex)
    for ig, zc in enumerate(ZZ):
        hz = 0.5 * (Z[1] - Z[0]); wt = np.clip(np.minimum(Z + hz, zc + half) - np.maximum(Z - hz, zc - half), 0.0, 2 * hz) / (2 * hz); sel = wt > 0   # overlap of each MC gate with the bin
        dZ = Z[sel][:, None] - Z[None, :]; KZ = wt[sel] @ np.exp(-0.5 * (2 * dZ / S) ** 2 + 12.0 / T * 2 * dZ)       # (nz,)
        y = (KZ[:, None] * G * np.exp(-2j * W0[ig][None, :] * (Z - zc)[:, None])).sum(0)
        out[ig] = y / y[0].real if y[0].real > 0 else np.nan
    return out


def process(d, ZZ, half, T, S, nt, iters=2):
    """g (ng, nt lags without 0), per group, carrier W0 and Doppler frequency for one MC file (iters = 0: no carrier
    removed, plain smoothing)."""
    Z = d['Z']; taus = d['taus'][1:nt + 1]; G = d['G'][:, :nt + 1]; Gg = d['Ggroups'][:, :, :nt + 1]
    W0 = np.zeros((len(ZZ), nt + 1)); g = gates_mc(Z, G, ZZ, half, T, S, W0)
    for _ in range(iters):
        wb = doppler(g[:, 1:], taus); W0[:, 1:] = -np.gradient(wb, 2 * ZZ)[:, None] * taus[None, :]; g = gates_mc(Z, G, ZZ, half, T, S, W0)
    gg = np.array([gates_mc(Z, x, ZZ, half, T, S, W0) for x in Gg])
    return g[:, 1:], gg[:, :, 1:], W0[:, 1:], doppler(g[:, 1:], taus), np.array([doppler(x[:, 1:], taus) for x in gg])


if __name__ == '__main__':
    from run_cte_curve import SETS
    from run_cte_tilt import vprof
    from run_cte_beam import DCH
    from curve_shape_mc import tau_at
    from cte_slab import K0
    ap = argparse.ArgumentParser()
    ap.add_argument('--set', default='mid'); ap.add_argument('--N', type=int, default=32); ap.add_argument('--tag', default='')
    ap.add_argument('--fine', nargs=2, type=float, default=[20.0, 10.0], help='S and half bin (um) of the narrow window')
    ap.add_argument('--tref', type=float, default=5e-5); ap.add_argument('--ntau', type=int, default=20, help='number of MC lags used')
    ap.add_argument('--out', default='results_cte'); ap.add_argument('--depth', action='store_true'); ap.add_argument('--zg', type=int, default=2000, help='tilted runs with gates to 2000 or 2600 um (files _zg2600; output tag _zg2600)')
    a = ap.parse_args(); st = SETS[a.set]; T, S = st['T'], st['S']; z0, z1, dzg, HALF = st['gates']; ZZ = np.arange(z0, z1 + 1.0, dzg)
    name = f'{a.set}_N{a.N}' + (f'_{a.tag}' if a.tag else ''); fm = f'{a.out}/tilt/tilt_{name}.npz'
    mod = np.load(fm) if os.path.exists(fm) and not a.depth else None; sfx = ('' if a.zg == 2000 else f'_zg{a.zg}') + ('_depth' if a.depth else '')
    out = {'Z': ZZ}; R = {}; profs = ['pois', 'skewexp']; ths = [0.0, 10.0, 20.0]
    for (pr, th), f in MCF.items():
        if th and a.zg != 2000: f = f.replace('_cap15', f'_zg{a.zg}_cap15')
        d = np.load(f if os.path.exists(f) else '../../../' + f, allow_pickle=True); taus = d['taus'][1:a.ntau + 1]; Zmax = float(d['Z'][-1])
        Zb = ZZ / math.cos(math.radians(th)) if a.depth else ZZ                  # gate centres along the beam
        g, gg, W0, wb, wbg = process(d, Zb, HALF, T, S, a.ntau); gf, ggf, _, wbf, _ = process(d, Zb, a.fine[1], T, a.fine[0], a.ntau)
        gpl = process(d, Zb, HALF, T, S, a.ntau, iters=0)[0]
        ok = Zb + HALF + S <= Zmax + 1e-6                                        # the window (rms S / 2 in Z_g) reaches 2 rms beyond the bin
        R[pr, th] = dict(g=g, gg=gg, W0=W0, wb=wb, wbg=wbg, gf=gf, ggf=ggf, wbf=wbf, ok=ok, taus=taus, gpl=gpl, Zb=Zb)
        k = f'{pr}_{th:g}'; out.update({k + '/g': g, k + '/g_groups': gg, k + '/carrier': W0, k + '/doppler': wb, k + '/g_fine': gf, k + '/g_plain': gpl, k + '/ok': ok})
    out['taus'] = taus; jr = int(np.argmin(abs(taus - a.tref))); ng = len(gg)
    cross = lambda t, y: tau_at(np.r_[0.0, t], np.r_[1.0, y], LEV)
    Ltx = [f'# Tilted beam: gated MC processed as the transfer model\'s report (compare_tilt_mc.py, set {a.set})', '',
           (f'Gates at depths z = {ZZ[0]:.0f}-{ZZ[-1]:.0f} um in the channel (Z_g = z / cos(theta) along the beam), bins' if a.depth else f'Gates Z_g = {ZZ[0]:.0f}-{ZZ[-1]:.0f} um along the beam, bins') + f' +-{HALF:g} um, smoothing {S:g} um rms in path length, carrier removed (the MC\'s own). '
           f'Narrow window for comparison: bins +-{a.fine[1]:g} um, {a.fine[0]:g} um rms. MC: blood (GK alpha 0.49, 35 /mm), matched backdrop, 1e7 walk pairs per run, '
           f'cap 15 deg; tilted runs to Z_g = {a.zg} um, the 0 degree runs are the earlier ones to 6000 um. Errors: standard error over {ng} groups of walks. '
           f'Gates whose smoothing window passes the last MC gate are left out.', '']
    for pr in profs:
        Ltx += [f'## {pr}', '', f'|g| at the lag {taus[jr]:.2e} s and the lag at which |g| crosses 0.5; Doppler frequency in rad/s and relative to 2 K0 sin(theta) v(Z_g cos(theta)); crossing lags of |g| at 0.9 / 0.7 / 0.5 '
                'relative to the 0 degree MC at the same ' + ('depth' if a.depth else 'Z_g') + ' (%), with the set\'s window and with the narrow one; crossing lags without the carrier removed (plain smoothing) relative to those with it (%).', '',
                '| gate (um) | angle | depth (um) | abs g | lag at 0.5 (us) | Doppler (rad/s) | / single | crossings vs 0 deg (%) | same, narrow window (%) | plain / demodulated (%) |' + (' model - MC abs g (largest over lags) | model / MC crossings 0.9 / 0.7 / 0.5 (%) | model / MC Doppler - 1 (%) |' if mod is not None else ''),
                '|---|---|---|---|---|---|---|---|---|---|' + ('---|---|---|' if mod is not None else '')]
        r0 = R[pr, 0.0]
        for i, z in enumerate(ZZ):
            for th in ths:
                r = R[pr, th]
                if not r['ok'][i]: continue
                thr = math.radians(th); z = float(r['Zb'][i]); zc = z * math.cos(thr); ag = abs(r['g'][i]); eg = abs(r['gg'][:, i]).std(0, ddof=1) / math.sqrt(ng)
                ws = 2 * K0 * math.sin(thr) * float(vprof(zc, pr)) if zc < DCH else float('nan'); ew = r['wbg'][:, i].std(ddof=1) / math.sqrt(ng)
                tc = cross(taus, ag); tc0 = cross(taus, abs(r0['g'][i]))
                tcg = np.array([cross(taus, abs(x[i])) / cross(taus, abs(y[i])) for x, y in zip(r['gg'], r0['gg'])]); etc = 100 * np.nanstd(tcg, 0, ddof=1) / math.sqrt(ng)
                tf = cross(taus, abs(r['gf'][i])); tf0 = cross(taus, abs(r0['gf'][i])); tp = cross(taus, abs(r['gpl'][i]))
                line = (f'| {z:.0f} | {th:g} | {zc:.0f} | {ag[jr]:.4f} +- {eg[jr]:.4f} | {1e6 * tc[2]:.1f} | {r["wb"][i]:.0f} +- {ew:.0f} | ' + (f'{r["wb"][i] / ws:.4f}' if th and ws == ws and ws > 0 else '-') + ' | '
                        + (' / '.join(f'{100 * (x / y - 1):+.1f} ({e:.1f})' for x, y, e in zip(tc, tc0, etc)) if th else '-') + ' | '
                        + (' / '.join(f'{100 * (x / y - 1):+.1f}' for x, y in zip(tf, tf0)) if th else '-') + ' | ' + ' / '.join(f'{100 * (x / y - 1):+.1f}' for x, y in zip(tp, tc)) + ' |')
                if mod is not None:
                    k = f'{pr}_{th:g}'
                    if k + '/g' in mod.files:
                        im = int(np.argmin(abs(mod['Z'] - z))); tm = mod['taus']; gm = mod[k + '/g'][im]; jj = [int(np.argmin(abs(taus - t))) for t in tm]
                        dg = abs(gm) - ag[jj]; jx = int(np.argmax(abs(dg))); tcm = cross(tm, abs(gm)); tcd = cross(taus[jj], ag[jj]); wm = doppler(gm[None, :], tm)[0]
                        line += (f' {dg[jx]:+.4f} (at {tm[jx]:.1e} s, MC error {eg[jj][jx]:.4f}) | ' + ' / '.join(f'{100 * (x / y - 1):+.1f}' for x, y in zip(tcm, tcd)) + ' | '
                                 + (f'{100 * (wm / r["wb"][i] - 1):+.2f}' if th else '-') + ' |')
                    else: line += ' - | - | - |'
                Ltx.append(line)
                if th: out[f'{pr}_{th:g}/lagratio'] = np.vstack([out.get(f'{pr}_{th:g}/lagratio', np.zeros((0, 4))), np.r_[zc, tc / tc0]])
        Ltx.append('')
    fo = f'{a.out}/tilt/tilt_mc_{name}{sfx}'; np.savez(fo + '.npz', **out)
    open(fo + '.md', 'w', encoding='utf-8', newline='\n').write('\n'.join(Ltx) + '\n'); print('\n'.join(Ltx))
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    col = {0.0: '#2a78d6', 10.0: '#e0791f', 20.0: '#1f9d6b'}; gi = [i for i in np.linspace(0, len(ZZ) - 1, 4).round().astype(int) if R['pois', 20.0]['ok'][i]] or [0]
    fig, ax = plt.subplots(2, len(gi), figsize=(3.6 * len(gi), 6.4), squeeze=False, sharex=True, sharey=True)
    for ir, pr in enumerate(profs):
        for ic, i in enumerate(gi):
            x = ax[ir, ic]
            for th in ths:
                r = R[pr, th]; x.plot(1e3 * taus, abs(r['g'][i]), 'o', ms=3.5, color=col[th], label=f'MC {th:g} deg')
                k = f'{pr}_{th:g}'
                if mod is not None and k + '/g' in mod.files:
                    im = int(np.argmin(abs(mod['Z'] - ZZ[i]))); x.plot(1e3 * mod['taus'], abs(mod[k + '/g'][im]), '-', lw=1.5, color=col[th], label=f'transfer {th:g} deg')
            x.set_xscale('log'); x.set_title(f'{pr}, Z_g = {ZZ[i]:.0f} um', fontsize=9); x.grid(alpha=0.25, lw=0.5)
            if ir == 1: x.set_xlabel('lag (ms)')
            if ic == 0: x.set_ylabel('|g|')
    ax[0, 0].legend(fontsize=7, frameon=False); ax[0, 0].set_ylim(0, 1.02); fig.tight_layout(); fig.savefig(fo + '.png', dpi=140)
    # change of the crossing lags against depth, both sets
    fs = [f'{a.out}/tilt/tilt_mc_{x}_N{a.N}' + (f'_{a.tag}' if a.tag else '') + sfx + '.npz' for x in ('shallow', 'mid')]
    if all(os.path.exists(x) for x in fs):
        fig, ax = plt.subplots(1, 2, figsize=(9.6, 4.0), sharey=True)
        for x, pr in zip(ax, profs):
            for th in ths[1:]:
                for ils, (jl, ls) in enumerate(((0, '-'), (2, '--'))):
                    for iff, ff in enumerate(fs):
                        d = np.load(ff); k = f'{pr}_{th:g}/lagratio'
                        if k in d.files: x.plot(d[k][:, 0], 100 * (d[k][:, 1 + jl] - 1), ls, lw=1.6, marker='o', ms=3, color=col[th], label=f'{th:g} deg, |g| = {LEV[jl]:g}' if iff == 0 else None)
                x.axhline(100 * (1 / math.cos(math.radians(th)) - 1), color=col[th], lw=0.8, ls=':')
            x.axhline(0, color='0.5', lw=0.6); x.set_title(pr, fontsize=10); x.set_xlabel('depth in the channel (um)' if a.depth else 'gate Z_g along the beam (um)'); x.grid(alpha=0.25, lw=0.5)
        ax[0].set_ylabel('crossing lag, tilted / 0 deg - 1 (%)'); ax[0].legend(fontsize=8, frameon=False, title='gated MC; dotted: 1 / cos(angle) - 1', title_fontsize=8)
        fig.tight_layout(); fig.savefig(f'{a.out}/tilt/tilt_mc_lags{sfx}.png', dpi=140)
