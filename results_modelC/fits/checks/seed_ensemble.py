"""Seed ensemble of the smoothed model-C fits (run_seed_ensemble.bat, agreed with Gijs on 2 Dec 2026; CPU).
Seeds 2 (the earlier fits) and 4-7: each seed's own 2^22-chain library and 2^25-chain control-variate runs, same data,
start and settings (gates to 3 mm, --smooth-wide 200 from 1 mm, 3 outer iterations). Fits of (a) the exact-model test
(synthetic data from seed 3, smoothed) and (b) the gated-MC data. Per fit: median (rms) error per band, % of v_max;
across seeds: mean and standard deviation of the band medians and of v_est(z) - v_true(z), and the error of the
ensemble-mean profile. Missing seeds are skipped.
Usage (project folder): python results_modelC/fits/checks/seed_ensemble.py -> results_modelC/fits/seed_ensemble.md, .png
"""
import os, sys
sys.path.insert(0, os.getcwd())
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from invert_model_c import band_errors

F = 'results_modelC/fits'
SETS = {'exact-model test (synthetic data, seed 3)': 'invc_blood_synthC20s3w200_zg6000_cap15_C_th20_z3000_n26w200',
        'gated-MC data': 'invc_blood_zg6000_cap15_C_th20_z3000_n26w200'}
SEEDS = (2, 4, 5, 6, 7)
VMAX = 5000.0


def load(base, s):
    f = f'{F}/{base}{"" if s == 2 else f"s{s}"}.npz'
    return np.load(f, allow_pickle=True) if os.path.exists(f) else None


L = ['# Seed ensemble of the smoothed model-C fits (seed_ensemble.py)\n',
     'Each seed: its own 2^22-chain library and 2^25-chain control-variate runs; data, start and settings as the seed-2 '
     'fits (gates to 3 mm, wide part smoothed over gates, w1 = 200 um from 1 mm, 3 outer iterations). Errors: median (rms) '
     'of v_est - v_true per band, % of v_max.\n']
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
for (title, base), a in zip(SETS.items(), ax):
    L += [f'\n## {title}\n', '| seed | chi2/n | true profile chi2/n | 0-0.5 mm | 0.5-1 mm | 1-1.5 mm | 1.5-2 mm |',
          '|---|---|---|---|---|---|---|']
    E = []; med = []
    for s in SEEDS:
        R = load(base, s)
        if R is None:
            L.append(f'| {s} | not available | | | | | |'); continue
        z = R['zc']; e = 100 * (R['v_est'] - R['v_true']) / VMAX; m = z <= 2000
        be = band_errors(z, R['v_est'], R['v_true'], VMAX, 3000.0)
        n = int(R['n'])
        L.append(f'| {s} | {float(R["chi2"]) / n:.2f} | {float(R["chi2_true"]) / n:.2f} | '
                 + ' | '.join(f'{b[0]:+.1f} ({b[1]:.1f})' for b in be) + ' |')
        E.append(e); med.append([b[0] for b in be])
        a.plot(z[m] / 1000, e[m], lw=1.3, label=f'seed {s}')
    if len(E) >= 2:
        E = np.array(E); med = np.array(med)
        mean_e = E.mean(axis=0); sd_e = E.std(axis=0, ddof=1)
        Rm = load(base, 2) if load(base, 2) is not None else R
        vbar = Rm['v_true'] + mean_e * VMAX / 100
        bm = band_errors(Rm['zc'], vbar, Rm['v_true'], VMAX, 3000.0)
        bands = [(0, 500), (500, 1000), (1000, 1500), (1500, 2000)]
        sdb = [float(np.sqrt(np.mean(sd_e[(z > lo) & (z <= hi)] ** 2))) for lo, hi in bands]
        L += ['', f'Across {len(E)} seeds: band medians mean ' + ' / '.join(f'{x:+.1f}' for x in med.mean(axis=0))
              + ', standard deviation ' + ' / '.join(f'{x:.1f}' for x in med.std(axis=0, ddof=1))
              + ' % of v_max; rms over the band of the seed-to-seed standard deviation of v_est(z): '
              + ' / '.join(f'{x:.1f}' for x in sdb) + ' %; ensemble-mean profile: '
              + ', '.join(f'{b[0]:+.1f} ({b[1]:.1f})' for b in bm) + ' %.']
        a.plot(z[m] / 1000, mean_e[m], color='#191919', lw=2.2, label='mean of the seeds')
        a.fill_between(z[m] / 1000, (mean_e - sd_e)[m], (mean_e + sd_e)[m], color='#191919', alpha=0.12, lw=0,
                       label='mean +- 1 sd')
    a.axhline(0, color='#666666', lw=0.8); a.set_title(title, loc='left', fontsize=10)
    a.set_xlabel('depth z (mm)'); a.grid(color='#e6e6e6', lw=0.6); a.spines[['top', 'right']].set_visible(False)
ax[0].set_ylabel('v_est - v_true (% of v_max)'); ax[0].legend(fontsize=8, frameon=False, ncol=2)
ax[0].set_ylim(-55, 55)
fig.suptitle('Model C, smoothed fits (gates to 3 mm): spread over independent chain seeds', fontsize=11, x=0.01, ha='left')
fig.tight_layout(); fig.savefig(f'{F}/seed_ensemble.png', dpi=125)
open(f'{F}/seed_ensemble.md', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
