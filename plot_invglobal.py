"""Figure and summary for the global g(tau) inversion (results_invglobal/invg_*.npz)."""
import os, glob, sys
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = sys.argv[1] if len(sys.argv) > 1 else 'results_invglobal'
os.makedirs(D, exist_ok=True)
R = {os.path.basename(f)[5:-4]: dict(np.load(f, allow_pickle=True)) for f in sorted(glob.glob(os.path.join(D, 'invg_*.npz')))}
panels = [('ps1', '4 µm PS, µs = 1/mm', ['ps1_XM_real']),
          ('ps5', '4 µm PS, µs = 5/mm', ['ps5_XM_real', 'ps5_XM_gauss']),
          ('ps10', '4 µm PS, µs = 10/mm', ['ps10_XM_real']),
          ('blood', 'Blood, Gegenbauer α = 1', ['blood_XM_real', 'blood_XM_gauss']),
          ('blood49', 'Blood, Gegenbauer α = 0.49', ['blood_XM_real_results_mcC_gk049', 'blood_XM_real_results_mcC_gk049_1.0'])]
lab = {'real': 'EHF, real phase function', 'gauss': 'EHF, Gaussian kernel (old)', '1.0': 'EHF assuming α = 1 (mismatch)'}
col = {'real': '#2a6fdb', 'gauss': '#d9480f', '1.0': '#7048e8'}
fig, ax = plt.subplots(2, 5, figsize=(19, 7.2), sharex='col', gridspec_kw=dict(height_ratios=[2, 1]))
for c, (key, title, cases) in enumerate(panels):
    A, B = ax[0, c], ax[1, c]
    first = True
    for cs in cases:
        if cs not in R: continue
        r = R[cs]; z = r['zc'] / 1000; m = z <= r['Z'].max() / 1000 + 1e-9
        kind = '1.0' if cs.endswith('_1.0') else str(r['kernel'])
        if first:
            A.plot(z[m], r['v_true'][m] / 1000, color='0.2', lw=2.5, alpha=0.35, label='true v(z)'); first = False
        A.plot(z[m], r['v_est'][m] / 1000, color=col[kind], lw=1.6, label=lab[kind])
        B.plot(z[m], 100 * (r['v_est'][m] - r['v_true'][m]) / 5000, color=col[kind], lw=1.4)
    A.set_title(title, fontsize=11); A.set_ylim(0, 6)
    B.axhline(0, color='0.5', lw=0.8); B.set_ylim(-40, 40); B.set_xlabel('depth z (mm)')
    if c == 0:
        A.set_ylabel('v (mm/s)'); B.set_ylabel('error (% of v_max)')
    A.legend(fontsize=8, loc='lower center', frameon=False)
    for a in (A, B):
        a.grid(alpha=0.25)
fig.suptitle('Global inversion of stage C Monte Carlo g(τ) curves (exact kinematics, realistic phase functions) with the paraxial 3D EHF model', fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(D, 'invert_global.png'), dpi=130)

def bands(r):
    mus = {'ps1': 1, 'ps5': 5, 'ps10': 10}.get(str(r['medium']), 35)
    mz = mus * 1e-3 * r['zc']; e = 100 * (r['v_est'] - r['v_true']) / 5000; inside = r['zc'] <= r['Z'].max()
    out = []
    for lo, hi in [(0, 2.5), (2.5, 10), (10, 1e9)]:
        s = (mz >= lo) & (mz < hi) & inside
        out.append(f"{np.median(e[s]):+.1f} ({np.sqrt(np.mean(e[s] ** 2)):.1f})" if s.any() else '-')
    return out
L = ['# Global flow inversion from whole g(τ) curves (Claude, 24 Nov 2026)', '',
     'Data: stage C Monte Carlo (results_mcC*, exact kinematics), every 5th plane, all 26 lags. Model: paraxial 3D EHF, plane velocity v(Z).',
     'v(z): clamped cubic B-spline, 10 inner knots, v = 0 at the wall(s); weak second-difference penalty; Levenberg-Marquardt with depth continuation',
     '(shallow third, two thirds, all planes) from a one-parameter starting shape. Noise: MC scatter from Im g plus a 0.005 floor.', '',
     'Error = v_est - v_true in % of v_max = 5 mm/s: median (rms) per band in µs z.', '',
     '| data | model | µs z < 2.5 | 2.5-10 | > 10 | chi2/n fit | chi2/n true v | chi2/n true v - 1 mm/s |', '|---|---|---|---|---|---|---|---|']
order = ['ps5_SELF_real', 'ps1_XM_real', 'ps5_XM_real', 'ps10_XM_real', 'blood_XM_real', 'blood_XM_real_results_mcC_gk049',
         'ps5_P_gauss', 'ps5_XM_gauss', 'blood_XM_gauss', 'blood_XM_real_results_mcC_gk049_1.0']
names = {'ps5_SELF_real': ('PS µs=5, EHF-real synthetic + noise 0.01', 'EHF real'), 'ps1_XM_real': ('PS µs=1 MC (Mie)', 'EHF real'),
         'ps5_XM_real': ('PS µs=5 MC (Mie)', 'EHF real'), 'ps10_XM_real': ('PS µs=10 MC (Mie)', 'EHF real'),
         'blood_XM_real': ('blood MC (GK α=1)', 'EHF real α=1'), 'blood_XM_real_results_mcC_gk049': ('blood MC (GK α=0.49)', 'EHF real α=0.49'),
         'ps5_P_gauss': ('PS µs=5 MC paraxial Gaussian', 'EHF Gaussian'), 'ps5_XM_gauss': ('PS µs=5 MC (Mie)', 'EHF Gaussian (old)'),
         'blood_XM_gauss': ('blood MC (GK α=1)', 'EHF Gaussian (old)'), 'blood_XM_real_results_mcC_gk049_1.0': ('blood MC (GK α=0.49)', 'EHF real α=1 (mismatch)')}
for k in order:
    if k not in R: continue
    r = R[k]; n = float(r['n']); b = bands(r)
    L.append(f"| {names[k][0]} | {names[k][1]} | {b[0]} | {b[1]} | {b[2]} | {float(r['chi2'])/n:.2f} | {float(r['chi2_true'])/n:.2f} | {float(r['chi2_shift'])/n:.2f} |")
open(os.path.join(D, 'SUMMARY_invert_global.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('\n'.join(L))
