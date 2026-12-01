"""Mie phase functions of 4 and 5 um polystyrene spheres at 1310 nm, polar and Cartesian (CPU; Claude, 1 Dec 2026).

Same settings as the PS runs (run_mc_gated.py, run_model_c.py): n_PS(1.31 um) = 1.5744 from the Cauchy fit of Ma et al.,
Phys Med Biol 48, 4165 (2003); background medium n_m = NIDX = 1.326 (the single index of the whole simulation); Gaussian
size spread cv = 2 %, size-averaged with weight N(d) sigma_sca(d) (phasefn.mie_table). For comparison the table also
gives the spheres in water, n_m = 1.3202 at 1.303 um (Kedenburg et al., Opt Mater Express 2, 1588 (2012), 20 C), which
is not used in any run. p is normalised to 1 over the sphere; plotted as 4 pi p (1 = isotropic).
Writes <out>.png and <out>.md.
Usage: python plot_ps_phasefn.py [--out results_mcC/ps_phasefn_4_5um]
"""
import math, argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ehf_core import NIDX, LAM0
from phasefn import mie_table, _trapz

INK, GRID = '#191919', '#666666'
COL = {4.0: '#1b64be', 5.0: '#f47230'}
N_WATER = 1.3202
p = argparse.ArgumentParser()
p.add_argument('--out', default='results_mcC/ps_phasefn_4_5um')
p.add_argument('--cv', type=float, default=0.02)
a = p.parse_args()
n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4


def case(d, nm):
    t = mie_table(d, n_ps, nm, LAM0, cv=a.cv)
    th = t.theta
    wn = np.exp(-0.5 * np.linspace(-3, 3, 41) ** 2) if a.cv > 0 else np.ones(1)   # the weights of mie_table
    sig = 2 * math.pi * _trapz(t.p * np.sin(th), th) / wn.sum()        # number-mean scattering cross-section (um^2)
    pn = t.p / (2 * math.pi * _trapz(t.p * np.sin(th), th))             # per sr, integral 1
    return dict(th=th, p4=4 * math.pi * pn, g=t.g, x=t.x, m=n_ps / nm, sig=sig, Q=sig / (math.pi * d * d / 4))


R = {(d, nm): case(d, nm) for d in (4.0, 5.0) for nm in (NIDX, N_WATER)}


def at(c, deg):
    return float(np.interp(math.radians(deg), c['th'], c['p4']))


# ------------------------------------------------------------------ table
L = ['# Mie phase functions of polystyrene spheres at 1310 nm\n',
     f'n_PS = {n_ps:.4f} (Ma et al. 2003), size spread cv = {a.cv:g} (Gaussian, weight N(d) sigma_sca(d)). '
     f'Runs use n_m = {NIDX} (the simulation index); water n_m = {N_WATER} (Kedenburg et al. 2012, 1.303 um, 20 C) for '
     'comparison only. 4 pi p = 1 is isotropic. Q_sca = sigma_sca / (pi d^2 / 4) with the nominal d.\n',
     '| d (um) | n_m | m | x = k d / 2 | g | Q_sca | 4 pi p(0) | 4 pi p(90 deg) | 4 pi p(180 deg) | p(175) / p(180) | '
     'p(170) / p(180) | share of scattering beyond 90 deg |',
     '|---|---|---|---|---|---|---|---|---|---|---|---|']
for (d, nm), c in R.items():
    th, p4 = c['th'], c['p4']
    back = _trapz((p4 * np.sin(th))[th >= math.pi / 2], th[th >= math.pi / 2]) / 2
    L.append(f'| {d:g} | {nm:.4f} | {c["m"]:.4f} | {c["x"]:.2f} | {c["g"]:.4f} | {c["Q"]:.3f} | {p4[0]:.0f} | '
             f'{at(c, 90):.4f} | {at(c, 180):.3f} | {at(c, 175) / at(c, 180):.2f} | {at(c, 170) / at(c, 180):.2f} | '
             f'{back:.4f} |')
open(a.out + '.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('\n'.join(L))

# ------------------------------------------------------------------ figure
fig = plt.figure(figsize=(15, 6.2))
axp = fig.add_subplot(1, 3, 1, projection='polar')
axc = fig.add_subplot(1, 3, 2); axb = fig.add_subplot(1, 3, 3)
lo = -2.5                                                               # lowest decade of 4 pi p in the polar plot
for d, sgn in ((4.0, 1), (5.0, -1)):
    c = R[(d, NIDX)]
    r = np.clip(np.log10(c['p4']), lo, None) - lo
    lab = f'{d:g} um (x = {c["x"]:.1f}, g = {c["g"]:.3f})'
    axp.plot(sgn * c['th'], r, color=COL[d], lw=1.3, label=f'{d:g} um ({"upper" if sgn > 0 else "lower"} half)')
    axc.semilogy(np.degrees(c['th']), c['p4'], color=COL[d], lw=1.3, label=lab)
    s = c['th'] >= math.radians(140)
    axb.semilogy(np.degrees(c['th'][s]), c['p4'][s], color=COL[d], lw=1.6, label=lab)
top = max(np.log10(R[(d, NIDX)]['p4'][0]) for d in (4.0, 5.0))
hi = top + 0.15                                                         # just above the forward peak
axp.set_rlim(0, hi - lo)
ks = range(math.ceil(lo), math.floor(hi) + 1)
axp.set_rticks([k - lo for k in ks])
axp.set_yticklabels([f'$10^{{{k}}}$' for k in ks], fontsize=7, color=GRID)
axp.set_rlabel_position(100)
axp.set_thetagrids(range(0, 360, 30), [f'{t if t <= 180 else 360 - t}°' for t in range(0, 360, 30)], fontsize=8)
axp.grid(alpha=0.35, lw=0.6)
axp.legend(fontsize=8.5, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.07), ncol=2)
axp.annotate('', xy=(0, 0), xytext=(math.pi, 0.62 * (hi - lo)),
             arrowprops=dict(arrowstyle='->', color=INK, lw=1.0))
axp.text(math.pi, 0.75 * (hi - lo), 'incident', fontsize=8, color=INK, ha='center', va='bottom')
axp.set_title('(a) polar, log radial scale; p is symmetric about the axis,\n'
              'so each half shows one size', fontsize=9.5, loc='left', color=INK, pad=22)

axc.set_xlim(0, 180); axc.set_xticks(range(0, 181, 30)); axc.set_xlabel('scattering angle theta (deg)')
axc.set_ylabel('4 pi p(theta)  (1 = isotropic)')
axc.set_title('(b) full range', fontsize=10, loc='left', color=INK)
axb.set_xlim(140, 180); axb.set_xlabel('scattering angle theta (deg)')
axb.set_title('(c) backscatter range (OCT: 180 deg is exact backscatter)', fontsize=10, loc='left', color=INK)
axc.axhline(1, color=GRID, lw=0.8, ls=':'); axc.text(178, 1.15, 'isotropic', fontsize=8, color=GRID, ha='right')
for x in (axc, axb):
    x.grid(alpha=0.25, lw=0.6, which='both')
    for sp in ('top', 'right'):
        x.spines[sp].set_visible(False)
    x.legend(fontsize=8.5, frameon=False, loc='upper right' if x is axc else 'upper left')
fig.suptitle(f'Mie phase function of polystyrene spheres, 1310 nm: n_PS = {n_ps:.4f} in n_m = {NIDX} (as in the PS runs), '
             f'size spread {100 * a.cv:g} %', fontsize=11, x=0.01, ha='left', color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(a.out + '.png', dpi=140)
print('wrote', a.out + '.png', a.out + '.md')
