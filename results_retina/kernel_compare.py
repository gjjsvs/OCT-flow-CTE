"""Kernel shape of blood and the projection of a thin vessel: Gaussian-Born (g = 0.98) against the Gegenbauer kernel with
alpha = 1.7 (Friebel et al. 2006) and alpha = 0.49 (Hammer et al. 2001), all with mus = 80/mm and mean cosine 0.98.

Table (markdown) and figure. P = 1 - |g| on the plateau: mean over the two largest displacements (16 and 24 um for the
Gaussian-Born runs, 48 and 64 um for the GK runs); 'sat' = (1 - |g|) at the second largest over that at the largest
displacement (1 = saturated). d_half = displacement at which the exact 1 - |g| reaches half of P. Clinical columns:
share of P reached at u T = 2 um and 6 um (capillary mean speed 1.3 mm/s times 1.5 ms and 4.5 ms).

    python results_retina/kernel_compare.py results_retina/kernel_compare            (840 nm runs, field_*)
    python results_retina/kernel_compare.py results_retina/kernel_compare1060 1060  (1060 nm runs, field1060_*)
"""
import os, sys, json; sys.path.insert(0, os.getcwd())
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = sys.argv[1]; tag = sys.argv[2] if len(sys.argv) > 2 else ''
KERN = [('gauss', 'Gaussian-Born', '#257de0'), ('gk170', 'GK alpha 1.7', '#f47230'), ('gk049', 'GK alpha 0.49', '#00b894')]
VES = [('cap', 'capillary 6 um'), ('art30', 'arteriole 30 um')]


def load(v, kk):
    F = np.load(f'results_retina/field{tag}_{v}_{kk}.npz', allow_pickle=True)
    M = np.load(f'results_retina/modelr{tag}_{v}_{kk}.npz', allow_pickle=True)
    return F, M


def stats(G, d):
    g = np.abs(G) / np.abs(G[..., :1])
    D = 1 - g
    P = D[..., -2:].mean(axis=-1)
    sat = D[..., -2] / np.maximum(D[..., -1], 1e-12)
    return D, P, sat


def dhalf(Dx, d, P):
    if P < 0.01:
        return np.nan
    i = np.argmax(Dx >= 0.5 * P)
    return float(np.interp(0.5 * P, Dx[:i + 1], d[:i + 1]))


A0 = json.loads(str(load('cap', 'gk170')[0]['args']))
o = open(out + '.md', 'w', encoding='utf-8')
o.write(f"# Kernel shape and the projection of a thin vessel ({A0['lam0'] * 1e3:.0f} nm, mus {A0['mus']:g}/mm, mean cosine "
        f"{A0['g']:g})\n\nProduced by "
        'kernel_compare.py. Beam centred on the vessel (x_v = 0), w0 = 8 um, focus at the vessel. P = 1 - |g| on the '
        'plateau (mean over the two largest displacements); sat = 1 - |g| at the second largest over that at the largest '
        '(1 = saturated); d_half = displacement at which the field 1 - |g| reaches P / 2; share of P reached at u T = 2 and '
        '6 um (capillary mean speed 1.3 mm/s, inter-scan 1.5 and 4.5 ms). Field = exact shared-path simulation, model R = '
        'deterministic model with the circular double-passage rule, EHF = independent legs.\n\n')
for v, vl in VES:
    o.write(f'## {vl}\n\n| kernel | h (um) | P field | P model R | P EHF | sat | d_half (um) | share at 2 um | share at 6 um | '
            'max abs dg, model R - field |\n|---|---|---|---|---|---|---|---|---|---|\n')
    for kk, kl, _ in KERN:
        F, M = load(v, kk)
        d, h = F['d'], F['h']
        Df, Pf, sf = stats(F['G_ex'][0], d); Dm, Pm, _ = stats(M['G_rule'][0], d); _, Pe, _ = stats(M['G_ind'][0], d)
        gf = 1 - Df; gm = 1 - Dm
        for ih, hh in enumerate(h):
            dh = dhalf(Df[ih], d, Pf[ih])
            s2 = np.interp(2.0, d, Df[ih]) / Pf[ih] if Pf[ih] > 0.01 else np.nan
            s6 = np.interp(6.0, d, Df[ih]) / Pf[ih] if Pf[ih] > 0.01 else np.nan
            o.write(f'| {kl} | {hh:g} | {Pf[ih]:.3f} | {Pm[ih]:.3f} | {Pe[ih]:.3f} | {sf[ih]:.2f} | {dh:.1f} | {s2:.2f} | '
                    f'{s6:.2f} | {np.max(np.abs(gm[ih] - gf[ih])):.3f} |\n')
    o.write('\n')
o.close()

fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
for row, (v, vl) in enumerate(VES):
    for kk, kl, col in KERN:
        F, M = load(v, kk)
        d, h = F['d'], F['h']
        Df, Pf, _ = stats(F['G_ex'][0], d); Dm, Pm, _ = stats(M['G_rule'][0], d); _, Pe, _ = stats(M['G_ind'][0], d)
        ax[row, 0].plot(h, Pf, '-o', color=col, lw=1.5, ms=5, label=kl)
        ax[row, 0].plot(h, Pm, 'o', mfc='white', mec=col, ms=9, mew=1.2)
        ax[row, 0].plot(h, Pe, '--', color=col, lw=1.2)
        i75 = int(np.argmin(np.abs(h - 75)))
        ax[row, 1].plot(d[1:], Df[i75, 1:], '-o', color=col, lw=1.5, ms=5)
        ax[row, 1].plot(d[1:], Dm[i75, 1:], 'o', mfc='white', mec=col, ms=9, mew=1.2)
    ax[row, 1].axvspan(2.0, 5.9, color='0.85', zorder=0, lw=0)
    ax[row, 1].set_xscale('log')
    ax[row, 0].set_title(f'({"ac"[row]}) {vl}: plateau against depth', loc='left', fontsize=10)
    ax[row, 1].set_title(f'({"bd"[row]}) {vl}: plane 75 um below', loc='left', fontsize=10)
    ax[row, 0].set_xlabel('depth of the static plane below the vessel, h (um)')
    ax[row, 0].set_ylabel('projection strength 1 - |g| on the plateau')
    ax[row, 1].set_xlabel('displacement of the vessel content between scans, u T (um)')
    ax[row, 1].set_ylabel('1 - |g|')
for a_ in ax.flat:
    a_.set_ylim(0, 1.02); a_.grid(alpha=0.3, lw=0.5)
    for s in ('top', 'right'):
        a_.spines[s].set_visible(False)
ax[0, 1].text(3.4, 0.97, 'capillary at 1.3 mm/s:\n1.5 to 4.5 ms', ha='center', va='top', fontsize=8, color='0.3')
hd, lb = ax[0, 0].get_legend_handles_labels()
hd += [plt.Line2D([], [], color='k', marker='o', ms=5, lw=1.5), plt.Line2D([], [], color='k', marker='o', mfc='white', ms=9, lw=0),
       plt.Line2D([], [], color='k', ls='--', lw=1.2)]
lb += ['field simulation (exact)', 'model R', 'EHF, independent legs']
fig.legend(hd, lb, fontsize=8, frameon=False, loc='lower center', ncol=6)
fig.suptitle(f"{A0['lam0'] * 1e3:.0f} nm, blood mus {A0['mus']:g}/mm, mean cosine {A0['g']:g}; beam centred, w0 = 8 um",
             fontsize=10, x=0.01, ha='left')
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(out + '.png', dpi=150)
print('saved', out + '.md', out + '.png')
