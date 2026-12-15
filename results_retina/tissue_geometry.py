"""Geometries of the static-tissue runs (step 4 of SUMMARY_retina.md), drawn to scale: no tissue, tissue below the
vessel (vessel on top, as a pial vessel on cortex), tissue above and below (vascular layer inside the tissue, as in
the retina) with the strongly scattering placeholder and with the retina-like values. Thicknesses, plane depths and
optical properties are read from the field runs' own arguments (results_retina/field_cap_gk170*.npz,
field_art30_gk170_sand.npz), the screen positions from retina_kernel.tissue_layout.

    python results_retina/tissue_geometry.py results_retina/tissue_geometry
    python results_retina/tissue_geometry.py results_retina/tissue_geometry_cortex cortex

The second form (15 Dec 2026) draws the cortex-like runs of run_tissue_cortex.sh (grey matter after Yaroslavsky et al.
2002) in place of the 10/mm placeholder.
"""
import os, sys, json; sys.path.insert(0, os.getcwd())
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from retina_kernel import tissue_layout

out = sys.argv[1]
GEO = [('', 'no tissue', '', '#257de0'),
       ('_below', 'tissue below', 'vessel on top, as on cortex', '#f47230'),
       ('_sand', 'above and below, strong', 'vessel inside the tissue', '#00b894'),
       ('_ret', 'above and below, retina-like', 'as in the retina', '#6a4ce2')]
CORTEX = len(sys.argv) > 2 and sys.argv[2] == 'cortex'
if CORTEX:
    GEO[1] = ('_cxb', 'tissue below, cortex-like', 'vessel on top, as on cortex', GEO[1][3])
    GEO[2] = ('_cxs', 'above and below, cortex-like', 'vessel inside the cortex', GEO[2][3])
ST = GEO[2][0]
BLOOD, INK, MUTE = '#c0392b', '0.15', '0.45'


def args(tag, v='cap'):
    F = np.load(f'results_retina/field_{v}_gk170{tag}.npz', allow_pickle=True)
    A = json.loads(str(F['args']))
    A['fin'] = float(F['fin']); A['fin_t'] = float(F['fin_t']) if 'fin_t' in F.files else 1.0
    for q in ('tis_mus_a', 'tis_ta', 'tis_mus_b'):
        A.setdefault(q, 0.0)
    return A


A0 = args(ST); a_cap, a_art = A0['a'], args(ST, 'art30')['a']
H = np.array(A0['h']); hmax = H[-1]
k = 2 * np.pi * A0['n'] / A0['lam0']; zR = k * A0['w0'] ** 2 / 2
ztop, zbot, xmax = -(A0['tis_ta'] + 28), hmax + 16, 92.0
zz = np.linspace(ztop, zbot, 400); wz = A0['w0'] * np.sqrt(1 + (zz / zR) ** 2)

fig = plt.figure(figsize=(12.6, 9.4))
gs = fig.add_gridspec(2, 4, height_ratios=[5.9, 2.0], left=0.065, right=0.985, top=0.905, bottom=0.02, wspace=0.07, hspace=0.16)
for i, (tag, title, sub, col) in enumerate(GEO):
    A = args(tag); ax = fig.add_subplot(gs[0, i])
    ta = A['tis_ta'] if A['tis_mus_a'] > 0 else 0.0
    shade = 0.30 if max(A['tis_mus_a'], A['tis_mus_b']) > 5 else 0.13
    if ta:
        ax.axhspan(-ta, 0, color=col, alpha=shade, lw=0)
    if A['tis_mus_b'] > 0:
        ax.axhspan(0, hmax, color=col, alpha=shade, lw=0)
    ax.fill_betweenx(zz, -wz, wz, color='#f2c14e', alpha=0.45, lw=0)                      # unscattered beam
    for h in H[H > 0]:
        ax.plot([-xmax, xmax], [h, h], color=INK, lw=0.9)
    ax.add_patch(Circle((0, 0), a_art, fc='none', ec=BLOOD, lw=1.1, ls=(0, (4, 2.5)), zorder=4))
    ax.add_patch(Circle((0, 0), a_cap, fc=BLOOD, ec=BLOOD, lw=0.8, zorder=5))
    (zeta, _), (zs, _) = tissue_layout(H, ta, A.get('tis_dz', 12.5))
    for z in list(-zeta) + (list(zs) if A['tis_mus_b'] > 0 else []):                      # static phase screens
        ax.plot([xmax - 9, xmax], [z, z], color=col, lw=1.2, solid_capstyle='butt')
    xt = 20.0
    if ta:
        ax.text(xt, -0.5 * ta - 20, f"static tissue\n$\\mu_s$ {A['tis_mus_a']:g} /mm\ng {A['tis_g']:g}", fontsize=8.5, color=INK, va='center', linespacing=1.25)
        ax.annotate('', (-xmax + 13, -ta), (-xmax + 13, 0), arrowprops=dict(arrowstyle='<->', color=INK, lw=0.9, shrinkA=0, shrinkB=0))
        ax.text(-xmax + 17, -0.5 * ta, f'{ta:g} um', fontsize=8.5, color=INK, va='center', rotation=90)
    else:
        ax.text(xt, -75, 'clear\n(no scattering)', fontsize=8.5, color=MUTE, va='center', linespacing=1.25)
    ax.text(xt, -27, f"blood\n$\\mu_s$ {A['mus']:g} /mm\ng {A['g']:g}", fontsize=8.5, color=BLOOD, va='center', linespacing=1.25)
    if A['tis_mus_b'] > 0:
        ax.text(xt, 112, f"static tissue\n$\\mu_s$ {A['tis_mus_b']:g} /mm\ng {A['tis_g']:g}", fontsize=8.5, color=INK, va='center', linespacing=1.25)
    else:
        ax.text(xt, 112, 'clear\n(no scattering)', fontsize=8.5, color=MUTE, va='center', linespacing=1.25)
    ax.text(xt, 200, 'static plane\nat depth h', fontsize=8.5, color=INK, va='center', linespacing=1.25)
    ax.annotate('', (-xmax + 13, 0), (-xmax + 13, hmax), arrowprops=dict(arrowstyle='<->', color=INK, lw=0.9, shrinkA=0, shrinkB=0))
    ax.text(-xmax + 17, 200, f'h = 0 to {hmax:g} um', fontsize=8.5, color=INK, va='center', rotation=90,
            bbox=dict(fc='white', ec='none', alpha=0.0, pad=0))
    if i == 0:
        ax.annotate(f"beam, $w_0$ = {A['w0']:g} um,\nfocus at the vessel", (-A['w0'] * 1.02, -52), (-xmax + 5, -112), fontsize=8.5, color=INK, va='center',
                    arrowprops=dict(arrowstyle='-', color=MUTE, lw=0.7), linespacing=1.25)
        ax.annotate(f'capillary {2 * a_cap:g} um', (-a_cap, 0), (-xmax + 22, -14), fontsize=8, color=BLOOD, va='center',
                    arrowprops=dict(arrowstyle='-', color=BLOOD, lw=0.7))
        ax.annotate(f'arteriole {2 * a_art:g} um', (-a_art * 0.72, a_art * 0.72), (-xmax + 22, 17.5), fontsize=8, color=BLOOD, va='center',
                    arrowprops=dict(arrowstyle='-', color=BLOOD, lw=0.7))
    ax.set_xlim(-xmax, xmax); ax.set_ylim(zbot, ztop); ax.set_aspect('equal')
    ax.set_title(f'({"abcd"[i]}) {title}' + (f'\n{sub}' if sub else '\n'), loc='left', fontsize=9.5, color=col, fontweight='bold', linespacing=1.3)
    ax.set_xticks([-50, 0, 50]); ax.set_xlabel('across the vessel, x (um)', fontsize=9)
    ax.set_yticks(sorted({-A0['tis_ta'], *H})); ax.tick_params(labelsize=8.5, length=3)
    if i == 0:
        ax.set_ylabel('depth below the vessel plane, z (um)', fontsize=9)
    else:
        ax.tick_params(labelleft=False)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)

# optical properties per layer
S, R = args(ST), args('_ret')


def ev(x):
    return f'{x:.2g}' if x < 1 else f'{x:.1f}'


def tis(A, name, src):
    return [name, f"{A['tis_mus_b']:g}", f"{A['tis_g']:g}", 'Henyey-Greenstein', f"{100 * A['fin_t']:.1f} %", f"{A['tis_ta']:g} um above; h below",
            f"{ev(A['tis_mus_a'] * 1e-3 * A['tis_ta'])} above; {ev(A['tis_mus_b'] * 1e-3 * hmax)} below (h = {hmax:g} um)", src]


rows = [['blood (moving vessel)', f"{S['mus']:g}", f"{S['g']:g}", f"Gegenbauer, alpha {S['alpha']:g}", f"{100 * S['fin']:.1f} %",
         f'diameter {2 * a_cap:g} um or {2 * a_art:g} um', f"{ev(S['mus'] * 2e-3 * a_cap)} (capillary), {ev(S['mus'] * 2e-3 * a_art)} (arteriole)",
         'placeholder; alpha: Friebel 2006'],
        tis(S, 'grey matter (b, c)', 'Yaroslavsky et al. 2002, in vitro') if CORTEX else tis(S, 'strong tissue (b, c)', 'placeholder, not sourced'),
        tis(R, 'retina-like tissue (d)', 'Hammer et al. 1995, ex vivo'),
        ['static plane', '', '', 'delta-correlated backscatter', '', f"at h = {', '.join(f'{h:g}' for h in H)} um", '', 'one depth per evaluation']]
cols = ['layer', '$\\mu_s$ (1/mm)', 'g', 'phase function', f"within {S['thc']:g} deg", 'thickness along the beam', 'scattering events $\\mu_s t$ on the axis', 'source of the values']
tax = fig.add_subplot(gs[1, :]); tax.axis('off')
tb = tax.table(cellText=rows, colLabels=cols, loc='upper center', cellLoc='left', colLoc='left',
               colWidths=[0.135, 0.058, 0.035, 0.143, 0.08, 0.19, 0.194, 0.165])
tb.auto_set_font_size(False); tb.set_fontsize(8); tb.scale(1, 1.55)
for (r, c), cell in tb.get_celld().items():
    cell.set_edgecolor('0.8'); cell.set_linewidth(0.5); cell.PAD = 0.03
    if r == 0:
        cell.set_text_props(fontweight='bold'); cell.set_facecolor('0.94')
for r, colr in ((1, BLOOD), (2, GEO[2][3]), (3, GEO[3][3])):
    tb[r, 0].set_text_props(color=colr, fontweight='bold')
tax.text(0.0, -0.02, f"All media: refractive index {S['n']:g}, no absorption. Scattering within {S['thc']:g} deg of the forward direction forms the phase screens; the rest is counted as loss.\n"
         f"The static tissue fills the space from the vessel plane down to the evaluated plane. Yellow: unscattered beam ($\\pm w(z)$, {S['lam0'] * 1e3:.0f} nm). Flow is out of the page.\n"
         f"Ticks at the right edge: static phase screens (at most {S['tis_dz']:g} um apart). "
         "Dashed circle: the arteriole; filled: the capillary.",
         fontsize=8, color=INK, transform=tax.transAxes, va='bottom', linespacing=1.45)
fig.suptitle('Geometries of the static-tissue runs, to scale (depth and width in um)', fontsize=11, x=0.065, ha='left', y=0.975)
fig.savefig(out + '.png', dpi=150)
print('saved', out + '.png')
