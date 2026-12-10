"""Figures and equations of the group-meeting talk (Dec 2026), as vector graphics (Claude, 10 Dec 2026).

Each figure is written three times: figs/<name>.svg (text as outlines: looks the same on every machine; this is the
one placed in the slides), figs/<name>.png (fallback picture for viewers without SVG support) and
figs_text/<name>.svg (text kept as text, for editing in Inkscape / Illustrator; needs Arial). Run from the project
folder through env.bat:  python talk_2026-12/make_figs.py [names ..]   (no names: all). CPU, about a minute.
All numbers come from result files already in the repository; nothing is recomputed except Mie / GK phase functions."""
import os, sys, math
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, Circle, FancyArrowPatch, Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, INK, GREY, LIGHT, PALE = '#257de0', '#f47230', '#191919', '#666666', '#d9dde3', '#eef1f5'
DBLUE, LBLUE = '#0f4a96', '#84b9f3'
RAMP = ['#84b9f3', '#519ced', '#257de0', '#1b64be', '#0f4a96', '#0e3d7e']
plt.rcParams.update({'font.family': 'Arial', 'font.size': 13, 'mathtext.fontset': 'stixsans', 'axes.edgecolor': GREY, 'axes.labelcolor': INK, 'text.color': INK,
                     'xtick.color': GREY, 'ytick.color': GREY, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'axes.linewidth': 0.9, 'lines.linewidth': 2.0, 'svg.hashsalt': 'talk'})
W0, ZF, LAM, NIDX = 30.0, 1000.0, 1.31, 1.326
FIGS = {}


def fig(f):
    FIGS[f.__name__] = f; return f


def save(fg, name, tight=True):
    kw = dict(bbox_inches='tight', pad_inches=0.04) if tight else {}
    for sub, ft, ext in (('figs', 'path', 'svg'), ('figs_text', 'none', 'svg'), ('figs', 'path', 'png')):
        os.makedirs(f'{HERE}/{sub}', exist_ok=True); plt.rcParams['svg.fonttype'] = ft
        fg.savefig(f'{HERE}/{sub}/{name}.{ext}', transparent=True, dpi=220, **kw)
    plt.close(fg); print('saved', name)


def mc(fn, zmax=3000.0, nb=10):
    """Gated MC file -> gate centres, |g| per gate (gates pooled in blocks of nb), lags."""
    o = np.load(fn, allow_pickle=True); Z, t, G = o['Z'], o['taus'], o['G']
    n = (len(Z) // nb) * nb; Z = Z[:n].reshape(-1, nb).mean(1); G = G[:n].reshape(-1, nb, G.shape[1]).mean(1); s = Z <= zmax
    return Z[s], np.abs(G[s]) / np.abs(G[s][:, :1]), t


def wbeam(z):
    zr = math.pi * NIDX * W0 ** 2 / LAM; return W0 * np.sqrt(1 + ((z - ZF) / zr) ** 2)


def profile(name, z):
    from invert_global import vprof
    from kernel_closure import xprofile
    if name == 'pois': return vprof(z, 2000.0, 5000.0)
    if name == 'skew0.8': return vprof(z, 2000.0, 5000.0, 0.8)
    if name == 'D1000v10': return vprof(z, 1000.0, 10000.0)
    return xprofile(name)(z)


NAME = {'pois': 'Poiseuille', 'skew0.8': 'skew 0.8', 'skewexp': 'skewexp', 'blunt3': 'blunt', 'D1000v10': '1 mm channel, 10 mm/s'}


# ---------------------------------------------------------------------------------------------- equations
EQS = {
    'eq_g': r'$g(Z,\tau)=\dfrac{\langle\, i(Z,t)\, i^{*}(Z,t+\tau)\,\rangle}{\langle\, |i(Z,t)|^{2}\,\rangle}$',
    'eq_single': r'$|g(Z,\tau)|=\exp\left[-\,\dfrac{v(Z)^{2}\,\tau^{2}}{w(Z)^{2}}\right]\quad\Rightarrow\quad \dfrac{1}{\tau_{c}}=\dfrac{v(Z)}{w(Z)}$',
    'eq_paths': r'$G(Z_g,\tau)=\sum_{\gamma\,:\,L_\gamma = 2 n Z_g} W_\gamma\; e^{\,i\,\Omega_\gamma \tau}\qquad\quad \Omega_\gamma=\sum_{e\,\in\,\gamma}\,\mathbf{q}_e\cdot\mathbf{v}(z_e)$',
    'eq_shear': r'$\mathbf{q}_e = k\,(\hat{\mathbf{s}}_{e}-\hat{\mathbf{s}}_{e+1})\qquad\Rightarrow\qquad \Omega_\gamma = k\sum_{\mathrm{legs}}\,\hat{\mathbf{s}}\cdot\Delta\mathbf{v}\;\;\propto\;\; v^{\prime}(z)$',
    'eq_gk': r'$p_{\mathrm{GK}}(\theta)\;\propto\;\left(1+g_{\mathrm{GK}}^{2}-2\,g_{\mathrm{GK}}\cos\theta\right)^{-(\alpha+1)}$',
    'eq_ehf': r'$\Gamma_l(\tau)=\exp\left\{-\mu_s\,\Delta z\,\left[\,1-b\left(v_l\,\tau\right)\right]\right\}\qquad b(x)=2\pi\int\! \,p(\theta)\,J_0(k\,x\,\theta)\;\theta\,d\theta$',
    'eq_cte': r'$\left(\hat{\mathbf{s}}\cdot\nabla+\mu_s\right) I(\mathbf{r},\hat{\mathbf{s}},\tau)=\mu_s\int\,\, p(\hat{\mathbf{s}}\cdot\hat{\mathbf{s}}^{\prime})\;e^{\,i k (\hat{\mathbf{s}}-\hat{\mathbf{s}}^{\prime})\cdot\mathbf{v}(z)\,\tau}\;I(\mathbf{r},\hat{\mathbf{s}}^{\prime},\tau)\;d\hat{\mathbf{s}}^{\prime}+S$',
    'eq_moments': r'$g(Z_g,\tau)=1-\frac{1}{2}\langle\Omega^{2}\rangle\,\tau^{2}+\frac{1}{24}\langle\Omega^{4}\rangle\,\tau^{4}-\ldots$',
    'eq_kernel': r'$G_0\,\langle\Omega^{2}\rangle(Z_g)=\mathbf{s}^{T}\,\mathbf{K}(Z_g)\;\mathbf{s}\qquad\quad v^{\prime}(z)=\sum_l\, s_l\,H_l(z)$',
    'eq_curve': r'$g(Z_g,\tau)=\Phi_{Z_g}(y)\qquad y=\frac{1}{2}\langle\Omega^{2}\rangle\,\tau^{2}$',
    'eq_fit': r'$\min_{\mathbf{s}}\;\sum_{Z_g}\,\dfrac{\left[\langle\Omega^{2}\rangle_{\mathrm{data}}-\mathbf{s}^{T}\mathbf{K}\,\mathbf{s}/G_0\right]^{2}}{\sigma^{2}}+\lambda\,\|\,\mathbf{D}_2\,\mathbf{s}\,\|^{2}$',
}


@fig
def equations():
    plt.rcParams['mathtext.fontset'] = 'cm'
    for name, tex in EQS.items():
        fg = plt.figure(figsize=(1, 1)); fg.text(0.5, 0.5, tex, fontsize=28, ha='center', va='center', color=INK); save(fg, name, tight=True)
    plt.rcParams['mathtext.fontset'] = 'stixsans'


# ---------------------------------------------------------------------------------------------- schematics
def arrow(ax, p, q, col=INK, lw=1.6, ms=14, **kw):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle='-|>', mutation_scale=ms, color=col, lw=lw, shrinkA=0, shrinkB=0, **kw))


@fig
def f02_geometry():
    fg, (a, b) = plt.subplots(1, 2, figsize=(12.3, 5.0), gridspec_kw=dict(width_ratios=[1.55, 1], wspace=0.12))
    a.set_xlim(0, 10); a.set_ylim(-0.6, 5.2); a.axis('off'); a.set_aspect('auto')
    a.add_patch(Rectangle((0, 4.55), 10, 0.5, fc='#e9c9b8', ec='none')); a.add_patch(Rectangle((0, -0.5), 10, 0.5, fc='#e9c9b8', ec='none'))     # vessel wall
    a.add_patch(Rectangle((0, 0), 10, 4.55, fc='#fbe9e6', ec='none'))                                                                         # lumen
    a.add_patch(FancyBboxPatch((0.2, 3.75), 6.2, 0.55, boxstyle='round,pad=0,rounding_size=0.27', fc='#c9d2dc', ec=GREY, lw=1))               # catheter
    a.text(1.0, 4.02, 'OCT catheter', va='center', fontsize=13, color=INK)
    a.add_patch(Polygon([(5.55, 3.75), (5.85, 3.75), (5.95, 0), (5.45, 0)], fc=BLUE, ec='none', alpha=0.35))                                   # beam
    arrow(a, (5.7, 3.75), (5.7, 0.05), col=BLUE, lw=2.2); a.text(5.35, 3.3, 'beam, 1.3 µm', color=DBLUE, fontsize=13, ha='right')
    zz = np.linspace(0, 3.75, 9)[1:-1]
    for z in zz:
        v = 4 * (z / 3.75) * (1 - z / 3.75); arrow(a, (7.0, z), (7.0 + 2.6 * v, z), col='#c0392b', lw=1.8, ms=12)
    zf = np.linspace(0, 3.75, 100); a.plot(7.0 + 2.6 * 4 * (zf / 3.75) * (1 - zf / 3.75), zf, color='#c0392b', lw=1.2, ls=(0, (4, 2)))
    a.plot([7.0, 7.0], [0, 3.75], color='#c0392b', lw=1); a.text(8.35, 3.45, r'$v(z)$ = ?', color='#c0392b', fontsize=17)
    a.annotate('', (4.9, 0.02), (4.9, 3.73), arrowprops=dict(arrowstyle='<->', color=INK, lw=1.2)); a.text(4.75, 1.9, 'lumen width\n0.5 - 3 mm', ha='right', va='center', fontsize=13)
    a.text(0.25, 0.35, r'blood:  $\mu_s \approx 35$ /mm,  $g \approx 0.96$', fontsize=13); a.text(0.25, -0.26, r'vessel wall:  $\mu_s$ = 2 - 15 /mm', fontsize=13, va='center')
    arrow(a, (6.35, 3.2), (6.35, 2.2), col=GREY, lw=1.2, ms=10); a.text(6.45, 2.65, r'$z$', color=GREY, fontsize=14)
    # right: what is measured
    t = np.geomspace(2e-6, 2e-2, 200)
    for n, (z, r) in enumerate(((0.2, 260.0), (0.6, 1500.0), (1.2, 5200.0), (1.8, 9000.0))):
        b.plot(1e3 * t, np.exp(-(r * t) ** 1.6), color=RAMP[1 + n], lw=2.2)
    b.set_xscale('log'); b.set_xlim(2e-3, 20); b.set_ylim(0, 1.03); b.set_xlabel(r'lag $\tau$ (ms)'); b.set_ylabel(r'$|g(Z,\tau)|$')
    b.text(0.03, 0.08, 'deeper gate', transform=b.transAxes, color=DBLUE, fontsize=12); arrow(b, (0.9, 0.42), (0.03, 0.42), col=DBLUE, lw=1.2, ms=10)
    b.set_title('measured: decorrelation per depth (sketch)', loc='left', fontsize=13, color=INK)
    save(fg, 'f02_geometry')


@fig
def f03_single():
    fg, (a, b) = plt.subplots(1, 2, figsize=(12.3, 3.5), gridspec_kw=dict(width_ratios=[1, 1.5], wspace=0.15))
    a.set_xlim(-3, 3); a.set_ylim(-2.2, 2.2); a.axis('off')
    y = np.linspace(-2.1, 2.1, 100); wz = 0.45 * np.sqrt(1 + (y / 1.1) ** 2)
    a.fill_betweenx(y, -wz, wz, color=BLUE, alpha=0.25, lw=0); a.plot(-wz, y, color=BLUE, lw=1.2); a.plot(wz, y, color=BLUE, lw=1.2)
    a.add_patch(Circle((-1.5, 0), 0.13, fc='#c0392b', ec='none')); arrow(a, (-1.3, 0), (1.6, 0), col='#c0392b', lw=1.8)
    a.text(1.7, 0.0, r'$v$', color='#c0392b', fontsize=17, va='center'); a.annotate('', (-0.45, -0.55), (0.45, -0.55), arrowprops=dict(arrowstyle='<->', color=INK, lw=1.1))
    a.text(0, -0.95, r'$2\,w(z)$', ha='center', fontsize=14); a.text(0, 1.9, 'beam', ha='center', color=DBLUE, fontsize=13)
    t = np.linspace(0, 40e-3, 400)
    for v, col in ((1.0, RAMP[0]), (2.0, RAMP[2]), (5.0, RAMP[4])):
        g = np.exp(-(v * 1e3 * t * 1e-3 / 30.0 * 1e3) ** 2 * 1e-6 * 1e0) if False else np.exp(-(v * t / 30.0 * 1e3) ** 2)
        b.plot(1e3 * t, g, color=col); tc = 30.0 / (v * 1e3); b.plot([1e3 * tc], [math.exp(-1)], 'o', color=col, ms=6)
        b.text(1e3 * tc + 0.6, math.exp(-1) + 0.05, f'{v:g} mm/s', color=col, fontsize=12)
    b.axhline(math.exp(-1), color=GREY, lw=0.8, ls=(0, (4, 2))); b.text(39.5, math.exp(-1) + 0.02, '1/e', color=GREY, ha='right', fontsize=12)
    b.set_xlim(0, 40); b.set_ylim(0, 1.03); b.set_xlabel(r'lag $\tau$ (ms),  $w$ = 30 µm'); b.set_ylabel(r'$|g|$')
    save(fg, 'f03_single')


@fig
def f04_enhance():
    from ehf_core import rate
    fg, (a, b) = plt.subplots(1, 2, figsize=(12.3, 4.7), gridspec_kw=dict(wspace=0.24))
    med = (('results_mcG12/mcC_GX_blood_zg6000_cap15.npz', r'blood, 35 /mm', INK), ('results_mcG12_d5/mcC_GX_ps10_d5_zg6000_cap15.npz', r'PS 5 µm, 10 /mm', BLUE),
           ('results_mcG12_d5/mcC_GX_ps5_d5_zg6000_cap15.npz', r'PS 5 µm, 5 /mm', ORANGE))
    for fn, lab, col in med:
        Z, g, t = mc(fn, 2000.0); r = rate(g, t); ss = profile('pois', Z) / wbeam(Z); ok = (Z > 60) & (Z < 1960)
        a.plot(Z[ok] / 1000, r[ok] / 1000, color=col, label=lab); b.plot(Z[ok] / 1000, (r / ss)[ok], color=col)
        print(f'  {lab}: rate / (v/w) at 100, 500, 1000, 1500 µm:', np.round(np.interp([100, 500, 1000, 1500], Z, r / ss), 2))
    Z = np.linspace(0, 2000, 400); a.plot(Z / 1000, profile('pois', Z) / wbeam(Z) / 1000, color=GREY, ls=(0, (4, 2)), label=r'single scattering, $v(Z)/w(Z)$')
    a.set_xlabel(r'gate depth $Z_g$ (mm)'); a.set_ylabel(r'decorrelation rate $1/\tau_c$ (1/ms)'); a.set_yscale('log'); a.set_xlim(0, 2); a.legend(fontsize=12, loc='lower center')
    a.set_title('Gated MC, Poiseuille flow, 5 mm/s, 2 mm channel', loc='left', fontsize=13)
    b.axhline(1, color=GREY, lw=0.9, ls=(0, (4, 2))); b.set_yscale('log'); b.set_xlim(0, 2); b.set_xlabel(r'gate depth $Z_g$ (mm)'); b.set_ylabel('rate / single-scattering rate')
    b.set_title('Enhancement by multiple scattering', loc='left', fontsize=13)
    for x in (a, b): x.grid(axis='y', color='#e6e6e6', lw=0.6, which='major')
    save(fg, 'f04_enhance')


@fig
def f05_paths():
    fg, a = plt.subplots(figsize=(6.2, 5.2)); a.set_xlim(-3.6, 4.2); a.set_ylim(5.3, -0.7); a.axis('off')
    a.add_patch(Rectangle((-3.6, 0), 7.8, 5.2, fc='#fbe9e6', ec='none')); a.plot([-3.6, 4.2], [0, 0], color=GREY, lw=1)
    for z in np.linspace(0.4, 4.8, 8):
        v = 1.5 * 4 * (z / 5.2) * (1 - z / 5.2); arrow(a, (-3.4, z), (-3.4 + v, z), col='#c0392b', lw=1.4, ms=9)
    a.text(-3.4, 5.15, r'$v(z)$', color='#c0392b', fontsize=14, va='bottom')
    y = np.linspace(-0.6, 5.2, 50); a.fill_betweenx(y, 0.6 - 0.28, 0.6 + 0.28, color=BLUE, alpha=0.18, lw=0)
    P = np.array([(0.6, -0.6), (0.6, 0.9), (0.95, 1.9), (0.75, 2.9), (1.35, 3.9), (1.15, 2.8), (1.7, 1.7), (1.45, 0.8), (1.62, -0.6)])
    for p, q in zip(P[:-1], P[1:]): arrow(a, p, q, col=DBLUE, lw=1.8, ms=11)
    for p in P[1:-1]: a.add_patch(Circle(p, 0.07, fc=INK, ec='none', zorder=5))
    a.text(1.55, 4.05, 'backscatter', fontsize=12, va='center'); a.text(1.15, 1.95, r'$\mathbf{q}_e$', fontsize=14, color=INK); a.text(2.0, 1.6, r'$z_e$', fontsize=14, color=INK)
    a.text(0.6, -0.68, 'in', ha='center', fontsize=11, color=DBLUE, va='bottom'); a.text(1.75, -0.68, 'out', ha='left', fontsize=11, color=DBLUE, va='bottom')
    a.text(2.3, 3.0, 'path length\n' + r'$L_\gamma = 2\,n\,Z_g$' + '\n(coherence gate)', fontsize=12, color=INK, va='center')
    save(fg, 'f05_paths')


@fig
def f06_phasefn():
    from phasefn import GK, mie_table, _trapz
    from ehf_core import LAM0
    th = np.linspace(0, math.pi, 20001); n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
    C = []
    for al, col, ls in ((0.49, INK, '-'), (1.7, INK, (0, (4, 2)))):
        o = GK.matched(al, 0.96); p = o.pdf(th); p4 = 2 * p / _trapz(p * np.sin(th), th); C.append((th, p4, col, ls, rf'blood, GK $\alpha$ = {al:g}  ($g$ = 0.96)'))
    for d, col in ((5.0, ORANGE), (4.0, BLUE)):
        t = mie_table(d, n_ps, NIDX, LAM0, cv=0.02); p4 = 2 * t.p / _trapz(t.p * np.sin(t.theta), t.theta); C.append((t.theta, p4, col, '-', rf'PS {d:g} µm, Mie  ($g$ = {t.g:.2f})'))
    fg, (a, b) = plt.subplots(1, 2, figsize=(12.3, 4.6), gridspec_kw=dict(width_ratios=[1.5, 1], wspace=0.2))
    for t_, p4, col, ls, lab in C:
        a.semilogy(np.degrees(t_), p4, color=col, ls=ls, lw=1.8, label=lab); s = t_ >= math.radians(150); b.semilogy(np.degrees(t_[s]), p4[s], color=col, ls=ls, lw=1.8)
        print(f'  {lab}: 4 pi p(180) = {p4[-1]:.4f}')
    a.axhline(1, color=GREY, lw=0.8, ls=':'); a.text(178, 1.25, 'isotropic', color=GREY, ha='right', fontsize=11)
    a.set_xlim(0, 180); a.set_xticks(range(0, 181, 30)); a.set_xlabel(r'scattering angle $\theta$ (deg)'); a.set_ylabel(r'$4\pi\,p(\theta)$'); a.legend(fontsize=12, loc='upper right')
    b.set_xlim(150, 180); b.set_xlabel(r'$\theta$ (deg)'); b.set_title('backscatter: the OCT signal', loc='left', fontsize=13)
    for x in (a, b): x.grid(color='#e6e6e6', lw=0.6)
    save(fg, 'f06_phasefn')


@fig
def f07_models():
    cols = ['single\nscattering', 'EHF', 'correlation\ntransfer (CTE)', 'gated\nMonte Carlo']
    rows = ['beam, focus, coherence gate', 'multiple forward scattering', 'large angles, all orders', 'flow profile $v(z)$, any shape', 'no noise: usable in a fit']
    M = [[1, 1, 1, 1], [0, 1, 1, 1], [0, 0, 1, 1], [1, 1, 1, 1], [1, 1, 1, 0]]
    cost = ['closed form', 'seconds', 'core-hours once,\nthen ms per profile', 'GPU-hours\nper profile']
    fg, a = plt.subplots(figsize=(12.3, 5.0)); a.set_xlim(0, 12.3); a.set_ylim(0, 5.0); a.axis('off')
    x0, dx, y0, dy = 4.6, 1.95, 3.55, 0.62
    for j, c in enumerate(cols):
        a.add_patch(FancyBboxPatch((x0 + j * dx - 0.85, 4.05), 1.7, 0.85, boxstyle='round,pad=0,rounding_size=0.12', fc=[PALE, '#dfeafa', '#bcd6f7', '#e3e3e3'][j], ec='none'))
        a.text(x0 + j * dx, 4.475, c, ha='center', va='center', fontsize=13, fontweight='bold')
        a.text(x0 + j * dx, 0.28, cost[j], ha='center', va='center', fontsize=11.5, color=GREY)
    for i, r in enumerate(rows):
        y = y0 - i * dy; a.text(0.1, y, r, va='center', fontsize=13.5); a.plot([0.1, 12.2], [y - dy / 2, y - dy / 2], color=LIGHT, lw=0.6)
        for j in range(4):
            a.add_patch(Circle((x0 + j * dx, y), 0.15, fc=BLUE if M[i][j] else 'white', ec=BLUE if M[i][j] else '#a9b2bd', lw=1.5))
    a.text(0.1, 0.28, 'cost of a forward model', va='center', fontsize=13.5)
    a.text(x0 + 3 * dx, y0 - 4 * dy - 0.02, '', ha='center')
    save(fg, 'f07_models')


@fig
def f08_mc():
    Z, g, t = mc('results_mcG12/mcC_GX_blood_zg6000_cap15.npz', 6000.0)
    fg, (a, b) = plt.subplots(1, 2, figsize=(7.4, 4.6), gridspec_kw=dict(wspace=0.32))
    zs = [100, 300, 600, 1000, 1500, 1900]
    for n, z in enumerate(zs):
        i = int(np.argmin(abs(Z - z))); a.plot(1e3 * t[1:], g[i, 1:], color=RAMP[n], lw=2)
    a.set_xscale('log'); a.set_xlim(2e-3, 20); a.set_ylim(0, 1.03); a.set_xlabel(r'lag $\tau$ (ms)'); a.set_ylabel(r'$|g(Z_g,\tau)|$')
    a.text(0.04, 0.05, '0.1 ... 1.9 mm\n(dark = deep)', transform=a.transAxes, fontsize=11, color=DBLUE)
    o = np.load('results_mcG12/mcC_GX_blood_zg6000_cap15.npz'); b.semilogy(o['Z'] / 1000, np.real(o['G'][:, 0]) / np.real(o['G'][:, 0]).max(), color=INK, lw=1.6)
    b.set_xlim(0, 6); b.set_xlabel(r'$Z_g$ (mm)'); b.set_ylabel(r'signal $G(Z_g,0)$ (norm.)'); b.axvline(2, color=GREY, lw=0.8, ls=':'); b.text(2.08, 0.5, 'wall', color=GREY, fontsize=11)
    for x in (a, b): x.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'f08_mc')


def tau_e(t, g, lev=math.exp(-1)):
    from curve_shape_mc import tau_at
    return tau_at(np.r_[0.0, t], np.r_[1.0, g], np.array([lev]))[0]


@fig
def f09_ehf():
    """Numbers of results_cte/compare_shallow.md (compare_cte_shallow.py --stage report): 50 µm gate bins, blood, 2 mm channel, 5 mm/s."""
    Z = [100, 150, 200, 250, 300, 350, 400, 500, 600, 700, 800]
    Q = {'pois': ([1.282, 1.303, 1.352, 1.418, 1.498, 1.586, 1.682, 1.889, 2.079, 2.250, 2.365], [0.972, 1.002, 1.004, 1.005, 1.004, 1.003, 1.001, 1.001, 0.997, 1.001, 0.996]),
         'skewexp': ([1.239, 1.231, 1.236, 1.238, 1.236, 1.221, 1.191, 1.096, 0.972, 0.869, 0.836], [0.972, 1.002, 1.005, 1.005, 1.005, 1.006, 1.006, 1.007, 1.005, 1.013, 1.010])}
    R = {'pois': [1.012, 1.033, 1.041, 1.046, 1.060, 1.082, 1.101, 1.173, 1.251, 1.311, 1.359], 'skewexp': [1.009, 1.027, 1.029, 1.023, 1.019, 1.011, 1.002, 0.966, 0.914, 0.881, 0.912]}
    fg, (a, b) = plt.subplots(1, 2, figsize=(12.3, 3.9), gridspec_kw=dict(wspace=0.22))
    for pr, col in (('pois', BLUE), ('skewexp', ORANGE)):
        a.plot(Z, Q[pr][0], color=col, ls=(0, (4, 2)), marker='s', ms=5, mfc='white', lw=1.6); a.plot(Z, Q[pr][1], color=col, marker='o', ms=5, lw=2, label=NAME[pr])
        b.plot(Z, R[pr], color=col, ls=(0, (4, 2)), marker='s', ms=5, mfc='white', lw=1.6, label=NAME[pr])
    a.plot([], [], color=GREY, ls=(0, (4, 2)), marker='s', ms=5, mfc='white', lw=1.6, label='dashed: EHF'); a.plot([], [], color=GREY, marker='o', ms=5, label='solid: CTE')
    for x in (a, b): x.axhline(1, color=GREY, lw=0.7); x.set_xlabel(r'gate depth $Z_g$ (µm)'); x.grid(axis='y', color='#e6e6e6', lw=0.6)
    a.set_ylabel(r'$\langle\Omega^2\rangle$: model / gated MC'); a.legend(fontsize=11.5, ncol=2, loc='upper left'); a.set_title('Small-lag curvature of $g$', loc='left', fontsize=13)
    b.set_ylabel('1/e rate: EHF / gated MC'); b.set_ylim(0.8, 1.45); b.legend(fontsize=11.5, loc='upper left'); b.set_title('Rate at 1/e', loc='left', fontsize=13)
    save(fg, 'f09_ehf')


@fig
def f10_cte():
    fg, a = plt.subplots(figsize=(12.3, 2.5)); a.set_xlim(0, 12.3); a.set_ylim(0, 2.5); a.axis('off')
    B = [('lag $\\tau$', 'moments $\\langle\\Omega^2\\rangle$, $\\langle\\Omega^4\\rangle$\nor Krylov space in $\\tau$'), ('path length $L$', 'Laplace variable,\nBromwich inversion'),
         ('lateral position', 'transverse\nwavenumber $k$'), ('direction $\\hat{\\mathbf{s}}$', 'discrete ordinates,\n$N$ = 32 - 48'), ('depth $z$', 'exact eigenmodes\nper layer')]
    w = 2.2; gap = (12.3 - 5 * w) / 4
    for j, (h, s) in enumerate(B):
        x = j * (w + gap); a.add_patch(FancyBboxPatch((x, 0.15), w, 2.2, boxstyle='round,pad=0,rounding_size=0.12', fc=PALE, ec='none'))
        a.text(x + w / 2, 1.9, h, ha='center', va='center', fontsize=13.5, fontweight='bold'); arrow(a, (x + w / 2, 1.62), (x + w / 2, 1.25), col=BLUE, lw=1.6, ms=11)
        a.text(x + w / 2, 0.72, s, ha='center', va='center', fontsize=12)
    save(fg, 'f10_cte')


@fig
def f11_kernel():
    fg, a = plt.subplots(figsize=(6.6, 4.5))
    for pr, col in (('pois', INK), ('skew0.8', BLUE), ('skewexp', ORANGE), ('blunt3', GREY)):
        d = np.load(f'results_cte/wide/forward_{pr}.npz'); Z = d['Z'] / 1000
        a.plot(Z, np.sqrt(d['q_model']) / 1000, color=col, lw=2, label=NAME[pr]); a.plot(Z, np.sqrt(d['q_mc']) / 1000, 'o', ms=4.5, mfc='white', mec=col, mew=1.1)
    a.plot([], [], 'o', ms=4.5, mfc='white', mec=GREY, mew=1.1, label='gated MC'); a.axvline(2.0, color=GREY, lw=0.8, ls=':'); a.text(2.03, 1.0, 'wall', color=GREY, fontsize=11.5)
    a.set_xlim(0, 3.4); a.set_ylim(0, None); a.set_xlabel(r'gate depth $Z_g$ (mm)'); a.set_ylabel(r'$\langle\Omega^2\rangle^{1/2}$ (rad/ms)'); a.legend(fontsize=11.5, loc='lower right')
    a.set_title('Blood, one kernel, four profiles', loc='left', fontsize=13); a.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'f11_kernel')


@fig
def f12_profiles():
    fg, a = plt.subplots(figsize=(5.6, 4.6)); z = np.linspace(0, 2000, 801)
    for pr, col, ls in (('pois', INK, '-'), ('skew0.8', BLUE, '-'), ('skewexp', ORANGE, '-'), ('blunt3', GREY, (0, (4, 2))), ('D1000v10', DBLUE, (0, (1, 1.5)))):
        zz = np.linspace(0, 1000, 401) if pr == 'D1000v10' else z; a.plot(zz / 1000, profile(pr, zz) / 1000, color=col, ls=ls, label=NAME[pr])
    a.set_xlabel(r'depth $z$ (mm)'); a.set_ylabel(r'$v$ (mm/s)'); a.set_xlim(0, 2); a.set_ylim(0, 10.5); a.legend(fontsize=11.5, loc='upper right')
    save(fg, 'f12_profiles')


@fig
def f12_matrix():
    cols = ['gated MC', 'CTE\nmoments', 'CTE\nwhole curve', 'profile\nretrieval']
    rows = [('blood, GK $\\alpha$ = 0.49, 35 /mm', '5 profiles, 2 backdrops', [2, 2, 2, 2]), ('PS 5 µm, 10 /mm', 'Poiseuille', [2, 2, 0, 0]), ('PS 5 µm, 5 /mm', 'Poiseuille', [2, 2, 0, 0]),
            ('blood, GK $\\alpha$ = 1.7', 'model only', [0, 2, 0, 0]), ('PS 4 µm, 1 - 10 /mm', 'early runs (EHF fits)', [2, 0, 0, 1])]
    fg, a = plt.subplots(figsize=(7.4, 4.6)); a.set_xlim(0, 7.4); a.set_ylim(0, 4.6); a.axis('off'); x0, dx, y0, dy = 3.6, 1.15, 3.45, 0.72
    for j, c in enumerate(cols): a.text(x0 + j * dx, 4.2, c, ha='center', va='center', fontsize=11.5, fontweight='bold')
    for i, (r, sub, m) in enumerate(rows):
        y = y0 - i * dy; a.text(0.0, y + 0.12, r, va='center', fontsize=12.5); a.text(0.0, y - 0.17, sub, va='center', fontsize=10.5, color=GREY); a.plot([0, 7.4], [y - dy / 2, y - dy / 2], color=LIGHT, lw=0.6)
        for j in range(4):
            a.add_patch(Circle((x0 + j * dx, y), 0.14, fc={2: BLUE, 1: LBLUE, 0: 'white'}[m[j]], ec=BLUE if m[j] else '#a9b2bd', lw=1.4))
    save(fg, 'f12_matrix')


@fig
def f13_observables():
    c = np.load('results_cte/curve/curve_shallow_N32.npz'); t = c['taus']; i = int(np.argmin(abs(c['Z'] - 400))); gm = c['skewexp_matched/g_mc'][i]; gc = c['skewexp_matched/g'][i]; q = float(c['skewexp_matched/q'][i])
    fg, a = plt.subplots(figsize=(6.6, 4.6)); tf = np.geomspace(t[0], t[-1], 300)
    a.plot(1e3 * tf, np.exp(-0.5 * q * tf ** 2), color=GREY, lw=1.4, ls=(0, (4, 2)), label=r'Gaussian closure, $\exp(-\langle\Omega^2\rangle\tau^2/2)$')
    a.plot(1e3 * t, gc, color=BLUE, lw=2.2, label='CTE, whole curve'); a.plot(1e3 * t, gm, 'o', ms=6.5, mfc='white', mec=INK, mew=1.3, label='gated MC')
    te = tau_e(t, gm); a.axhline(math.exp(-1), color=GREY, lw=0.7, ls=':'); a.plot([1e3 * te], [math.exp(-1)], 'o', ms=9, color=ORANGE, zorder=5)
    a.annotate(r'$\tau_c$ at 1/e', (1e3 * te, math.exp(-1)), xytext=(18, 14), textcoords='offset points', color=ORANGE, fontsize=13)
    a.annotate(r'small lags: $\langle\Omega^2\rangle$', (1e3 * t[2], gm[2]), xytext=(-2, -46), textcoords='offset points', color=INK, fontsize=13, arrowprops=dict(arrowstyle='->', color=INK, lw=1))
    a.set_xscale('log'); a.set_ylim(0, 1.03); a.set_xlabel(r'lag $\tau$ (ms)'); a.set_ylabel(r'$g$'); a.legend(fontsize=11.5, loc='lower left')
    a.set_title(f'Blood, skewexp, gate {c["Z"][i] / 1000:g} mm', loc='left', fontsize=13)
    save(fg, 'f13_observables')


@fig
def f14_forward():
    CASES = ['pois', 'skew0.8', 'skewexp', 'blunt3', 'pois_static', 'skewexp_static', 'blunt3_static', 'D1000v10']
    fg, a = plt.subplots(figsize=(12.3, 4.4)); a.axhspan(-1, 1, color=PALE, lw=0); a.axhline(0, color=GREY, lw=0.7); allv = []
    for c in CASES:
        d = np.load(f'results_cte/wide/forward_{c}.npz'); e = 100 * (d['q_model'] / d['q_mc'] - 1); allv.append(np.abs(e).mean())
        hl = {'D1000v10': (ORANGE, '1 mm channel, 10 mm/s'), 'skewexp_static': (BLUE, 'skewexp, blood at rest below')}.get(c)
        a.plot(d['Z'] / 1000, e, color=hl[0] if hl else '#a9b2bd', lw=2.2 if hl else 1.2, zorder=3 if hl else 2, label=hl[1] if hl else None)
    print('  forward mean abs % per case', np.round(allv, 2))
    a.plot([], [], color='#a9b2bd', lw=1.2, label='six other cases'); a.axvline(2.0, color=GREY, lw=0.8, ls=':'); a.text(2.02, 2.1, 'far wall (2 mm channels)', color=GREY, fontsize=11.5)
    a.set_xlim(0, 3.4); a.set_ylim(-2.6, 2.6); a.set_xlabel(r'gate depth $Z_g$ (mm)'); a.set_ylabel(r'$\langle\Omega^2\rangle$: CTE / MC $-$ 1 (%)'); a.legend(ncol=3, loc='lower left', fontsize=12)
    save(fg, 'f14_forward')


@fig
def f15_curves():
    from curve_shape_mc import tau_at
    D = [np.load(f'results_cte/curve/curve_{s}_N32.npz') for s in ('shallow', 'deep')]
    fg, (a, b) = plt.subplots(1, 2, figsize=(12.3, 4.5), gridspec_kw=dict(width_ratios=[1.2, 1], wspace=0.22)); key = 'skewexp_matched'
    sel = [(d, int(np.argmin(abs(d['Z'] - z)))) for z in (150, 250, 400, 600, 900, 2300) for d in D if abs(d['Z'] - z).min() < 1e-6]
    for n, (d, i) in enumerate(sel):
        t = d['taus']; g = d[key + '/g'][i]; gm = d[key + '/g_mc'][i]; col = RAMP[n]
        a.plot(1e3 * t, g, color=col, lw=2.2, zorder=2); a.plot(1e3 * t, gm, 'o', ms=5.5, mfc='white', mec=col, mew=1.3, zorder=3)
        lev = 0.93 - 0.80 * n / (len(sel) - 1); tl = tau_at(np.r_[0.0, t], np.r_[1.0, g], np.array([lev]))[0]
        if not np.isfinite(tl): tl, lev = t[-1], g[-1]
        a.annotate(f'{d["Z"][i] / 1000:g} mm', (1e3 * tl, lev), xytext=(6, 2), textcoords='offset points', fontsize=11, bbox=dict(fc='white', ec='none', pad=0.5, alpha=0.85), zorder=5)
    a.plot([], [], color=RAMP[3], lw=2.2, label='CTE at finite lag'); a.plot([], [], 'o', ms=5.5, mfc='white', mec=RAMP[3], mew=1.3, label='gated MC')
    a.set_xscale('log'); a.set_xlim(8e-3, 1.1); a.set_ylim(0, 1.03); a.set_xlabel(r'lag $\tau$ (ms), $v_{max}$ = 5 mm/s'); a.set_ylabel(r'$g$'); a.legend(loc='lower left', fontsize=12)
    a.set_title('Blood, skewexp profile; labels: gate depth', loc='left', fontsize=13); a.grid(axis='y', color='#e6e6e6', lw=0.6)
    LV = np.array([0.9, 0.5, 0.1]); LS = ['-', (0, (5, 2)), (0, (1, 1.5))]
    for pr, col in (('pois', BLUE), ('skewexp', ORANGE)):
        k = f'{pr}_matched'; zz = []; ec = []
        for d in D:
            t = d['taus']
            for i, z in enumerate(d['Z']):
                zz.append(z); ec.append(100 * (tau_at(np.r_[0.0, t], np.r_[1.0, d[k + '/g'][i]], LV) / tau_at(np.r_[0.0, t], np.r_[1.0, d[k + '/g_mc'][i]], LV) - 1))
        zz = np.array(zz) / 1000; ec = np.array(ec)
        for j in range(3):
            ok = np.isfinite(ec[:, j]); b.plot(zz[ok], ec[ok, j], color=col, lw=1.8, ls=LS[j])
        b.plot([], [], color=col, lw=1.8, label=NAME[pr])
    for j in range(3): b.plot([], [], color=GREY, lw=1.8, ls=LS[j], label=f'$g$ = {LV[j]:g}')
    b.axhline(0, color=GREY, lw=0.7); b.set_ylim(-3.5, 2.5); b.set_xlabel(r'gate depth $Z_g$ (mm)'); b.set_ylabel(r'lag at level $g$: CTE / MC $-$ 1 (%)'); b.legend(fontsize=11.5, ncol=2)
    b.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'f15_curves')


@fig
def f16_inversion():
    fg, ax = plt.subplots(1, 4, figsize=(12.3, 3.7), sharey=True, gridspec_kw=dict(wspace=0.08))
    for a, pr in zip(ax, ('pois', 'skew0.8', 'skewexp', 'blunt3')):
        f = np.load(f'results_cte/invert/fit_{pr}_matched_mc_cte_spl200_n48.npz'); z = f['z'] / 1000
        a.plot(z, f['v_true'] / 1000, color=INK, lw=5, alpha=0.22, label='true'); a.plot(z, f['v_est'] / 1000, color=BLUE, lw=1.8, label='retrieved')
        a.set_title(NAME[pr], loc='left', fontsize=13); a.set_xlim(0, 2); a.set_xticks([0, 0.5, 1, 1.5]); a.set_ylim(0, 5.6); a.set_xlabel(r'depth $z$ (mm)')
        b = f['bands'][:, 0]; a.text(0.5, 0.04, ' / '.join(f'{x:+.1f}' for x in b) + ' %', transform=a.transAxes, ha='center', fontsize=10.5, color=GREY)
        print('  bands', pr, np.round(f['bands'][:, 0], 2), 'chi2/n', float(f['chi2']) / int(f['n']))
    ax[0].set_ylabel(r'$v$ (mm/s)'); ax[0].legend(fontsize=11.5, loc='upper right')
    save(fg, 'f16_inversion')


@fig
def f17_width():
    fg, (a, b) = plt.subplots(1, 2, figsize=(12.3, 4.4), gridspec_kw=dict(width_ratios=[1, 1.15], wspace=0.22))
    f0 = np.load('results_cte/curve/wide/fit_w1it0.npz'); f1 = np.load('results_cte/curve/wide/fit_w1it1.npz'); z = f0['z'] / 1000
    a.plot(z, f0['v_true'] / 1000, color=INK, lw=5, alpha=0.22, label='true'); a.plot(z, f0['v_est'] / 1000, color=ORANGE, lw=1.6, ls=(0, (4, 2)), label='shapes of the 2 mm Poiseuille case')
    a.plot(z, f1['v_est'] / 1000, color=BLUE, lw=1.9, label='after one outer round'); a.set_xlim(0, 1.0); a.set_ylim(0, 11.5); a.set_xlabel(r'depth $z$ (mm)'); a.set_ylabel(r'$v$ (mm/s)')
    a.legend(fontsize=11.5, loc='lower center'); a.set_title('1 mm channel, 10 mm/s: retrieved profile', loc='left', fontsize=13)
    print('  w1 bands it0', np.round(f0['bands'][:, 0], 2), 'it1', np.round(f1['bands'][:, 0], 2))
    t = f1['taus']; sel = [int(np.argmin(abs(f1['Z'] - zg))) for zg in (150, 300, 500, 700, 900)]
    for n, i in enumerate(sel):
        m = f1['mask'][i]; b.plot(1e3 * t[m], f1['g_fit'][i][m], color=RAMP[n + 1], lw=2); b.plot(1e3 * t[m], f1['g'][i][m], 'o', ms=5, mfc='white', mec=RAMP[n + 1], mew=1.2)
    b.plot([], [], color=RAMP[3], lw=2, label='fitted model'); b.plot([], [], 'o', ms=5, mfc='white', mec=RAMP[3], mew=1.2, label='gated MC (data)')
    b.set_xscale('log'); b.set_ylim(0, 1.03); b.set_xlabel(r'lag $\tau$ (ms)'); b.set_ylabel(r'$g$'); b.legend(fontsize=11.5, loc='lower left')
    b.set_title('Whole curves, gates 0.15 - 0.9 mm (dark = deep)', loc='left', fontsize=13); b.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'f17_width')


@fig
def f18_ps():
    P = np.load('results_cte/pf/pf_ps.npz'); fg, a = plt.subplots(figsize=(7.6, 4.5))
    for mu, col in ((10, BLUE), (5, ORANGE)):
        Z, e, se = P[f'mu{mu}/Z'], P[f'mu{mu}/err'], P[f'mu{mu}/se']; a.fill_between(Z / 1000, -2 * se, 2 * se, color=col, alpha=0.14, lw=0); a.plot(Z / 1000, e, color=col, lw=2.2, label=f'{mu} /mm')
        print(f'  PS mu {mu}: mean abs {np.abs(e).mean():.2f} %, range {e.min():+.2f} {e.max():+.2f}')
    a.axhline(0, color=GREY, lw=0.7); a.set_ylim(-3, 3); a.set_xlim(0.1, 1.95); a.set_xlabel(r'gate depth $Z_g$ (mm)'); a.set_ylabel(r'$\langle\Omega^2\rangle$: CTE / MC $-$ 1 (%)')
    a.legend(fontsize=12, loc='lower right', title=r'$\mu_s$  (band: 2 s.e. of the MC)', title_fontsize=11.5); a.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'f18_ps')


@fig
def f19_alpha():
    A = np.load('results_cte/pf/pf_alpha_fine.npz'); fg, (a, b) = plt.subplots(1, 2, figsize=(12.3, 4.3), gridspec_kw=dict(wspace=0.22)); Z = A['Z'] / 1000
    a.plot(Z, A['rq_pois'], color=BLUE, lw=2.2, label='Poiseuille'); a.plot(Z, A['rq_skewexp'], color=ORANGE, lw=2.2, label='skewexp')
    a.axhline(0.744, color=GREY, lw=1, ls=(0, (4, 2))); a.text(2.28, 0.80, 'diffusive limit, 0.74', color=GREY, ha='right', fontsize=11.5); a.axhline(1, color=GREY, lw=0.7)
    a.axvline(2.0, color=GREY, lw=0.8, ls=':'); a.set_ylim(0.6, 3.0); a.set_xlim(0.1, 2.3); a.set_xlabel(r'gate depth $Z_g$ (mm)')
    a.set_ylabel(r'$\langle\Omega^2\rangle$:  $\alpha$ = 1.7 / $\alpha$ = 0.49'); a.legend(fontsize=12, loc='upper center')
    b.semilogy(Z, A['rG0'], color=INK, lw=2.2); b.axhline(0.128, color=GREY, lw=1, ls=(0, (4, 2))); b.text(2.28, 0.137, r'ratio of $p(180^\circ)$, 0.13', color=GREY, ha='right', fontsize=11.5)
    b.axvline(2.0, color=GREY, lw=0.8, ls=':'); b.set_ylim(0.07, 1.2); b.set_xlim(0.1, 2.3); b.set_xlabel(r'gate depth $Z_g$ (mm)'); b.set_ylabel(r'signal $G(Z_g,0)$:  $\alpha$ = 1.7 / $\alpha$ = 0.49')
    for x in (a, b): x.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'f19_alpha')


if __name__ == '__main__':
    for n in (sys.argv[1:] or list(FIGS)):
        print(n); FIGS[n]()
