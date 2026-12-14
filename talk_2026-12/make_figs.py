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
plt.rcParams.update({'font.family': 'Arial', 'font.size': 13, 'mathtext.fontset': 'cm', 'axes.edgecolor': GREY, 'axes.labelcolor': INK, 'text.color': INK,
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
    'eq_gk': r'$p_{\mathrm{GK}}(\theta)\;\propto\;\left(1+\eta^{2}-2\,\eta\cos\theta\right)^{-(\alpha+1)}\qquad\quad \eta\;\;\mathrm{from}\;\;\langle\cos\theta\rangle=0.96$',
    'eq_ehf1': r'$G(Z,\tau)\;\propto\int d^{2}\xi\;\;W(\vec{\xi}\,)\;W(2\,\vec{x}_d-\vec{\xi}\,)$',
    'eq_ehf2': r'$W(\vec{\xi}\,)=B(\vec{\xi}\,)\;\prod_{l\,:\,z_l<Z}\Gamma_l(\rho_l)\qquad\quad \Gamma_l(\rho)=e^{-\mu_s\,\Delta z\,\left[\,1-b(\rho)\right]}$',
    'eq_ehf3': r'$\vec{\rho}_l=\vec{\xi}\left(1-\dfrac{z_l}{Z}\right)+\vec{x}_d\,\dfrac{z_l}{Z}+v_l\,\tau\;\hat{\mathbf{x}}\qquad\quad \vec{x}_d=-\,v(Z)\,\tau\;\hat{\mathbf{x}}$',
    'eq_ehf4': r'$b(\rho)=2\pi\int\! \,p(\theta)\,J_0(k\,\rho\,\theta)\;\theta\,d\theta$',
    'eq_md1': r'$\dfrac{\partial U}{\partial L}=D\,\nabla^{2}U-\mu_{\mathrm{dec}}(z,\tau)\;U\qquad\quad D=\dfrac{1}{3\,\mu_s\,(1-\langle\cos\theta\rangle)}$',
    'eq_md2': r'$\mu_{\mathrm{dec}}(z,\tau)=\dfrac{k^{2}\,\tau^{2}\,\ell_2}{15}\;v^{\prime}(z)^{2}\qquad\quad \ell_2=\dfrac{1}{\mu_s\,(1-\langle P_2(\cos\theta)\rangle)}$',
    'eq_field': r'$C(\mathbf{r},\vec{\rho},\Delta k;\tau)=\langle\,E_{k+\Delta k/2}(\mathbf{r}+\frac{1}{2}\vec{\rho},\,t)\;E^{*}_{k-\Delta k/2}(\mathbf{r}-\frac{1}{2}\vec{\rho},\,t+\tau)\,\rangle$',
    'eq_wigner': r'$I(\mathbf{r},\hat{\mathbf{s}},L,\tau)\;\propto\;\int d\Delta k\;\,e^{\,i\,\Delta k\,L}\int d^{2}\rho\;\,e^{-i k\,\hat{\mathbf{s}}\cdot\vec{\rho}}\;\,C(\mathbf{r},\vec{\rho},\Delta k;\tau)$',
    'eq_event': r'$E_{\mathrm{sc}}\;\propto\;e^{\,i k (\hat{\mathbf{s}}_{i}-\hat{\mathbf{s}})\cdot\mathbf{r}_j(t)}\qquad\Rightarrow\qquad E(t)\,E^{*}(t+\tau)\;\propto\;e^{\,i k (\hat{\mathbf{s}}-\hat{\mathbf{s}}_{i})\cdot\mathbf{v}\,\tau}$',
    'eq_cte': r'$\left(\hat{\mathbf{s}}\cdot\nabla+\partial_L+\mu_s\right) I(\mathbf{r},\hat{\mathbf{s}},L,\tau)=\mu_s\int\,\, p(\hat{\mathbf{s}}\cdot\hat{\mathbf{s}}_{i})\;e^{\,i k (\hat{\mathbf{s}}-\hat{\mathbf{s}}_{i})\cdot\mathbf{v}(z)\,\tau}\;I(\mathbf{r},\hat{\mathbf{s}}_{i},L,\tau)\;d\hat{\mathbf{s}}_{i}+S$',
    'eq_detect': r'$G(Z_g,\tau)=\int d^{2}r\;d\hat{\mathbf{s}}\;\;M(\mathbf{r},\hat{\mathbf{s}})\;I(\mathbf{r},\hat{\mathbf{s}},\,L=2nZ_g,\,\tau)$',
    'eq_subst': r'$I=e^{\,i k \tau\,\hat{\mathbf{s}}\cdot\mathbf{v}(z)}\,\phi\quad\Rightarrow\quad \left(\hat{\mathbf{s}}\cdot\nabla+\partial_L+\mu_s+i\,k\,\tau\,s_x s_z\,v^{\prime}(z)\right)\phi=\mu_s\int\,\, p(\hat{\mathbf{s}}\cdot\hat{\mathbf{s}}_{i})\;\phi(\hat{\mathbf{s}}_{i})\;d\hat{\mathbf{s}}_{i}+S$',
    'eq_trans': r'$\left(s_z\,\partial_z+\mu_s+u+i\,\vec{\kappa}\cdot\hat{\mathbf{s}}_{\perp}-i\,\tau\,\omega\right)F=\mu_s\int\,\, p\,F(\hat{\mathbf{s}}_{i})\,d\hat{\mathbf{s}}_{i}+S\qquad\quad \omega(z,\hat{\mathbf{s}})=-\,k\,s_x s_z\,v^{\prime}(z)$',
    'eq_laplace': r'$F(z,\hat{\mathbf{s}};u,\vec{\kappa})=\int_0^{\infty}dL\;e^{-uL}\int d^{2}r_{\perp}\;e^{-i\,\vec{\kappa}\cdot\vec{r}_{\perp}}\;\phi(\mathbf{r},\hat{\mathbf{s}},L,\tau)$',
    'eq_brom': r'$\mathrm{gate:}\quad \phi(L)=\dfrac{1}{2\pi i}\int_{\sigma-i\infty}^{\sigma+i\infty}F(u)\;e^{\,uL}\,du\quad\mathrm{at}\quad L=2nZ_g$',
    'eq_omega': r'$\Omega_\gamma=\int_\gamma \omega\;dl=-\,k\int_\gamma s_x\,s_z\,v^{\prime}(z)\;dl$',
    'eq_moments': r'$g(Z_g,\tau)=\langle e^{\,i\Omega\tau}\rangle=1-\frac{1}{2}\langle\Omega^{2}\rangle\,\tau^{2}+\frac{1}{24}\langle\Omega^{4}\rangle\,\tau^{4}-\ldots$',
    'eq_kry1': r'$\left(L_0-i\,\tau\,\omega\right)F=S\qquad\quad A=L_0^{-1}\,\omega\qquad\quad F_0=L_0^{-1}\,S$',
    'eq_kry2': r'$F(\tau)=\left(1-i\,\tau A\right)^{-1}F_0=\sum_{n}\,(i\tau)^{n}\,A^{n}F_0\qquad\quad \mathrm{detected\;part\;of}\;\;A^{n}F_0=G_0\,\langle\Omega^{n}\rangle\,/\,n!$',
    'eq_kry3': r'$F(\tau)\approx V_m\,y(\tau)\qquad \mathrm{span}\,V_m=\{F_0,\;AF_0,\;\ldots,\;A^{m-1}F_0\}\qquad y(\tau)=\mathrm{arg\,min}_{y}\;\|\,\beta\,e_1-(1-i\,\tau H_m)\,y\,\|$',
    'eq_quad1': r'$\Omega_\gamma=-\,k\int_\gamma s_x\,s_z\,v^{\prime}(z)\;dl\qquad \mathrm{linear\;in}\;\;v^{\prime}$',
    'eq_quad2': r'$G_0\,\langle\Omega^{2}\rangle(Z_g)=\iint v^{\prime}(z_1)\;K(Z_g;z_1,z_2)\;v^{\prime}(z_2)\;dz_1\,dz_2$',
    'eq_quad3': r'$v^{\prime}(z)=\sum_l\, c_l\,B_l(z)\quad\Rightarrow\quad G_0\,\langle\Omega^{2}\rangle(Z_g)=\mathbf{c}^{T}\,\mathbf{K}(Z_g)\;\mathbf{c}\qquad K_{lm}=\iint B_l\,K\,B_m$',
    'eq_curve': r'$g(Z_g,\tau)=\Phi_{Z_g}(y)\qquad y=\frac{1}{2}\langle\Omega^{2}\rangle\,\tau^{2}$',
    'eq_fit': r'$\min_{\mathbf{c}}\;\sum_{Z_g}\,\dfrac{\left[\langle\Omega^{2}\rangle_{\mathrm{data}}-\mathbf{c}^{T}\mathbf{K}\,\mathbf{c}/G_0\right]^{2}}{\sigma^{2}}+\lambda\,\|\,\mathbf{D}_2\,\mathbf{c}\,\|^{2}$',
}


@fig
def equations():
    for name, tex in EQS.items():
        fg = plt.figure(figsize=(1, 1)); fg.text(0.5, 0.5, tex, fontsize=28, ha='center', va='center', color=INK); save(fg, name, tight=True)


# ---------------------------------------------------------------------------------------------- schematics
def arrow(ax, p, q, col=INK, lw=1.6, ms=14, **kw):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle='-|>', mutation_scale=ms, color=col, lw=lw, shrinkA=0, shrinkB=0, **kw))


@fig
def geometry():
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
    a.text(0.25, 0.35, r'blood:  $\mu_s \approx 35$ /mm,  $\langle\cos\theta\rangle \approx 0.96$', fontsize=13); a.text(0.25, -0.26, 'vessel wall:  OCT attenuation coefficient 2 - 15 /mm (from prior imaging)', fontsize=13, va='center')
    arrow(a, (6.35, 3.2), (6.35, 2.2), col=GREY, lw=1.2, ms=10); a.text(6.45, 2.65, r'$z$', color=GREY, fontsize=14)
    # right: what is measured
    t = np.geomspace(2e-6, 2e-2, 200)
    for n, (z, r) in enumerate(((0.2, 260.0), (0.6, 1500.0), (1.2, 5200.0), (1.8, 9000.0))):
        b.plot(1e3 * t, np.exp(-(r * t) ** 1.6), color=RAMP[1 + n], lw=2.2)
    b.set_xscale('log'); b.set_xlim(2e-3, 20); b.set_ylim(0, 1.03); b.set_xlabel(r'lag $\tau$ (ms)'); b.set_ylabel(r'$|g(Z,\tau)|$')
    b.text(0.03, 0.08, 'deeper gate', transform=b.transAxes, color=DBLUE, fontsize=12); arrow(b, (0.9, 0.42), (0.03, 0.42), col=DBLUE, lw=1.2, ms=10)
    b.set_title('measured: decorrelation per depth (sketch)', loc='left', fontsize=13, color=INK)
    save(fg, 'geometry')


@fig
def ehf_sketch():
    """EHF geometry, double pass unfolded: the pair of fields (t and t + tau) as two rays; their separation is xi at the surface, x_d at the
    backscattering plane and 2 x_d - xi back at the surface; every layer is a screen shifted by v_l tau."""
    fg, a = plt.subplots(figsize=(6.6, 3.5)); a.set_xlim(0, 10); a.set_ylim(-2.1, 3.45); a.axis('off')
    xi, xd = 2.0, 0.6; ray = lambda x: xi + (xd - xi) * (x - 1) / 4
    for x, sh in ((2, 0.25), (3, 0.55), (4, 0.45), (6, 0.45), (7, 0.55), (8, 0.25)):
        a.add_patch(Rectangle((x - 0.16, -1.25), 0.32, 4.0, fc=PALE, ec='none')); arrow(a, (x, -1.2), (x, -1.2 + 1.3 * sh), col=ORANGE, lw=1.8, ms=10)
    a.text(5.0, -1.55, r'layers $l$, each shifted by its own $v_l\tau$', color=ORANGE, fontsize=12, ha='center', va='center')
    for x in (1, 9): a.plot([x, x], [-1.25, 2.75], color=GREY, lw=1.2)
    a.plot([5, 5], [-1.25, 2.75], color=INK, lw=2.4)
    a.text(1, 3.0, 'surface', ha='center', fontsize=12, color=GREY); a.text(9, 3.0, 'surface', ha='center', fontsize=12, color=GREY); a.text(5, 3.0, r'backscattering plane at $Z$, moved by $v(Z)\tau$', ha='center', fontsize=12)
    a.plot([1, 9], [0, 0], color=BLUE, lw=2.2); a.plot([1, 9], [ray(1), ray(9)], color=DBLUE, lw=2.2, ls=(0, (5, 2)))
    a.text(1.25, 2.28, r'field at $t+\tau$', color=DBLUE, fontsize=12, ha='left', va='center'); a.text(6.3, 0.2, r'field at $t$', color=BLUE, fontsize=12, ha='left', va='bottom')
    for x, lab, ha, dx in ((1, r'$\vec{\xi}$', 'right', -0.15), (5, r'$\vec{x}_d$', 'left', 0.12), (9, r'$2\vec{x}_d-\vec{\xi}$', 'left', 0.15)):
        a.annotate('', (x, ray(x)), (x, 0), arrowprops=dict(arrowstyle='<->', color=INK, lw=1.1, shrinkA=0, shrinkB=0)); a.text(x + dx, ray(x) / 2, lab, ha=ha, va='center', fontsize=16)
    a.annotate('', (2, ray(2)), (2, 0), arrowprops=dict(arrowstyle='<->', color=GREY, lw=1.0, shrinkA=0, shrinkB=0))
    a.text(2.15, 0.6, r'separation at $z_l$', fontsize=11.5, color=GREY, va='center')
    arrow(a, (1.3, -1.95), (4.7, -1.95), col=GREY, lw=1.2, ms=10); arrow(a, (5.3, -1.95), (8.7, -1.95), col=GREY, lw=1.2, ms=10)
    a.text(0.95, -1.95, 'in', color=GREY, fontsize=12, ha='right', va='center'); a.text(9.05, -1.95, 'out', color=GREY, fontsize=12, ha='left', va='center')
    save(fg, 'ehf_sketch')


@fig
def single():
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
    save(fg, 'single')


@fig
def enhance():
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
    save(fg, 'enhance')


@fig
def paths():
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
    save(fg, 'paths')


@fig
def phasefn():
    from phasefn import GK, mie_table, _trapz
    from ehf_core import LAM0
    th = np.linspace(0, math.pi, 20001); n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
    C = []
    for al, col, ls in ((0.49, INK, '-'), (1.7, INK, (0, (4, 2)))):
        o = GK.matched(al, 0.96); p = o.pdf(th); p4 = 2 * p / _trapz(p * np.sin(th), th); C.append((th, p4, col, ls, rf'blood, GK $\alpha$ = {al:g}  ($\langle\cos\theta\rangle$ = 0.96)'))
    for d, col in ((5.0, ORANGE), (4.0, BLUE)):
        t = mie_table(d, n_ps, NIDX, LAM0, cv=0.02); p4 = 2 * t.p / _trapz(t.p * np.sin(t.theta), t.theta); C.append((t.theta, p4, col, '-', rf'PS {d:g} µm, Mie  ($\langle\cos\theta\rangle$ = {t.g:.2f})'))
    fg, (a, b) = plt.subplots(1, 2, figsize=(12.3, 4.6), gridspec_kw=dict(width_ratios=[1.5, 1], wspace=0.2))
    for t_, p4, col, ls, lab in C:
        a.semilogy(np.degrees(t_), p4, color=col, ls=ls, lw=1.8, label=lab); s = t_ >= math.radians(150); b.semilogy(np.degrees(t_[s]), p4[s], color=col, ls=ls, lw=1.8)
        print(f'  {lab}: 4 pi p(180) = {p4[-1]:.4f}')
    a.axhline(1, color=GREY, lw=0.8, ls=':'); a.text(178, 1.25, 'isotropic', color=GREY, ha='right', fontsize=11)
    a.set_xlim(0, 180); a.set_xticks(range(0, 181, 30)); a.set_xlabel(r'scattering angle $\theta$ (deg)'); a.set_ylabel(r'$4\pi\,p(\theta)$'); a.legend(fontsize=12, loc='upper right')
    b.set_xlim(150, 180); b.set_xlabel(r'$\theta$ (deg)'); b.set_title('backscatter: the OCT signal', loc='left', fontsize=13)
    for x in (a, b): x.grid(color='#e6e6e6', lw=0.6)
    save(fg, 'phasefn')


@fig
def models():
    cols = ['single\nscattering', 'EHF', 'correlation\ndiffusion (D)', 'correlation\ntransfer (CTE)', 'gated\nMonte Carlo']
    rows = ['beam, focus, confocal detection', 'multiple forward scattering', 'large angles, many events', 'phase of the detected paths, no closure', 'flow profile $v(z)$, any shape', 'no noise: usable in a fit']
    M = [[1, 1, 0, 1, 1], [0, 1, 0, 1, 1], [0, 0, 1, 1, 1], [1, 1, 0, 1, 1], [1, 1, 1, 1, 1], [1, 1, 1, 1, 0]]
    cost = ['closed form', 'seconds', 'minutes', 'core-hours once,\nthen ms per profile', 'GPU-hours\nper profile']
    fg, a = plt.subplots(figsize=(12.3, 5.0)); a.set_xlim(0, 12.3); a.set_ylim(0, 5.0); a.axis('off')
    x0, dx, y0, dy = 4.75, 1.72, 3.62, 0.56
    for j, c in enumerate(cols):
        a.add_patch(FancyBboxPatch((x0 + j * dx - 0.78, 4.05), 1.56, 0.85, boxstyle='round,pad=0,rounding_size=0.12', fc=[PALE, '#dfeafa', '#dfeafa', '#bcd6f7', '#e3e3e3'][j], ec='none'))
        a.text(x0 + j * dx, 4.475, c, ha='center', va='center', fontsize=12.5, fontweight='bold')
        a.text(x0 + j * dx, 0.28, cost[j], ha='center', va='center', fontsize=11.5, color=GREY)
    for i, r in enumerate(rows):
        y = y0 - i * dy; a.text(0.1, y, r, va='center', fontsize=13); a.plot([0.1, 12.2], [y - dy / 2, y - dy / 2], color=LIGHT, lw=0.6)
        for j in range(5):
            a.add_patch(Circle((x0 + j * dx, y), 0.14, fc=BLUE if M[i][j] else 'white', ec=BLUE if M[i][j] else '#a9b2bd', lw=1.5))
    a.text(0.1, 0.28, 'cost of a forward model', va='center', fontsize=13.5)
    save(fg, 'models')


@fig
def mc_ref():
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
    save(fg, 'mc_ref')


def tau_e(t, g, lev=math.exp(-1)):
    from curve_shape_mc import tau_at
    return tau_at(np.r_[0.0, t], np.r_[1.0, g], np.array([lev]))[0]


@fig
def ehf():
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
    a.set_ylabel(r'$\langle\Omega^2\rangle$: model / gated MC'); a.legend(fontsize=11.5, ncol=2, loc='upper left'); a.set_title('Doppler variance (small lags)', loc='left', fontsize=13)
    b.set_ylabel('1/e rate: EHF / gated MC'); b.set_ylim(0.8, 1.45); b.legend(fontsize=11.5, loc='upper left'); b.set_title('Rate at 1/e', loc='left', fontsize=13)
    save(fg, 'ehf')


@fig
def cte_solve():
    fg, a = plt.subplots(figsize=(12.3, 2.5)); a.set_xlim(0, 12.3); a.set_ylim(0, 2.5); a.axis('off')
    B = [('lag $\\tau$', 'moments $\\langle\\Omega^2\\rangle$, $\\langle\\Omega^4\\rangle$\nor Krylov space in $\\tau$'), ('path length $L$', 'Laplace variable $u$,\nBromwich inversion'),
         ('lateral position', 'transverse wavenumber\n$\\kappa$ (beam, confocal)'), ('direction $\\hat{\\mathbf{s}}$', 'discrete ordinates,\n$N$ = 32 - 48'), ('depth $z$', 'exact eigenmodes\nof the slab')]
    w = 2.2; gap = (12.3 - 5 * w) / 4
    for j, (h, s) in enumerate(B):
        x = j * (w + gap); a.add_patch(FancyBboxPatch((x, 0.15), w, 2.2, boxstyle='round,pad=0,rounding_size=0.12', fc=PALE, ec='none'))
        a.text(x + w / 2, 1.9, h, ha='center', va='center', fontsize=13.5, fontweight='bold'); arrow(a, (x + w / 2, 1.62), (x + w / 2, 1.25), col=BLUE, lw=1.6, ms=11)
        a.text(x + w / 2, 0.72, s, ha='center', va='center', fontsize=12)
    save(fg, 'cte_solve')


@fig
def kernel_check():
    fg, a = plt.subplots(figsize=(6.6, 4.5))
    for pr, col in (('pois', INK), ('skew0.8', BLUE), ('skewexp', ORANGE), ('blunt3', GREY)):
        d = np.load(f'results_cte/wide/forward_{pr}.npz'); Z = d['Z'] / 1000
        a.plot(Z, np.sqrt(d['q_model']) / 1000, color=col, lw=2, label=NAME[pr]); a.plot(Z, np.sqrt(d['q_mc']) / 1000, 'o', ms=4.5, mfc='white', mec=col, mew=1.1)
    a.plot([], [], 'o', ms=4.5, mfc='white', mec=GREY, mew=1.1, label='gated MC'); a.axvline(2.0, color=GREY, lw=0.8, ls=':'); a.text(2.03, 1.0, 'wall', color=GREY, fontsize=11.5)
    a.set_xlim(0, 3.4); a.set_ylim(0, None); a.set_xlabel(r'gate depth $Z_g$ (mm)'); a.set_ylabel(r'$\langle\Omega^2\rangle^{1/2}$ (rad/ms)'); a.legend(fontsize=11.5, loc='lower right')
    a.set_title('Blood, one kernel, four profiles', loc='left', fontsize=13); a.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'kernel_check')


@fig
def profiles():
    fg, a = plt.subplots(figsize=(5.6, 4.6)); z = np.linspace(0, 2000, 801)
    for pr, col, ls in (('pois', INK, '-'), ('skew0.8', BLUE, '-'), ('skewexp', ORANGE, '-'), ('blunt3', GREY, (0, (4, 2))), ('D1000v10', DBLUE, (0, (1, 1.5)))):
        zz = np.linspace(0, 1000, 401) if pr == 'D1000v10' else z; a.plot(zz / 1000, profile(pr, zz) / 1000, color=col, ls=ls, label=NAME[pr])
    a.set_xlabel(r'depth $z$ (mm)'); a.set_ylabel(r'$v$ (mm/s)'); a.set_xlim(0, 2); a.set_ylim(0, 10.5); a.legend(fontsize=11.5, loc='upper right')
    save(fg, 'profiles')


@fig
def matrix():
    cols = ['gated MC', 'CTE\nmoments', 'CTE\nwhole curve', 'profile\nretrieval']
    rows = [('blood, GK $\\alpha$ = 0.49, 35 /mm', '5 profiles, 2 backdrops', [2, 2, 2, 2]), ('PS 5 µm, 10 /mm', 'Poiseuille', [2, 2, 0, 0]), ('PS 5 µm, 5 /mm', 'Poiseuille', [2, 2, 0, 0]),
            ('blood, GK $\\alpha$ = 1.7', 'model only', [0, 2, 0, 0]), ('PS 4 µm, 1 - 10 /mm', 'early runs (EHF fits)', [2, 0, 0, 1])]
    fg, a = plt.subplots(figsize=(7.4, 4.6)); a.set_xlim(0, 7.4); a.set_ylim(0, 4.6); a.axis('off'); x0, dx, y0, dy = 3.6, 1.15, 3.45, 0.72
    for j, c in enumerate(cols): a.text(x0 + j * dx, 4.2, c, ha='center', va='center', fontsize=11.5, fontweight='bold')
    for i, (r, sub, m) in enumerate(rows):
        y = y0 - i * dy; a.text(0.0, y + 0.12, r, va='center', fontsize=12.5); a.text(0.0, y - 0.17, sub, va='center', fontsize=10.5, color=GREY); a.plot([0, 7.4], [y - dy / 2, y - dy / 2], color=LIGHT, lw=0.6)
        for j in range(4):
            a.add_patch(Circle((x0 + j * dx, y), 0.14, fc={2: BLUE, 1: LBLUE, 0: 'white'}[m[j]], ec=BLUE if m[j] else '#a9b2bd', lw=1.4))
    save(fg, 'matrix')


@fig
def observables():
    c = np.load('results_cte/curve/curve_shallow_N32.npz'); t = c['taus']; i = int(np.argmin(abs(c['Z'] - 400))); gm = c['skewexp_matched/g_mc'][i]; gc = c['skewexp_matched/g'][i]; q = float(c['skewexp_matched/q'][i])
    fg, a = plt.subplots(figsize=(6.6, 4.6)); tf = np.geomspace(t[0], t[-1], 300)
    a.plot(1e3 * tf, np.exp(-0.5 * q * tf ** 2), color=GREY, lw=1.4, ls=(0, (4, 2)), label=r'Gaussian closure, $\exp(-\langle\Omega^2\rangle\tau^2/2)$')
    a.plot(1e3 * t, gc, color=BLUE, lw=2.2, label='CTE, whole curve'); a.plot(1e3 * t, gm, 'o', ms=6.5, mfc='white', mec=INK, mew=1.3, label='gated MC')
    te = tau_e(t, gm); a.axhline(math.exp(-1), color=GREY, lw=0.7, ls=':'); a.plot([1e3 * te], [math.exp(-1)], 'o', ms=9, color=ORANGE, zorder=5)
    a.annotate(r'$\tau_c$ at 1/e', (1e3 * te, math.exp(-1)), xytext=(18, 14), textcoords='offset points', color=ORANGE, fontsize=13)
    a.annotate(r'small lags: $\langle\Omega^2\rangle$', (1e3 * t[2], gm[2]), xytext=(-2, -46), textcoords='offset points', color=INK, fontsize=13, arrowprops=dict(arrowstyle='->', color=INK, lw=1))
    a.set_xscale('log'); a.set_ylim(0, 1.03); a.set_xlabel(r'lag $\tau$ (ms)'); a.set_ylabel(r'$g$'); a.legend(fontsize=11.5, loc='lower left')
    a.set_title(f'Blood, skewexp, gate {c["Z"][i] / 1000:g} mm', loc='left', fontsize=13)
    save(fg, 'observables')


@fig
def forward():
    CASES = ['pois', 'skew0.8', 'skewexp', 'blunt3', 'pois_static', 'skewexp_static', 'blunt3_static', 'D1000v10']
    fg, a = plt.subplots(figsize=(12.3, 4.4)); a.axhspan(-1, 1, color=PALE, lw=0); a.axhline(0, color=GREY, lw=0.7); allv = []
    for c in CASES:
        d = np.load(f'results_cte/wide/forward_{c}.npz'); e = 100 * (d['q_model'] / d['q_mc'] - 1); allv.append(np.abs(e).mean())
        col, lw, ls = (INK, 1.8, (0, (4, 2))) if c == 'D1000v10' else (ORANGE, 1.6, '-') if c.endswith('static') else (BLUE, 1.2, '-')
        a.plot(d['Z'] / 1000, e, color=col, lw=lw, ls=ls, zorder=3 if col != BLUE else 2)
    print('  forward mean abs % per case', np.round(allv, 2))
    a.plot([], [], color=BLUE, lw=1.2, label='2 mm channel, nothing below (4 profiles)'); a.plot([], [], color=ORANGE, lw=1.6, label='2 mm channel, blood at rest below (3 profiles)')
    a.plot([], [], color=INK, lw=1.8, ls=(0, (4, 2)), label='1 mm channel, 10 mm/s, nothing below')
    a.axvline(2.0, color=GREY, lw=0.8, ls=':'); a.text(2.02, 2.1, 'far wall (2 mm channels)', color=GREY, fontsize=11.5)
    a.set_xlim(0, 3.4); a.set_ylim(-2.6, 2.6); a.set_xlabel(r'gate depth $Z_g$ (mm)'); a.set_ylabel(r'$\langle\Omega^2\rangle$: CTE / MC $-$ 1 (%)'); a.legend(ncol=3, loc='lower left', fontsize=12)
    save(fg, 'forward')


@fig
def curves():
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
    b.axhline(0, color=GREY, lw=0.7); b.set_ylim(-3.5, 2.5); b.set_xlabel(r'gate depth $Z_g$ (mm)'); b.set_ylabel(r'lag $\tau$ at which $g$ reaches the value: CTE / MC $-$ 1 (%)'); b.legend(fontsize=11.5, ncol=2)
    b.set_title('Crossing lags of the curves, per gate', loc='left', fontsize=13)
    b.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'curves')


@fig
def inversion():
    fg, ax = plt.subplots(1, 4, figsize=(12.3, 3.7), sharey=True, gridspec_kw=dict(wspace=0.08))
    for a, pr in zip(ax, ('pois', 'skew0.8', 'skewexp', 'blunt3')):
        f = np.load(f'results_cte/invert/fit_{pr}_matched_mc_cte_spl200_n48.npz'); z = f['z'] / 1000
        a.plot(z, f['v_true'] / 1000, color=INK, lw=5, alpha=0.22, label='true'); a.plot(z, f['v_est'] / 1000, color=BLUE, lw=1.8, label='retrieved, nothing below')
        a.set_title(NAME[pr], loc='left', fontsize=13); a.set_xlim(0, 2); a.set_xticks([0, 0.5, 1, 1.5]); a.set_ylim(0, 7.4); a.set_xlabel(r'depth $z$ (mm)')
        b = f['bands'][:, 0]; a.text(0.5, 0.11, ' / '.join(f'{x:+.1f}' for x in b) + ' %', transform=a.transAxes, ha='center', fontsize=10.5, color=BLUE)
        print('  bands', pr, np.round(f['bands'][:, 0], 2), 'chi2/n', float(f['chi2']) / int(f['n']))
        fs = f'results_cte/invert/fit_{pr}_static_mc_cte_spl200_n48.npz'
        if os.path.exists(fs):
            f = np.load(fs); a.plot(f['z'] / 1000, f['v_est'] / 1000, color=ORANGE, lw=1.6, ls=(0, (4, 2)), label='retrieved, blood at rest below'); b = f['bands'][:, 0]
            a.text(0.5, 0.03, ' / '.join(f'{x:+.1f}' for x in b) + ' %', transform=a.transAxes, ha='center', fontsize=10.5, color=ORANGE); print('  bands static', pr, np.round(b, 2))
    ax[0].set_ylabel(r'$v$ (mm/s)'); ax[0].legend(fontsize=10.5, loc='upper left')
    save(fg, 'inversion')


@fig
def width():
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
    save(fg, 'width')


@fig
def ps():
    P = np.load('results_cte/pf/pf_ps.npz'); fg, a = plt.subplots(figsize=(7.6, 4.5))
    for mu, col in ((10, BLUE), (5, ORANGE)):
        Z, e, se = P[f'mu{mu}/Z'], P[f'mu{mu}/err'], P[f'mu{mu}/se']; a.fill_between(Z / 1000, -2 * se, 2 * se, color=col, alpha=0.14, lw=0); a.plot(Z / 1000, e, color=col, lw=2.2, label=f'{mu} /mm')
        print(f'  PS mu {mu}: mean abs {np.abs(e).mean():.2f} %, range {e.min():+.2f} {e.max():+.2f}')
    a.axhline(0, color=GREY, lw=0.7); a.set_ylim(-3, 3); a.set_xlim(0.1, 1.95); a.set_xlabel(r'gate depth $Z_g$ (mm)'); a.set_ylabel(r'$\langle\Omega^2\rangle$: CTE / MC $-$ 1 (%)')
    a.legend(fontsize=12, loc='lower right', title=r'$\mu_s$  (band: 2 s.e. of the MC)', title_fontsize=11.5); a.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'ps')


@fig
def alpha():
    A = np.load('results_cte/pf/pf_alpha_fine.npz'); fg, (a, b) = plt.subplots(1, 2, figsize=(12.3, 4.3), gridspec_kw=dict(wspace=0.22)); Z = A['Z'] / 1000
    a.plot(Z, A['rq_pois'], color=BLUE, lw=2.2, label='Poiseuille'); a.plot(Z, A['rq_skewexp'], color=ORANGE, lw=2.2, label='skewexp')
    a.axhline(0.744, color=GREY, lw=1, ls=(0, (4, 2))); a.text(2.28, 0.80, 'diffusive limit, 0.74', color=GREY, ha='right', fontsize=11.5); a.axhline(1, color=GREY, lw=0.7)
    a.axvline(2.0, color=GREY, lw=0.8, ls=':'); a.set_ylim(0.6, 3.0); a.set_xlim(0.1, 2.3); a.set_xlabel(r'gate depth $Z_g$ (mm)')
    a.set_ylabel(r'$\langle\Omega^2\rangle$:  $\alpha$ = 1.7 / $\alpha$ = 0.49'); a.legend(fontsize=12, loc='upper center')
    b.semilogy(Z, A['rG0'], color=INK, lw=2.2); b.axhline(0.128, color=GREY, lw=1, ls=(0, (4, 2))); b.text(2.28, 0.137, r'ratio of $p(180^\circ)$, 0.13', color=GREY, ha='right', fontsize=11.5)
    b.axvline(2.0, color=GREY, lw=0.8, ls=':'); b.set_ylim(0.07, 1.2); b.set_xlim(0.1, 2.3); b.set_xlabel(r'gate depth $Z_g$ (mm)'); b.set_ylabel(r'signal $G(Z_g,0)$:  $\alpha$ = 1.7 / $\alpha$ = 0.49')
    for x in (a, b): x.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'alpha')


@fig
def requirements():
    """A-line rate at which the first lag falls at g = 0.9 and at g = 0.5, per gate: g depends on v tau only, so the lags of the
    gated MC (v_max = 5 mm/s, Poiseuille, 2 mm channel) scale with 5 mm/s / v_max."""
    from curve_shape_mc import tau_at
    C = 'results_cte/curve/curve_'
    SRC = {'blood': ('shallow_N32', 'deep_N32'), 'ps10': ('shallow_mie5_mu10_N32', 'mid_mie5_mu10_N32'), 'ps5': ('shallow_mie5_mu5_N32_t13', 'mid_mie5_mu5_N32_a4')}
    LV = np.array([0.9, 0.5]); TL = {}
    for k, fs in SRC.items():
        zz, tt = [], []
        for f in fs:
            d = np.load(C + f + '.npz'); t = d['taus']
            for i, z in enumerate(d['Z']):
                if z <= 1900: zz.append(z); tt.append(tau_at(np.r_[0.0, t], np.r_[1.0, d['pois_matched/g_mc'][i]], LV))
        TL[k] = (np.array(zz) / 1000, np.array(tt))
    fg, a = plt.subplots(figsize=(7.6, 5.2))
    CASES = [('blood', 400.0, INK, 'blood, 40 cm/s'), ('blood', 5.0, GREY, 'blood, 5 mm/s (the MC runs)'), ('ps10', 10.0, BLUE, 'PS 10 /mm, 10 mm/s'), ('ps5', 10.0, ORANGE, 'PS 5 /mm, 10 mm/s')]
    for k, v, col, lab in CASES:
        z, t = TL[k]; f = (v / 5.0) / t / 1e3                                   # kHz
        a.plot(z, f[:, 0], color=col, lw=2.2, label=lab); a.plot(z, f[:, 1], color=col, lw=2.0, ls=(0, (5, 2)))
        i = int(np.nanargmax(f[:, 0]))
        print(f'  {lab}: f_A (kHz) for g = 0.9 at lag 1: max {np.nanmax(f[:, 0]):.0f} at {z[i]:.2f} mm; at 0.5/1/1.5/1.9 mm ' + ' / '.join(f'{f[int(np.argmin(abs(z - x))), 0]:.0f}' for x in (0.5, 1.0, 1.5, 1.9))
              + f'; for g = 0.5: max {np.nanmax(f[:, 1]):.0f}; at 0.5/1/1.5/1.9 mm ' + ' / '.join(f'{f[int(np.argmin(abs(z - x))), 1]:.0f}' for x in (0.5, 1.0, 1.5, 1.9)))
    for y, s, x in ((100, '100 kHz', 1.0), (1500, '1.5 MHz', 0.03)):
        a.axhline(y, color=GREY, lw=0.8, ls=':'); a.text(x, y * 1.08, s, color=GREY, fontsize=11)
    a.set_yscale('log'); a.set_xlim(0, 1.95); a.set_ylim(0.08, 6e3); a.set_xlabel(r'gate depth $Z_g$ (mm)'); a.set_ylabel(r'A-line rate $f_A$ (kHz)')
    a.legend(fontsize=11.5, loc='lower right', ncol=2, title=r'solid: first lag at $g$ = 0.9;  dashed: at $g$ = 0.5', title_fontsize=11.5); a.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'requirements')


def mcfile(f):
    """Gated MC file; the newer runs are only in the main checkout."""
    return f if os.path.exists(f) else '../../../' + f


@fig
def backdrops():
    fg, a = plt.subplots(figsize=(5.8, 2.1)); a.set_xlim(0, 5.8); a.set_ylim(0, 2.1); a.axis('off')
    C = [('nothing below\n("matched")', 'white'), ('blood at rest,\n35 /mm', '#f1c2ba'), ('at rest,\n17.5 /mm', '#f8dfdb')]
    a.text(0.1, 1.93, 'Below the 2 mm channel (backdrop), three MC variants:', fontsize=11.5, va='center')
    for j, (lab, col) in enumerate(C):
        x = 0.1 + j * 1.95; a.add_patch(Rectangle((x, 0.05), 1.7, 0.78, fc=col, ec=GREY, lw=0.8)); a.add_patch(Rectangle((x, 0.83), 1.7, 0.85, fc='#fbe9e6', ec=GREY, lw=0.8))
        for y in (1.0, 1.25, 1.5):
            v = 1 - ((y - 1.255) / 0.425) ** 2; arrow(a, (x + 0.12, y), (x + 0.12 + 1.2 * v, y), col='#c0392b', lw=1.2, ms=8)
        a.text(x + 0.85, 0.44, lab, ha='center', va='center', fontsize=10.5)
    save(fg, 'backdrops')


def _dlog(bd):
    R = []
    for ln in open(f'results_modelD/checks/slab_phase_by_depth_{bd}.log', encoding='utf-8-sig', errors='ignore'):
        p = ln.split('|')
        if len(p) == 5 and p[0].strip()[:1].isdigit():
            lo, hi = p[0].split('-'); R.append((float(lo), float(hi), float(p[2]), float(p[3])))
    return np.array(R)


@fig
def modeld():
    """Doppler variance of detected paths per depth bin: slab MC against model D's local shear term (results_modelD/checks/slab_phase_by_depth_*.log)."""
    fg, (a, b) = plt.subplots(1, 2, figsize=(7.0, 3.9), gridspec_kw=dict(wspace=0.34)); R = _dlog('matched'); zc = (R[:, 0] + R[:, 1]) / 2000; sc = R[:, 2].max()
    a.step(np.r_[R[:, 0], R[-1, 1]] / 1000, np.r_[R[:, 2], R[-1, 2]] / sc, where='post', color=INK, lw=2, label='slab MC'); a.step(np.r_[R[:, 0], R[-1, 1]] / 1000, np.r_[R[:, 3], R[-1, 3]] / sc, where='post', color=ORANGE, lw=2, label='local shear term')
    a.set_xlim(0, 2); a.set_ylim(0, None); a.set_xlabel(r'depth $z$ (mm)'); a.set_ylabel(r'share of $\langle\Omega^2\rangle$ per 100 µm (norm.)'); a.legend(fontsize=11, loc='upper right')
    a.set_title('Detected paths of 8 - 12 mm', loc='left', fontsize=12.5)
    for bd, col, lab in (('matched', BLUE, 'nothing below'), ('static', ORANGE, 'blood at rest below')):
        R = _dlog(bd); ok = R[:, 2] > 0.03 * R[:, 2].max(); b.plot(zc[ok], (R[:, 3] / R[:, 2])[ok], 'o-', color=col, ms=4.5, lw=1.6, label=f'{lab}: total {R[:, 3].sum() / R[:, 2].sum():.2f}')
        print(f'  model D local / MC, {bd}: total {R[:, 3].sum() / R[:, 2].sum():.3f}')
    b.axhline(1, color=GREY, lw=0.7); b.set_xlim(0, 2); b.set_ylim(0, 5); b.set_xlabel(r'depth $z$ (mm)'); b.set_ylabel('local shear term / MC'); b.legend(fontsize=10.5, loc='upper center')
    b.set_title('Overestimate, by depth', loc='left', fontsize=12.5)
    for x in (a, b): x.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'modeld')


@fig
def hybrid():
    """1/e rate over the gated MC: plain EHF (results_cte/compare_shallow.md) and model D (results_modelD/compare_d.md, band means)."""
    Z = np.array([100, 150, 200, 250, 300, 350, 400, 500, 600, 700, 800]) / 1000
    E = {'Poiseuille': [1.012, 1.033, 1.041, 1.046, 1.060, 1.082, 1.101, 1.173, 1.251, 1.311, 1.359], 'skewexp': [1.009, 1.027, 1.029, 1.023, 1.019, 1.011, 1.002, 0.966, 0.914, 0.881, 0.912]}
    ed = [1, 1.5, 2, 2.5, 3, 4, 5, 6]; Dm = {'Poiseuille, nothing below': [0.50, 0.69, 0.89, 1.00, 1.12, 1.21, 1.27], 'Poiseuille, blood at rest below': [0.50, 0.68, 0.84, 0.91, 0.97, 1.02, 1.05], 'skew 0.8, nothing below': [0.65, 0.80, 0.95, 1.05, 1.15, 1.23, 1.30]}
    fg, a = plt.subplots(figsize=(12.3, 4.3)); a.axhspan(0.95, 1.05, color=PALE, lw=0); a.axhline(1, color=GREY, lw=0.7); a.axvspan(1.0, 2.0, color='#fbe9e6', lw=0, zorder=0)
    a.text(1.5, 0.44, 'far half of the channel', ha='center', fontsize=11.5, color='#c0392b'); a.text(5.95, 0.965, r'$\pm$ 5 %', ha='right', fontsize=11, color=GREY)
    for (lab, r), ls in zip(E.items(), ('-', (0, (4, 2)))): a.plot(Z, r, color=BLUE, ls=ls, marker='s', ms=4.5, mfc='white', lw=1.8, label=f'EHF, {lab}')
    for (lab, r), (col, ls) in zip(Dm.items(), ((ORANGE, '-'), (ORANGE, (0, (4, 2))), (INK, (0, (1, 1.5))))): a.step(ed, r + r[-1:], where='post', color=col, ls=ls, lw=2, label=f'diffusion (D), {lab}')
    a.set_xlim(0, 6); a.set_ylim(0.4, 1.85); a.set_xlabel(r'gate depth $Z_g$ (mm)'); a.set_ylabel('1/e rate: model / gated MC'); a.legend(fontsize=11, loc='upper right', ncol=2)
    a.text(0.12, 1.47, 'paraxial: fails as\nangles add up', fontsize=11, color=DBLUE, va='center'); a.text(2.1, 0.6, 'too slow: the in and out legs carry no phase', fontsize=11, color=ORANGE, va='center')
    a.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'hybrid')


@fig
def cte_terms():
    B = [(r'$\hat{\mathbf{s}}\cdot\nabla I$', 'change along\nthe ray'), (r'$\partial_L I$', 'path length grows\nalong the ray\n(coherence gate)'), (r'$\mu_s\,I$', 'scattered out of\nthis direction'),
         (r'$\mu_s\int p\;\ldots\;I(\hat{\mathbf{s}}_{i})\,d\hat{\mathbf{s}}_{i}$', 'scattered in from\nall directions $\\hat{\\mathbf{s}}_i$'), (r'$e^{\,ik(\hat{\mathbf{s}}-\hat{\mathbf{s}}_{i})\cdot\mathbf{v}\tau}$', 'scatterer moved by $\\mathbf{v}\\tau$\nbetween the two fields'), (r'$S$', 'incident beam')]
    W = [1.75, 2.05, 1.85, 2.35, 2.5, 1.3]; gap = (12.3 - sum(W)) / 5; fg, a = plt.subplots(figsize=(12.3, 1.9)); a.set_xlim(0, 12.3); a.set_ylim(0, 1.9); a.axis('off'); x = 0.0
    for (m, t), w in zip(B, W):
        a.add_patch(FancyBboxPatch((x, 0.05), w, 1.8, boxstyle='round,pad=0,rounding_size=0.12', fc='#dfeafa' if 'tau' in m else PALE, ec='none'))
        a.text(x + w / 2, 1.42, m, ha='center', va='center', fontsize=15); a.text(x + w / 2, 0.58, t, ha='center', va='center', fontsize=11.5); x += w + gap
    save(fg, 'cte_terms')


@fig
def series():
    c = np.load('results_cte/curve/curve_shallow_N32.npz'); t = c['taus']; i = int(np.argmin(abs(c['Z'] - 400))); gm = c['skewexp_matched/g_mc'][i]; gc = c['skewexp_matched/g'][i]; q = float(c['skewexp_matched/q'][i])
    fg, a = plt.subplots(figsize=(5.4, 3.7)); tf = np.geomspace(t[0], t[-1], 300)
    a.plot(1e3 * tf, 1 - 0.5 * q * tf ** 2, color=ORANGE, lw=1.8, ls=(0, (4, 2)), label=r'series to $\tau^2$'); a.plot(1e3 * tf, np.exp(-0.5 * q * tf ** 2), color=GREY, lw=1.4, ls=(0, (1, 1.5)), label='Gaussian closure')
    a.plot(1e3 * t, gc, color=BLUE, lw=2.2, label='Krylov solution'); a.plot(1e3 * t, gm, 'o', ms=6, mfc='white', mec=INK, mew=1.2, label='gated MC')
    a.set_xscale('log'); a.set_ylim(0, 1.03); a.set_xlabel(r'lag $\tau$ (ms)'); a.set_ylabel(r'$g$'); a.legend(fontsize=10.5, loc='lower left'); a.set_title(f'Blood, skewexp, gate {c["Z"][i] / 1000:g} mm', loc='left', fontsize=12.5)
    a.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'series')


@fig
def kernel_map():
    """The kernel K(Z_g; z, z') of three gates, from the per-gate matrices on the 93 cubic B-splines (dual basis: K(z, z') = B(z)^T M^-1 K M^-1 B(z'), M the Gram matrix)."""
    from cte_kernel import shear_basis
    from matplotlib.colors import LinearSegmentedColormap
    S = [np.load('results_cte/kernel/gates_wshallow_N48_w31.5.npz'), np.load('results_cte/kernel/gates_wide_N32_w31.5.npz')]
    zz = np.linspace(0, 3500, 7001); B = shear_basis(zz, 'uni'); wq = np.full(len(zz), zz[1] - zz[0]); wq[[0, -1]] /= 2; Mi = np.linalg.inv((B * wq) @ B.T)
    cm = LinearSegmentedColormap.from_list('d', [ORANGE, 'white', DBLUE]); fg, ax = plt.subplots(1, 3, figsize=(7.6, 2.7), gridspec_kw=dict(wspace=0.55))
    for a, zg in zip(ax, (300, 1000, 2000)):
        d = S[0] if zg <= 850 else S[1]; grp = str(d['groups'][0]); i = int(np.argmin(abs(d['Z'] - zg))); K = d[grp + '/K'][i] / d[grp + '/G0'][i]
        zs = np.linspace(0, zg, 241); P = shear_basis(zs, 'uni').T @ Mi; Kz = P @ K @ P.T; vm = np.abs(Kz).max()
        a.imshow(Kz, extent=(0, zg / 1000, 0, zg / 1000), origin='lower', cmap=cm, vmin=-vm, vmax=vm, interpolation='bilinear'); a.set_title(f'gate {zg / 1000:g} mm', loc='left', fontsize=11); a.tick_params(labelsize=9.5)
        a.set_xlabel(r'$z$ (mm)', fontsize=11); a.set_ylabel(r'$z_2$ (mm)', fontsize=11); a.set_xlabel(r'$z_1$ (mm)', fontsize=11); a.spines[['top', 'right']].set_visible(True); print(f'  kernel map {zg}: min / max = {Kz.min() / vm:+.2f}')
    save(fg, 'kernel_map')


@fig
def backdrop():
    """Poiseuille, 2 mm channel, gated MC with three backdrops: second moment and signal against the run without backdrop (results_cte/width/backdrop_gates.log, MC files),
    and fits with the width-independent kernel, which assumes blood at rest of 35 /mm below (invert_cte_wide.py --cases pois_static pois_static17.5 pois_asblood --below b --tag _bdx_b<b>)."""
    R = []
    for ln in open('results_cte/width/backdrop_gates.log', encoding='utf-8-sig', errors='ignore'):
        p = ln.split()
        if len(p) > 6 and p[1] == 'st35/m': R.append((float(p[0]), float(p[2]), float(p[5])))
    R = np.array(R); fg, (a, b, c) = plt.subplots(1, 3, figsize=(12.3, 4.2), gridspec_kw=dict(width_ratios=[1, 1, 1.15], wspace=0.3))
    a.plot(R[:, 0] / 1000, R[:, 1], color=ORANGE, lw=2, label='35 /mm below'); a.plot(R[:, 0] / 1000, R[:, 2], color=BLUE, lw=2, label='17.5 /mm below')
    a.set_ylabel(r'$\langle\Omega^2\rangle$: with backdrop / without'); a.set_ylim(0.92, 1.3); a.set_title('Decorrelation (second moment)', loc='left', fontsize=12.5); a.legend(fontsize=11, loc='upper left')
    a.annotate('equal within 0.3 %\nabove the wall', (1.0, 1.0), xytext=(0.15, 0.932), fontsize=10.5, color=GREY, arrowprops=dict(arrowstyle='->', color=GREY, lw=0.9))
    G = {}
    for k, f in (('m', 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz'), ('35', 'results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz'), ('17.5', 'results_mcG12_cases/mcC_GX_blood_static_musb17.5_zg6000_cap15.npz')):
        o = np.load(mcfile(f), allow_pickle=True); n = (len(o['Z']) // 20) * 20; G[k] = (o['Z'][:n].reshape(-1, 20).mean(1), np.real(o['G'][:n, 0]).reshape(-1, 20).mean(1))
    for k, col in (('35', ORANGE), ('17.5', BLUE)): b.plot(G[k][0] / 1000, G[k][1] / G['m'][1], color=col, lw=2)
    b.set_ylabel(r'signal $G(Z_g,0)$: with backdrop / without'); b.set_ylim(0.9, 2.6); b.set_title('Signal', loc='left', fontsize=12.5)
    for x in (a, b): x.axhline(1, color=GREY, lw=0.7); x.axvline(2.0, color=GREY, lw=0.8, ls=':'); x.set_xlim(0, 5.9); x.set_xlabel(r'gate depth $Z_g$ (mm)'); x.grid(axis='y', color='#e6e6e6', lw=0.6)
    b.text(2.08, 2.45, 'far wall', color=GREY, fontsize=11)
    BD = (('pois_asblood', INK, 'nothing below'), ('pois_static17.5', BLUE, '17.5 /mm below'), ('pois_static', ORANGE, '35 /mm below (assumed)'))
    for j, (case, col, lab) in enumerate(BD):
        for ib, bl in enumerate((-50, 300, 1000)):
            f = np.load(f'results_cte/wide/fit_{case}_mc_off0_lam1_bdx_b{bl}.npz'); z = f['z']; e = 100 * (f['v_est'] - f['v_true']) / 5000.0
            q3 = np.median(e[(z > 1000) & (z < 1500)]); q4 = np.median(e[(z > 1500) & (z < 2000)]); x = ib + 0.2 * (j - 1)
            c.plot([x], [q3], 'o', ms=9, color=col, label=lab if ib == 0 else None); c.plot([x], [q4], 'o', ms=9, mfc='white', mec=col, mew=1.8); c.plot([x, x], [q3, q4], color=col, lw=1)
            print(f'  backdrop fit {case} below {bl}: near half {np.median(e[(z > 0) & (z < 500)]):+.2f} {np.median(e[(z > 500) & (z < 1000)]):+.2f}, far half {q3:+.2f} {q4:+.2f}')
    c.plot([], [], 'o', ms=8, color=GREY, label='1 - 1.5 mm'); c.plot([], [], 'o', ms=8, mfc='white', mec=GREY, mew=1.6, label='1.5 - 2 mm')
    c.axhspan(-2, 2, color=PALE, lw=0, zorder=0); c.axhline(0, color=GREY, lw=0.7); c.set_xticks([0, 1, 2]); c.set_xticklabels(['to the\nwall', 'wall\n+ 0.3 mm', 'wall\n+ 1 mm']); c.set_xlim(-0.5, 2.5); c.set_ylim(-16, 5)
    c.set_xlabel('deepest gate used in the fit'); c.set_ylabel(r'error of $v$ (% of $v_{max}$)'); c.legend(fontsize=9.5, loc='lower left', handletextpad=0.2, borderaxespad=0.2); c.set_title('Retrieved profile, far half', loc='left', fontsize=12.5); c.grid(axis='y', color='#e6e6e6', lw=0.6)
    save(fg, 'backdrop')



if __name__ == '__main__':
    for n in (sys.argv[1:] or list(FIGS)):
        print(n); FIGS[n]()
