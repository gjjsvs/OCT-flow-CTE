"""Single red cell in the thin-screen (Rytov / anomalous diffraction) approximation against the GK kernels of the runs.

Cell: Evans-Fung biconcave disc as in Karlsson et al. 2005 (IEEE TBME 52:13, doi 10.1109/TBME.2004.839634):
thickness D(r) = sqrt(1 - (r/R0)^2) [C0 + C2 (r/R0)^2 + C4 (r/R0)^4], R0 3.91, C0 0.81, C2 7.83, C4 -4.39 um
(94 um^3); n_cell 1.406 in plasma 1.345 (their values for 600-1000 nm; used unchanged at 1060 nm). Karlsson et al.
found the Rytov pattern accurate to about 30 deg against FDTD (face-on, 632.8 nm). Far field: |FT[exp(i phi) - 1]|^2,
phi = k0 (n_cell - n_plasma) x path length through the cell along the beam (z).

Orientations (the vessel and the flow along y, beam along z): face-on (symmetry axis along z); edge-on with the axis
along the flow (disc across the vessel, parachute-like); edge-on with the axis across (disc plane containing the flow);
random orientation with a +-10 % size spread (ensemble of |S|^2). Undeformed discs only: parachute and slipper shapes
in capillaries are cupped and folded.

Outputs: <out>.md (tables), <out>.png (phase function and screen correlation along the flow at 840 and 1060 nm).
GK fits over 0.75-15 deg (the angular range of Hammer et al. 1998) on log or on linear intensity, alpha on a grid.

    python results_retina/rbc_single_cell.py results_retina/rbc_single_cell
"""
import os, sys, math; sys.path.insert(0, os.getcwd())
import numpy as np
import scipy.fft as sfft
from scipy.optimize import minimize
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from phasefn import GK, _TH
from retina_kernel import gk_screen

out = sys.argv[1]
R0, C0, C2, C4 = 3.91, 0.81, 7.83, -4.39
N, dx = 2048, 0.1
_trapz = getattr(np, 'trapezoid', None) or getattr(np, 'trapz')
xp = (np.arange(-48, 48) + 0.5) * dx
zz = np.arange(-4.2, 4.2, 0.01) + 0.005
q = 2 * math.pi * np.fft.fftfreq(N, dx)
QX, QY = np.meshgrid(q, q, indexing='ij'); Q = np.sqrt(QX ** 2 + QY ** 2)
rw = np.minimum(np.arange(N), N - np.arange(N)) * dx
RHO = np.sqrt(rw[:, None] ** 2 + rw[None, :] ** 2)
ALPHAS = (0.49, 0.75, 1.0, 1.25, 1.5, 1.7, 2.0, 2.5, 3.0, 5.0)
FIT_EDGES = np.radians(np.arange(0.625, 15.2, 0.25))
PLOT_EDGES = np.radians(np.arange(0.0, 30.01, 0.25))
RB = np.arange(0, 8.0001, 0.05)


def thick(r):
    s = np.clip(r / R0, 0, 1)
    return np.where(r < R0, np.sqrt(1 - s ** 2) * (C0 + C2 * s ** 2 + C4 * s ** 4), 0.0)


def pathlen(a, scale=1.0):
    X, Y = np.meshgrid(xp, xp, indexing='ij')
    d = np.zeros_like(X)
    for z0 in np.array_split(zz, 20):
        P = np.stack(np.broadcast_arrays(X[..., None], Y[..., None], z0[None, None, :])) / scale
        w = a[0] * P[0] + a[1] * P[1] + a[2] * P[2]
        rp = np.sqrt(np.maximum(P[0] ** 2 + P[1] ** 2 + P[2] ** 2 - w ** 2, 0))
        d += ((np.abs(w) < thick(rp) / 2) & (rp < R0)).sum(-1) * 0.01 * scale
    return d


class Medium:
    def __init__(self, lam0, n1, n2):
        self.k0 = 2 * math.pi / lam0; self.dn = n1 - n2; self.k = self.k0 * n2
        self.ok = Q < self.k
        self.cth = np.sqrt(np.clip(1 - (Q / self.k) ** 2, 1e-12, None))
        self.TH = np.arcsin(np.clip(Q / self.k, 0, 1))

    def spec(self, a, scale=1.0):
        t = np.zeros((N, N), complex); i0 = N // 2 - 48
        t[i0:i0 + 96, i0:i0 + 96] = np.exp(1j * self.k0 * self.dn * pathlen(np.asarray(a, float), scale)) - 1
        return np.abs(sfft.fft2(t, workers=4)) ** 2

    def p_sr(self, S2):
        """|S|^2 normalised to a phase function per steradian (dOmega = d2q / (k^2 cos theta))."""
        dq = q[1] - q[0]
        return S2 / (np.where(self.ok, S2 / self.cth, 0).sum() * dq * dq / self.k ** 2)

    def radial(self, F, edges):
        th = self.TH[self.ok]; v = F[self.ok]; idx = np.digitize(th, edges)
        return np.array([v[idx == i].mean() if np.any(idx == i) else np.nan for i in range(1, len(edges))])

    def stats(self, S2):
        w = np.where(self.ok, S2 / self.cth, 0); tot = w.sum()
        fr = [w[self.TH < math.radians(c)].sum() / tot for c in (5, 10, 30)]
        B = np.real(sfft.ifft2(S2, workers=4)); B /= B[0, 0]
        i = np.round(RB / dx).astype(int)
        sel = RHO < RB[-1] + dx                       # ring average of b (empty rings skipped)
        ib = np.round(RHO[sel] / 0.05).astype(int)
        cnt = np.bincount(ib); sm = np.bincount(ib, B[sel]); v = cnt > 0
        bring = np.interp(RB, np.arange(len(cnt))[v] * 0.05, sm[v] / cnt[v])
        return dict(g=(w * self.cth).sum() / tot, f5=fr[0], f10=fr[1], f30=fr[2],
                    bx=B[i, 0], by=B[0, i], bring=bring)


def half(b):
    return float(np.interp(0.5, b[::-1], RB[::-1])) if b.min() < 0.5 else np.nan


def run(lam0, n1=1.406, n2=1.345, ensemble=True):
    M = Medium(lam0, n1, n2)
    S = {'face-on': M.spec([0, 0, 1]),
         'edge-on, axis along the flow': M.spec([0, 1, 0]),
         'edge-on, disc plane along the flow': M.spec([1, 0, 0])}
    if ensemble:
        bs = np.radians(np.arange(2.5, 90, 5.0)); wb = np.sin(bs); wb /= wb.sum()
        sc = np.array([0.85, 0.925, 1.0, 1.075, 1.15]); ws = np.exp(-0.5 * ((sc - 1) / 0.1) ** 2); ws /= ws.sum()
        Sr = np.zeros((N, N))
        for b_, w_ in zip(bs, wb):
            for s_, v_ in zip(sc, ws):
                Sr += w_ * v_ * M.spec([0, math.sin(b_), math.cos(b_)], s_)
        S['random orientation, size +-10 %'] = Sr
    return M, S


def gk_fit(M, S2):
    """Best alpha on a grid (gGK free) for log and linear residuals over 0.75-15 deg; rms errors per alpha."""
    pc = M.radial(S2, FIT_EDGES); pc = pc / pc[0]; lp = np.log(pc)
    thc = 0.5 * (FIT_EDGES[1:] + FIT_EDGES[:-1])
    res = {}
    for mode in ('log', 'lin'):
        errs = []
        for al in ALPHAS:
            def f(par):
                gg = 1 / (1 + math.exp(-par[0]))
                m = -(al + 1) * np.log(1 + gg * gg - 2 * gg * np.cos(thc))
                if mode == 'log':
                    r = lp - m; r -= r.mean(); return float(np.mean(r ** 2))
                mm = np.exp(m - m[0]); c = (mm * pc).sum() / (mm * mm).sum()
                return float(np.mean((pc - c * mm) ** 2))
            o = min((minimize(f, [x0], method='Nelder-Mead', options=dict(xatol=1e-8, fatol=1e-14)) for x0 in (0.0, 2.0, 4.0)),
                    key=lambda o: o.fun)
            gg = 1 / (1 + math.exp(-o.x[0]))
            errs.append((al, math.sqrt(o.fun), GK(al, gg).g))
        res[mode] = errs
    return res


o = open(out + '.md', 'w', encoding='utf-8')
o.write('# Single red cell against the GK kernels (thin-screen / Rytov approximation)\n\nProduced by rbc_single_cell.py '
        '(8 Dec 2026). Evans-Fung cell of Karlsson et al. 2005 (94 um^3), n_cell 1.406 in plasma 1.345 unless stated. '
        'g = mean cosine of the computed pattern (sin theta < 1); within 5/10/30 deg = share of the scattered power; '
        'b_half = distance at which the cell\'s screen correlation b (normalised autocorrelation of exp(i phi) - 1) falls '
        'to 0.5, along the flow (y) and across (x). GK rows: the kernels of the retina runs (g 0.98, cut 30 deg, '
        'retina_kernel.gk_screen with the runs\' tissue index 1.38).\n\n')

# checks
rr = np.linspace(0, R0, 20001)
o.write(f'## Checks\n\n- Cell volume {_trapz(2 * math.pi * rr * thick(rr), rr):.1f} um^3 (Karlsson et al.: 94).\n')
M, S = run(0.6328, ensemble=False)
th = M.TH[M.ok]; w = (S['face-on'] / M.cth)[M.ok]; e = np.radians(np.arange(0, 21, 1.0))
P = np.array([w[(th >= e[i]) & (th < e[i + 1])].sum() for i in range(20)]); P /= w.sum()
o.write('- Face-on, 632.8 nm, share of the scattered power per 1-deg bin from 0 to 20 deg: '
        + ' '.join(f'{v:.3f}' for v in P) + '. Karlsson et al. Fig. 5 (FDTD and DDA, same cell): main lobe at 1-3 deg, '
        'zero near 4.5-5 deg, second lobe at 6-7 deg from the two thick rims, little beyond 10 deg. The thin screen has '
        'the same structure; its minimum and second lobe sit up to about 0.5 deg closer in (1-deg bins against samples '
        'of a density).\n\n')
print('checks done', flush=True)

# GK fits under Hammer et al. 1998 conditions (577 nm, cells in buffer n 1.33, n_cell 1.40) and in plasma
fits = {}
M, S = run(0.577, 1.40, 1.33)
fits['577 nm, buffer 1.33 (Hammer et al. 1998)'] = {kk: gk_fit(M, S[kk]) for kk in ('face-on', 'random orientation, size +-10 %')}
print('577 done', flush=True)

PLOT = {}
for lam in (0.84, 1.06):
    M, S = run(lam)
    ST = {kk: M.stats(v) for kk, v in S.items()}
    fits[f'{lam * 1e3:.0f} nm, plasma 1.345'] = {kk: gk_fit(M, S[kk]) for kk in ('face-on', 'random orientation, size +-10 %')}
    kt = 2 * math.pi * 1.38 / lam
    GKr = {al: gk_screen(al, 0.98, kt, 30.0) for al in (0.49, 1.7)}
    o.write(f'## {lam * 1e3:.0f} nm\n\n| case | g | within 5 deg | within 10 deg | within 30 deg | b_half along the flow (um) | '
            'b_half across (um) |\n|---|---|---|---|---|---|---|\n')
    for kk, s in ST.items():
        if kk.startswith('random') or kk == 'face-on':
            hy = hx = half(s['bring'])
        else:
            hy, hx = half(s['by']), half(s['bx'])
        o.write(f"| cell, {kk} | {s['g']:.4f} | {s['f5']:.3f} | {s['f10']:.3f} | {s['f30']:.3f} | {hy:.2f} | {hx:.2f} |\n")
    for al, G in GKr.items():
        pf = G['pf']; ww = pf.pdf(_TH) * np.sin(_TH); tot = _trapz(ww, _TH)
        fr = [_trapz(ww[_TH <= math.radians(c)], _TH[_TH <= math.radians(c)]) / tot for c in (5, 10, 30)]
        h = float(np.interp(0.5, G['b'][::-1], G['rho'][::-1]))
        o.write(f'| GK alpha {al:g} (runs) | {pf.g:.4f} | {fr[0]:.3f} | {fr[1]:.3f} | {fr[2]:.3f} | {h:.2f} | {h:.2f} |\n')
    o.write('\n')
    PLOT[lam] = (M, S, ST, GKr)
    print(f'{lam} done', flush=True)

o.write('## GK fits over 0.75-15 deg\n\nBest alpha on the grid ' + ', '.join(f'{a:g}' for a in ALPHAS) +
        ' (gGK free for each alpha); rms error of the fit (log: of ln p; lin: of p relative to its 0.75 deg value) at '
        'selected alpha, and the mean cosine of the best fit. A fit on linear intensity is dominated by the forward core, '
        'one on log intensity by the tail. A single face-on cell has diffraction zeros in this range, so its log fits '
        '(errors near 1) carry no information on alpha.\n\n| conditions | orientation | weighting | best alpha | its mean cosine | '
        'err 0.49 | err 1.0 | err 1.5 | err 1.7 | err 2.5 |\n|---|---|---|---|---|---|---|---|---|---|\n')
for cond, F in fits.items():
    for kk, R in F.items():
        for mode, errs in R.items():
            ib = int(np.argmin([e_[1] for e_ in errs])); d = {e_[0]: e_[1] for e_ in errs}
            best = f'{errs[ib][0]:g}' + (' (edge of grid)' if ib == len(errs) - 1 else '')
            o.write(f'| {cond} | {kk} | {mode} | {best} | {errs[ib][2]:.4f} | {d[0.49]:.3f} | {d[1.0]:.3f} | '
                    f'{d[1.5]:.3f} | {d[1.7]:.3f} | {d[2.5]:.3f} |\n')
o.close()

# figure
COL = {'face-on': '#f2a600', 'edge-on, axis along the flow': '#ee7fac', 'edge-on, disc plane along the flow': '#008a17',
       'random orientation, size +-10 %': '#6a4ce2', 1.7: '#f47230', 0.49: '#00b894'}
fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
thp = np.degrees(0.5 * (PLOT_EDGES[1:] + PLOT_EDGES[:-1]))
for row, lam in enumerate((0.84, 1.06)):
    M, S, ST, GKr = PLOT[lam]
    for kk, S2 in S.items():
        ax[row, 0].plot(thp, M.radial(M.p_sr(S2), PLOT_EDGES), color=COL[kk], lw=2, label=f'cell, {kk}')
        s = ST[kk]
        b = s['bring'] if (kk == 'face-on' or kk.startswith('random')) else s['by']
        ax[row, 1].plot(RB, b, color=COL[kk], lw=2)
    for al, G in GKr.items():
        pf = G['pf']; norm = 2 * math.pi * _trapz(pf.pdf(_TH) * np.sin(_TH), _TH)
        ax[row, 0].plot(thp, pf.pdf(np.radians(thp)) / norm, '--', color=COL[al], lw=1.5, label=f'GK alpha {al:g}, g 0.98 (runs)')
        ax[row, 1].plot(G['rho'], G['b'], '--', color=COL[al], lw=1.5)
    ax[row, 0].set_yscale('log'); ax[row, 0].set_ylim(1e-3, 3e3); ax[row, 0].set_xlim(0, 30)
    ax[row, 1].set_xlim(0, 8); ax[row, 1].set_ylim(-0.15, 1.02); ax[row, 1].axhline(0.5, color='0.75', lw=0.8, zorder=0)
    ax[row, 0].set_title(f'({"ac"[row]}) {lam * 1e3:.0f} nm: phase function', loc='left', fontsize=10)
    ax[row, 1].set_title(f'({"bd"[row]}) {lam * 1e3:.0f} nm: screen correlation along the flow', loc='left', fontsize=10)
    ax[row, 0].set_xlabel('scattering angle (deg)'); ax[row, 0].set_ylabel('p per steradian')
    ax[row, 1].set_xlabel('displacement along the flow (um)'); ax[row, 1].set_ylabel('b')
for a_ in ax.flat:
    a_.grid(alpha=0.3, lw=0.5)
    for s_ in ('top', 'right'):
        a_.spines[s_].set_visible(False)
hd, lb = ax[0, 0].get_legend_handles_labels()
fig.legend(hd, lb, fontsize=8, frameon=False, loc='lower center', ncol=3)
fig.suptitle('Single red cell (Evans-Fung disc, thin-screen approximation, in plasma) against the GK kernels of the runs',
             fontsize=10, x=0.01, ha='left')
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig(out + '.png', dpi=150)
print('saved', out + '.md', out + '.png')
