"""
Full-structure-function EHF (Markov second-moment) model of the OCT decorrelation in transverse
shear flow, compared with the quadratic-structure-function approximation and the split-step runs.

Geometry and parameters are identical to splitstep_gpu.py (2D, paraxial, thin Gaussian screens
with <phi^2> = mus dz and correlation b(rho) = exp(-rho^2/rho0^2), screen l at z_l = (l+1/2) dz moving
with v(z_l); backscattering plane j at Z = (j+1) dz moving with v(z_j)).

  Gamma(x1,x2;Z,tau) = <U(x1,t) U*(x2,t+tau)>
     = (k/2piZ) Int dxi1 dxi2 U0(xi1) U0*(xi2) exp{ik[(x1-xi1)^2 - (x2-xi2)^2]/2Z}
                 * exp{ -mus dz Sum_l [1 - b(rho_l)] }
  rho_l = xid (1 - z_l/Z) + xd z_l/Z + v_l tau,   xid = xi1 - xi2,  xd = x1 - x2 = -v(Z) tau
  full:       1 - b(rho) = 1 - exp(-rho^2/rho0^2)  (keeps the ballistic floor exp(-mus Z))
  quadratic:  1 - b(rho) ~ rho^2/rho0^2

For Gaussian screens and paraxial propagation this second moment is exact (the MCF equation is first
order along straight characteristics), so 'full' should reproduce the independent-screen runs
(pair = indep) to within Monte Carlo noise. Independent in/out paths, uniform scatterers:
  C(tau) = Int dxc Gamma(xc, xd)^2 = (k/2piZ) Int dxi W(xi) W(2 xd - xi)
  W(xi)  = exp[-gam xi^2/4 - (s xi - u)^2/(4 gam)] exp{-mus dz Sum_l [1 - b(rho_l(xi))]}
  U0 = exp(i k c x^2/2) (unit power), gam = k Im c, kap = k Re c, s = kap + k/Z, u = k xd/Z

--focus sim  : the beam actually launched by splitstep_gpu.py, U0 = exp(-i k x^2/(2 q0)), q0 = -zf + i zR.
               With that propagator sign convention this beam DIVERGES from a virtual waist at z = -zf.
--focus true : beam converging to a waist w0 at z = +zf (what was intended).

Usage:  python ehf_model.py [base] [--mus 1 2.5 5 10] [--focus sim|true] [--every 1] [--cpu]
Output: results_ehf/ehf_vs_splitstep_<focus>.png, ehf_g1_curves_<focus>.png, SUMMARY_ehf_<focus>.md,
        ehf_mus<m>_<focus>.npz
"""
import sys, os, json, math, argparse, time, warnings
import numpy as np
warnings.filterwarnings('ignore')

p = argparse.ArgumentParser()
p.add_argument('base', nargs='?', default='.')
p.add_argument('--mus', type=float, nargs='+', default=[1.0, 2.5, 5.0, 10.0], help='1/mm')
p.add_argument('--g', type=float, default=0.98)
p.add_argument('--focus', choices=['sim', 'true'], default='sim')
p.add_argument('--every', type=int, default=1, help='compute every n-th depth layer')
p.add_argument('--cpu', action='store_true')
a = p.parse_args()

xp = np
if not a.cpu:
    try:
        import cupy as cp
        cp.zeros(4).sum()
        xp = cp
    except Exception as e:
        print('CuPy unavailable, using NumPy:', e)
GPU = xp is not np

base = a.base
out = os.path.join(base, 'results_ehf'); os.makedirs(out, exist_ok=True)
P = dict(dz=10.0, Dch=2000.0, vmax=5e3, w0=30.0, zf=1000.0, ntau=26, taumin=2e-6, taumax=2e-2, Lx=4096.0)
ra = os.path.join(base, 'results', 'run_args.json')
if os.path.exists(ra):
    J = json.load(open(ra)); P.update({kk: J[kk] for kk in P if kk in J})

lam0, nidx = 1.31, 1.326
k = 2 * math.pi * nidx / lam0
rho0 = 2 / (k * math.sqrt(2 * (1 - a.g)))
w0, zf = P['w0'], P['zf']
zR = math.pi * w0 ** 2 * nidx / lam0
if a.focus == 'sim':
    c = 1 / (zf - 1j * zR); zw = -zf          # = -1/q0 with q0 = -zf + i zR (as in splitstep_gpu.py)
else:
    c = -1 / (zf + 1j * zR); zw = zf          # converging to a waist at z = +zf
gam, kap = k * c.imag, k * c.real
dz = P['dz']; nz = int(round(P['Dch'] / dz))
zc = (np.arange(nz) + 0.5) * dz
vz = P['vmax'] * (1 - (2 * zc / P['Dch'] - 1) ** 2)
Zb = (np.arange(nz) + 1) * dz
taus = np.concatenate([[0], np.logspace(np.log10(P['taumin']), np.log10(P['taumax']), int(P['ntau']))])
ZC, VZ = xp.asarray(zc), xp.asarray(vz)
MMAX = 60000
nclip = [0]


def wz(Z):
    return w0 * math.sqrt(1 + ((Z - zw) / zR) ** 2)


def corr_curve(mus_um, j):
    """C(tau) = <|U|^4>-type correlation per unit scatterer density, full and quadratic SF."""
    Z = Zb[j]
    zl = ZC[:j + 1][:, None]; vl = VZ[:j + 1][:, None]
    s = kap + k / Z
    a2 = (gam ** 2 + s ** 2) / (4 * gam); sig = 1 / math.sqrt(a2)
    tw = rho0 * min(1.0, math.sqrt(3 / max(mus_um * Z, 1e-12)))
    dxi = min(sig, tw) / 12
    Cf = np.zeros(len(taus)); Cq = np.zeros(len(taus))
    for it, tau in enumerate(taus):
        xd = -vz[j] * tau; u = k * xd / Z
        xis = s * u / (gam ** 2 + s ** 2); off = abs(xis - xd)
        if off > 9 * sig:
            continue
        M = int(math.ceil((off + 9 * sig) / dxi))
        if M > MMAX:
            M = MMAX; nclip[0] += 1
        xi = xd + xp.arange(-M, M + 1, dtype=xp.float64) * dxi
        env = -gam * xi ** 2 / 4 - (s * xi - u) ** 2 / (4 * gam)
        if mus_um > 0:
            rho = xi[None, :] * (1 - zl / Z) + (xd * zl / Z + vl * tau)
            q = (rho / rho0) ** 2
            Ef = mus_um * dz * (1 - xp.exp(-q)).sum(axis=0)
            Eq = mus_um * dz * q.sum(axis=0)
        else:
            Ef = Eq = 0.0
        Wf = xp.exp(env - Ef); Wq = xp.exp(env - Eq)
        Cf[it] = float((Wf * Wf[::-1]).sum()) * dxi * k / (2 * math.pi * Z)
        Cq[it] = float((Wq * Wq[::-1]).sum()) * dxi * k / (2 * math.pi * Z)
    return Cf, Cq


def rate(G, t):
    r = np.full(len(G), np.nan)
    for j, gg in enumerate(G):
        if not np.all(np.isfinite(gg)):
            continue
        i = np.where(gg < np.exp(-1))[0]
        if len(i) == 0 or i[0] == 0:
            continue
        i = i[0]
        y1 = np.log(-np.log(min(gg[i - 1], 0.999))); y2 = np.log(-np.log(max(gg[i], 1e-300)))
        x1, x2 = np.log(t[i - 1]), np.log(t[i])
        r[j] = 1 / np.exp(x1 + (0 - y1) * (x2 - x1) / (y2 - y1)) if y2 != y1 else 1 / t[i]
    return r


# ---------- self-test: free beam (mus = 0) ----------
L = [f'# EHF model (full vs quadratic structure function) vs split-step, focus = {a.focus}', '',
     f'k = {k:.4f}/um, rho0 = {rho0:.3f} um, w0 = {w0:g} um, zR = {zR:.0f} um, beam waist at z = {zw:+.0f} um; '
     f'w(0) = {wz(0):.1f}, w(1 mm) = {wz(1000):.1f}, w(2 mm) = {wz(2000):.1f} um; GPU = {GPU}', '',
     '## Self-test (mus = 0): expect both ratios = 1', '']
for j in [0, 9, 49, 99, nz - 1]:
    if j >= nz: continue
    Cf, _ = corr_curve(0.0, j)
    Pth = 1 / (math.sqrt(math.pi) * wz(Zb[j]))
    rr = rate((Cf / Cf[0])[None, :], taus)[0]
    L.append(f'- Z = {Zb[j]:.0f} um: power / (1/(sqrt(pi) w(Z))) = {Cf[0] / Pth:.4f};  rate / (v/w0) = {rr / (vz[j] / w0):.4f}')
print('\n'.join(L), flush=True)


# ---------- model runs ----------
js = list(range(0, nz, max(1, a.every)))
if js[-1] != nz - 1: js.append(nz - 1)
res = {}
for m in a.mus:
    t0 = time.time()
    Cf = np.full((nz, len(taus)), np.nan); Cq = np.full((nz, len(taus)), np.nan)
    for jj, j in enumerate(js):
        Cf[j], Cq[j] = corr_curve(m * 1e-3, j)
        if jj % 40 == 0:
            print(f'mus = {m:g}: layer {j + 1}/{nz}  {time.time() - t0:.0f} s', flush=True)
    Gf = Cf / Cf[:, :1]; Gq = Cq / Cq[:, :1]
    R = dict(Cf=Cf, Cq=Cq, Gf=Gf, Gq=Gq, rf=rate(Gf, taus), rq=rate(Gq, taus))
    res[m] = R
    np.savez(os.path.join(out, f'ehf_mus{m:g}_{a.focus}.npz'), taus=taus, Zb=Zb, zc=zc, vz=vz, C_full=Cf, C_quad=Cq,
             rate_full=R['rf'], rate_quad=R['rq'], mus=m, g=a.g, rho0=rho0, focus=a.focus)
    print(f'mus = {m:g} done in {time.time() - t0:.0f} s', flush=True)
if nclip[0]:
    print(f'warning: integration grid clipped {nclip[0]} times (MMAX = {MMAX})')


# ---------- split-step runs ----------
def load(path):
    if not os.path.exists(path): return None
    z = np.load(path, allow_pickle=True); fl = z.files
    N = int(z['N']) if 'N' in fl else 8192
    dx = float(z['dx']) if 'dx' in fl else P['Lx'] / N
    G = np.abs(z['acc'] / z['p0'][:, None])
    return dict(G=G, r=rate(G, z['taus']), pw=z['p0'] / (int(z['nreal']) * 2 * dx), N=N, taus=z['taus'])


sims = {}
for m in a.mus:
    sims[m] = dict(indep=load(os.path.join(base, 'results', f'mus{m:g}_indep_nk1.npz')),
                   corr=load(os.path.join(base, 'results', f'mus{m:g}_corr_nk1.npz')),
                   corr16=load(os.path.join(base, 'results_thcut', f'mus{m:g}_corr_nk1_th0_N16384.npz')))
    for kk, v in sims[m].items():
        if v is not None and len(v['r']) != nz:
            print(f'warning: mus={m:g} {kk}: {len(v["r"])} layers vs {nz} in model; ignored'); sims[m][kk] = None
    if a.focus == 'true':
        print('note: --focus true differs from the beam used in the split-step runs; ratios are not like-for-like')

# ---------- figures ----------
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
B4 = 0.4 / (2 * (1 - a.g))
BANDS = [(0, 0.09, 'single'), (0.09, 0.3, 'weak'), (0.3, 2.5, 'gap'), (2.5, B4, 'EHF small-angle'), (B4, 1e9, 'transport')]
SHC = ['#d8ecd8', '#e6f0dc', '#f4e6d0', '#dde6f4', '#ecdcec']
Zmm = Zb / 1000


def shade(ax, m):
    for (lo, hi, lab), col in zip(BANDS, SHC):
        x0, x1 = lo / m, min(hi / m, Zmm[-1])
        if x1 > x0: ax.axvspan(max(x0, 0), x1, color=col, zorder=0, lw=0)


nc = len(a.mus)
fig, ax = plt.subplots(3, nc, figsize=(4.7 * nc, 11.5), squeeze=False)
for ci, m in enumerate(a.mus):
    R, S = res[m], sims[m]; si, sc, s16 = S['indep'], S['corr'], S['corr16']
    A0, A1, A2 = ax[0, ci], ax[1, ci], ax[2, ci]
    for A in (A0, A1, A2):
        shade(A, m); A.set_xlim(0, Zmm[-1])
        sx = A.secondary_xaxis('top', functions=(lambda x, m=m: x * m, lambda x, m=m: x / m))
        sx.set_xlabel('µs z', fontsize=8); sx.tick_params(labelsize=7)
    A0.semilogy(Zmm, vz / w0, color='0.55', lw=1, label='v/w₀ (ballistic transit)')
    if si: A0.semilogy(Zmm, si['r'], 'C0-', lw=1.8, label='split-step, independent screens')
    if sc: A0.semilogy(Zmm, sc['r'], 'C3-', lw=1, label='split-step, shared screens')
    if s16: A0.semilogy(Zmm, s16['r'], 'C3:', lw=1, label='shared, N=16384')
    A0.semilogy(Zmm, R['rf'], 'k--', lw=1.4, label='EHF, full structure function')
    A0.semilogy(Zmm, R['rq'], 'C1-.', lw=1.4, label='EHF, quadratic')
    A0.set_title(f'µs = {m:g} /mm, g = {a.g:g}  (beam: {a.focus})', fontsize=10)
    A0.set_ylabel('1/τ_c (1/s)'); A0.set_ylim(30, None)
    A1.axhspan(0.95, 1.05, color='0.8', zorder=1, lw=0)
    A1.axhline(1, color='0.4', lw=0.8)
    if si:
        A1.semilogy(Zmm, R['rf'] / si['r'], 'k--', lw=1.4, label='full / split-step indep')
        A1.semilogy(Zmm, R['rq'] / si['r'], 'C1-.', lw=1.4, label='quadratic / split-step indep')
        if sc: A1.semilogy(Zmm, sc['r'] / si['r'], 'C3-', lw=1, label='split-step shared / indep')
    A1.set_ylim(0.3, 30); A1.set_ylabel('rate ratio')
    if si: A2.semilogy(Zmm, si['pw'], 'C0-', lw=1.8, label='split-step indep')
    if sc: A2.semilogy(Zmm, sc['pw'], 'C3-', lw=1, label='split-step shared')
    A2.semilogy(Zmm, R['Cf'][:, 0], 'k--', lw=1.4, label='EHF full')
    A2.semilogy(Zmm, R['Cq'][:, 0], 'C1-.', lw=1.4, label='EHF quadratic')
    A2.semilogy(Zmm, np.exp(-2 * m * 1e-3 * Zb) / (np.sqrt(np.pi) * np.array([wz(Z) for Z in Zb])), color='0.55', lw=1,
                label='ballistic e^{−2µs z}/(√π w)')
    A2.set_ylabel('signal power per scatterer density'); A2.set_xlabel('depth z (mm)')
    if ci == 0:
        for A in (A0, A1, A2): A.legend(fontsize=6.5, loc='best')
fig.suptitle('Full vs quadratic structure function in the EHF/Markov second moment; shading: single | weak | gap | EHF | transport',
             fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(out, f'ehf_vs_splitstep_{a.focus}.png'), dpi=130)

fig2, bx = plt.subplots(1, nc, figsize=(4.7 * nc, 4.3), squeeze=False)
for ci, m in enumerate(a.mus):
    R, si = res[m], sims[m]['indep']; B = bx[0, ci]
    for dd, col in zip([0.05, 0.3, 1.0, 1.8], ['C0', 'C1', 'C2', 'C3']):
        j = js[int(np.argmin(np.abs(Zb[js] / 1000 - dd)))]
        if si: B.semilogx(taus[1:], si['G'][j, 1:], 'o', color=col, ms=3.5, mfc='none')
        B.semilogx(taus[1:], R['Gf'][j, 1:], '-', color=col, lw=1.3, label=f'z = {Zb[j] / 1000:.2f} mm')
        B.semilogx(taus[1:], R['Gq'][j, 1:], ':', color=col, lw=1.5)
    B.axhline(np.exp(-1), color='0.5', lw=0.7, ls='--')
    B.set_ylim(0, 1.05); B.set_xlabel('τ (s)'); B.set_title(f'µs = {m:g} /mm', fontsize=10)
    if ci == 0: B.set_ylabel('|g(τ)|  (o split-step indep, — full, ··· quadratic)'); B.legend(fontsize=7)
fig2.tight_layout(); fig2.savefig(os.path.join(out, f'ehf_g1_curves_{a.focus}.png'), dpi=130)

# ---------- summary ----------
L += ['', '## Rate ratios, median over depth layers per regime band (n layers)', '',
      f'Bands in mus z: single < 0.09, weak < 0.3, gap 0.3-2.5, EHF 2.5-{B4:.1f}, transport > {B4:.1f}. '
      'Note: results/ mus = 10 (N = 8192) is affected by aliasing beyond mus z ~ 10.', '',
      '| mus | series | ' + ' | '.join(b[2] for b in BANDS) + ' |', '|---|---|' + '---|' * len(BANDS)]
for m in a.mus:
    R, S = res[m], sims[m]; si, sc = S['indep'], S['corr']
    ser = []
    if si:
        ser += [('full / sim indep', R['rf'] / si['r']), ('quadratic / sim indep', R['rq'] / si['r']),
                ('power full / sim indep', R['Cf'][:, 0] / si['pw'])]
        if sc: ser += [('sim shared / sim indep', sc['r'] / si['r'])]
    ser += [('quadratic / full', R['rq'] / R['rf'])]
    if sc: ser += [('full / sim shared', R['rf'] / sc['r'])]
    mz = m * 1e-3 * Zb
    for nm, v in ser:
        cells = []
        for lo, hi, _ in BANDS:
            sel = (mz >= lo) & (mz < hi) & np.isfinite(v)
            cells.append(f'{np.median(v[sel]):.3f} ({sel.sum()})' if sel.sum() else '-')
        L.append(f'| {m:g} | {nm} | ' + ' | '.join(cells) + ' |')
L += ['', '## Rates at selected depths (1/s)', '', '| mus | z (mm) | sim indep | sim shared | EHF full | EHF quadratic | v/w0 |',
      '|---|---|---|---|---|---|---|']
for m in a.mus:
    R, S = res[m], sims[m]
    for dd in [0.05, 0.1, 0.3, 0.5, 1.0, 1.5, 1.9]:
        j = js[int(np.argmin(np.abs(Zb[js] / 1000 - dd)))]
        f = lambda d, key='r': f'{d[key][j]:.0f}' if d is not None and np.isfinite(d[key][j]) else '-'
        L.append(f'| {m:g} | {Zb[j] / 1000:.2f} | {f(S["indep"])} | {f(S["corr"])} | {R["rf"][j]:.0f} | {R["rq"][j]:.0f} | {vz[j] / w0:.0f} |')
open(os.path.join(out, f'SUMMARY_ehf_{a.focus}.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('\n'.join(L[L.index('## Rate ratios, median over depth layers per regime band (n layers)'):]))
print('wrote', out)
