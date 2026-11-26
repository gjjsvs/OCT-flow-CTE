"""Diagnose the deep mus=10 mismatch / jump near z = 1.63 mm (split-step vs exact EHF second moment).

Uses existing files only (run ehf_model.py first):
  results/mus10_indep_nk1.npz, results/mus10_corr_nk1.npz, results_thcut/mus10_corr_nk1_th0_N16384.npz,
  results_ehf/ehf_mus10_sim.npz
Checks
  1. is the jump in g(tau) itself, or only in the extracted 1/e rate (shoulder in g near 1/e)?
  2. depth profiles of sim/model rate and power, layer by layer
  3. model mean-intensity profile I(x, z): fraction of power (and of the signal weight I^2) beyond the
     split-step absorber edge |x| = 0.8 Lx/2, i.e. light the simulation removes but the model keeps
Usage: python ehf_diag.py [base] [mus]   -> results_ehf/diag_mus<m>_*.png, DIAG_mus<m>.md
"""
import os, sys, json, math
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

base = sys.argv[1] if len(sys.argv) > 1 else '.'
m = float(sys.argv[2]) if len(sys.argv) > 2 else 10.0
out = os.path.join(base, 'results_ehf')
P = dict(dz=10.0, Dch=2000.0, vmax=5e3, w0=30.0, zf=1000.0, Lx=4096.0)
ra = os.path.join(base, 'results', 'run_args.json')
if os.path.exists(ra):
    J = json.load(open(ra)); P.update({kk: J[kk] for kk in P if kk in J})
Xabs = 0.8 * P['Lx'] / 2


def rate_idx(G, t):
    r = np.full(len(G), np.nan); ic = np.full(len(G), -1)
    for j, gg in enumerate(G):
        if not np.all(np.isfinite(gg)): continue
        i = np.where(gg < np.exp(-1))[0]
        if len(i) == 0 or i[0] == 0: continue
        i = i[0]; ic[j] = i
        y1 = np.log(-np.log(min(gg[i - 1], 0.999))); y2 = np.log(-np.log(max(gg[i], 1e-300)))
        x1, x2 = np.log(t[i - 1]), np.log(t[i])
        r[j] = 1 / np.exp(x1 + (0 - y1) * (x2 - x1) / (y2 - y1)) if y2 != y1 else 1 / t[i]
    return r, ic


def ld_sim(path):
    if not os.path.exists(path): print('missing', path); return None
    z = np.load(path, allow_pickle=True); fl = z.files
    N = int(z['N']) if 'N' in fl else 8192; dx = float(z['dx']) if 'dx' in fl else P['Lx'] / N
    G = np.abs(z['acc'] / z['p0'][:, None]); r, ic = rate_idx(G, z['taus'])
    return dict(G=G, r=r, ic=ic, pw=z['p0'] / (int(z['nreal']) * 2 * dx), taus=z['taus'], nreal=int(z['nreal']))


S = {'indep N8192': ld_sim(os.path.join(base, 'results', f'mus{m:g}_indep_nk1.npz')),
     'shared N8192': ld_sim(os.path.join(base, 'results', f'mus{m:g}_corr_nk1.npz')),
     'shared N16384': ld_sim(os.path.join(base, 'results_thcut', f'mus{m:g}_corr_nk1_th0_N16384.npz'))}
S = {kk: v for kk, v in S.items() if v is not None}
E = np.load(os.path.join(out, f'ehf_mus{m:g}_sim.npz'), allow_pickle=True)
taus, Zb, vz = E['taus'], E['Zb'], E['vz']
Gf = E['C_full'] / E['C_full'][:, :1]; Gq = E['C_quad'] / E['C_quad'][:, :1]
rf, icf = rate_idx(Gf, taus); rq, _ = rate_idx(Gq, taus)
pwf = E['C_full'][:, 0]
Zmm = Zb / 1000
sty = {'indep N8192': ('C0', 'o'), 'shared N8192': ('C3', 's'), 'shared N16384': ('C2', '^')}

# ---------- model mean-intensity profile I(x) at tau = 0 ----------
lam0, nidx = 1.31, 1.326
k = 2 * math.pi * nidx / lam0; g = float(E['g']); rho0 = 2 / (k * math.sqrt(2 * (1 - g)))
w0, zf = P['w0'], P['zf']; zR = math.pi * w0 ** 2 * nidx / lam0
c = 1 / (zf - 1j * zR); gam, kap = k * c.imag, k * c.real
dz = P['dz']; zc = E['zc']; mus_um = m * 1e-3


def intensity_profile(j, xg):
    Z = Zb[j]; zl = zc[:j + 1][:, None]
    s = kap + k / Z; sig = 1 / math.sqrt((gam ** 2 + s ** 2) / (4 * gam))
    tw = rho0 * min(1.0, math.sqrt(3 / max(mus_um * Z, 1e-12))); dxi = min(sig, tw) / 12
    M = int(math.ceil(9 * sig / dxi)); xi = np.arange(-M, M + 1) * dxi
    env = -gam * xi ** 2 / 4 - (s * xi) ** 2 / (4 * gam)
    E_ = mus_um * dz * (1 - np.exp(-((xi[None, :] * (1 - zl / Z)) / rho0) ** 2)).sum(axis=0)
    W = np.exp(env - E_)
    I = np.zeros(len(xg))
    for a0 in range(0, len(xg), 400):
        xx = xg[a0:a0 + 400]
        I[a0:a0 + 400] = (W[None, :] * np.cos(k * xx[:, None] * xi[None, :] / Z)).sum(axis=1) * dxi * k / (2 * math.pi * Z)
    return I


xg = np.arange(0, 6000.0, 2.0)
prof = {}
L = [f'# Diagnostic, mus = {m:g} /mm (beam as in split-step)', '',
     f'absorber edge |x| = {Xabs:.0f} um (Lx = {P["Lx"]:g} um)', '',
     '## Model mean intensity beyond the absorber edge (tau = 0)', '',
     '| z (mm) | int I dx (expect 1) | power fraction |x|>edge | signal-weight fraction (I^2) |x|>edge | rms x (um) |',
     '|---|---|---|---|---|']
for dd in [1.0, 1.4, 1.6, 1.63, 1.7, 1.9, 2.0]:
    j = int(np.argmin(np.abs(Zmm - dd))); I = intensity_profile(j, xg); prof[Zb[j]] = I
    tot = 2 * I.sum() * 2.0 - I[0] * 2.0; out_ = 2 * I[xg > Xabs].sum() * 2.0
    tot2 = 2 * (I ** 2).sum() * 2.0; out2 = 2 * (I[xg > Xabs] ** 2).sum() * 2.0
    xr = math.sqrt(max(2 * (I * xg ** 2).sum() * 2.0 / tot, 0))
    L.append(f'| {Zmm[j]:.2f} | {tot:.4f} | {out_ / tot:.2e} | {out2 / tot2:.2e} | {xr:.0f} |')
    print(L[-1], flush=True)

# ---------- figures ----------
fig, ax = plt.subplots(2, 3, figsize=(17, 9.5)); ax = ax.ravel()
sel = Zmm >= 0.8
for nm, d in S.items():
    col, mk = sty[nm]
    ax[0].semilogy(Zmm[sel], d['r'][sel], mk + '-', color=col, ms=3, lw=0.8, mfc='none', label=f'split-step {nm}')
    ax[1].plot(Zmm[sel], d['r'][sel] / rf[sel], mk + '-', color=col, ms=3, lw=0.8, mfc='none', label=nm)
    ax[2].plot(Zmm[sel], d['pw'][sel] / pwf[sel], mk + '-', color=col, ms=3, lw=0.8, mfc='none', label=nm)
ax[0].semilogy(Zmm[sel], rf[sel], 'k.-', ms=3, lw=1, label='EHF full (exact 2nd moment)')
ax[0].semilogy(Zmm[sel], rq[sel], 'C1-.', lw=1, label='EHF quadratic')
for A in ax[:3]:
    A.axvline(1.63, color='0.5', lw=0.7, ls=':'); A.set_xlabel('z (mm)')
ax[0].set_ylabel('1/tau_c (1/s)'); ax[0].set_title(f'A  rate, mus = {m:g} (markers = layers)'); ax[0].legend(fontsize=7)
ax[1].axhline(1, color='0.4', lw=0.8); ax[1].set_ylabel('sim rate / EHF full'); ax[1].set_title('B  rate ratio'); ax[1].legend(fontsize=7)
ax[2].axhline(1, color='0.4', lw=0.8); ax[2].set_ylabel('sim power / EHF full'); ax[2].set_title('C  power ratio'); ax[2].legend(fontsize=7)
# D: g at fixed lags vs depth (does g itself jump?)
lagi = [int(np.argmin(np.abs(taus - t))) for t in [5e-5, 1e-4, 2e-4, 4e-4]]
for li, col in zip(lagi, ['C0', 'C1', 'C2', 'C3']):
    ax[3].plot(Zmm[sel], Gf[sel, li], '-', color=col, lw=1.2, label=f'EHF, tau = {taus[li] * 1e6:.0f} us')
    if 'shared N16384' in S: ax[3].plot(Zmm[sel], S['shared N16384']['G'][sel, li], '^', color=col, ms=3, mfc='none')
    if 'indep N8192' in S: ax[3].plot(Zmm[sel], S['indep N8192']['G'][sel, li], 'o', color=col, ms=2.5, mfc='none')
ax[3].axhline(np.exp(-1), color='0.5', lw=0.7, ls='--'); ax[3].axvline(1.63, color='0.5', lw=0.7, ls=':')
ax[3].set_xlabel('z (mm)'); ax[3].set_ylabel('|g| at fixed lag'); ax[3].set_ylim(0, 1)
ax[3].set_title('D  |g| at fixed lags (line EHF, ^ shared N16384, o indep N8192)'); ax[3].legend(fontsize=7)
# E: index of first lag below 1/e
for nm, d in S.items():
    col, mk = sty[nm]; ax[4].plot(Zmm[sel], d['ic'][sel], mk, color=col, ms=3, mfc='none', label=nm)
ax[4].plot(Zmm[sel], icf[sel], 'k.', ms=3, label='EHF full'); ax[4].axvline(1.63, color='0.5', lw=0.7, ls=':')
ax[4].set_xlabel('z (mm)'); ax[4].set_ylabel('first lag index with |g| < 1/e'); ax[4].set_title('E  lag index of the 1/e crossing'); ax[4].legend(fontsize=7)
# F: model mean intensity profiles
for (Z, I), col in zip(sorted(prof.items()), plt.cm.viridis(np.linspace(0, 0.9, len(prof)))):
    ax[5].semilogy(xg, np.maximum(I, 1e-12), color=col, lw=1, label=f'z = {Z / 1000:.2f} mm')
ax[5].axvline(Xabs, color='r', lw=0.8, ls='--', label='split-step absorber edge')
ax[5].set_ylim(1e-9, None); ax[5].set_xlabel('x (um)'); ax[5].set_ylabel('model mean intensity I(x) (1/um)')
ax[5].set_title('F  EHF mean intensity profile (tau = 0)'); ax[5].legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(out, f'diag_mus{m:g}_depth.png'), dpi=130)

dep = [1.45, 1.50, 1.55, 1.60, 1.62, 1.64, 1.66, 1.70, 1.80]
fig2, bx = plt.subplots(3, 3, figsize=(15, 11)); bx = bx.ravel()
for B, dd in zip(bx, dep):
    j = int(np.argmin(np.abs(Zmm - dd)))
    for nm, d in S.items():
        col, mk = sty[nm]; B.semilogx(d['taus'][1:], d['G'][j, 1:], mk, color=col, ms=4, mfc='none', label=nm)
    B.semilogx(taus[1:], Gf[j, 1:], 'k-', lw=1.2, label='EHF full'); B.semilogx(taus[1:], Gq[j, 1:], 'C1:', lw=1.2, label='EHF quad')
    B.axhline(np.exp(-1), color='0.5', lw=0.7, ls='--'); B.set_ylim(0, 1.05); B.set_xlim(1e-5, 2e-2)
    B.set_title(f'z = {Zmm[j]:.2f} mm, v = {vz[j]:.0f} um/s', fontsize=9)
    if dd == dep[0]: B.legend(fontsize=7)
fig2.tight_layout(); fig2.savefig(os.path.join(out, f'diag_mus{m:g}_g1.png'), dpi=130)

# ---------- table ----------
names = list(S)
L += ['', '## Layer by layer, 1.30-2.00 mm: rate (1/s) [lag index of 1/e crossing]; power ratio sim/EHF', '',
      '| z (mm) | v (um/s) | EHF full | ' + ' | '.join(names) + ' | ' + ' | '.join(f'P {nm}' for nm in names) + ' |',
      '|---|---|---|' + '---|' * (2 * len(names))]
for j in np.where((Zmm >= 1.30) & (Zmm <= 2.0))[0]:
    cells = [f'{S[nm]["r"][j]:.0f} [{S[nm]["ic"][j]}]' for nm in names]
    pcs = [f'{S[nm]["pw"][j] / pwf[j]:.3f}' for nm in names]
    L.append(f'| {Zmm[j]:.2f} | {vz[j]:.0f} | {rf[j]:.0f} [{icf[j]}] | ' + ' | '.join(cells) + ' | ' + ' | '.join(pcs) + ' |')
L += ['', '## |g(tau)| around the crossing at 1.58-1.68 mm', '']
for dd in [1.58, 1.60, 1.62, 1.64, 1.66, 1.68]:
    j = int(np.argmin(np.abs(Zmm - dd)))
    i0 = max(1, (icf[j] if icf[j] > 0 else 12) - 4); ii = range(i0, min(len(taus), i0 + 8))
    L.append(f'z = {Zmm[j]:.2f} mm; tau (us): ' + ', '.join(f'{taus[i] * 1e6:.0f}' for i in ii))
    L.append('  EHF full : ' + ', '.join(f'{Gf[j, i]:.3f}' for i in ii))
    for nm in names:
        L.append(f'  {nm:13s}: ' + ', '.join(f'{S[nm]["G"][j, i]:.3f}' for i in ii))
open(os.path.join(out, f'DIAG_mus{m:g}.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('\n'.join(L)); print('wrote', out)
