"""Model C's response to the backdrop below the 2 mm channel from one set of chains (Claude, 4 Dec 2026).
Asked by Gijs after results_modelC/case_static6/SUMMARY_static6_legdiff.md, where independent static and matched runs
were too noisy at 2-3 mm. Runs (run_tag_below.bat): static medium, scores whose path has been deeper than 2 mm tagged
(run_model_c.py --tag-below 2000), so G_matched = G1_matched + (H - Hbelow) comes from the same chains as
G_static = G1_static + H (paths that stay above 2 mm carry the same weight in both media; test_model_c_tag.py).
(A) straight legs, seed 8, 3 mm medium, 2^22 chains: the chains of static library seed 8. Checks: H equals that
    library run's H bit for bit; the wide share equals the library's reweighting to mu_2 = 0 (kernel_mus moments S0,
    library pruned to 0.999 of the weight per bin). Also the five static libraries (seeds 8-12) pooled.
(B) leg diffusion + end delay, seed 3, 6 mm medium, 2^24 chains.
Quantities per band (Z_g, lower edge excluded): share of the power G(Z_g, 0) from paths below 2 mm,
1 - G_matched / G_static (band sums), and the 1/e rate response static / matched (geometric band mean of the per-gate
ratio). n = 1 term (model A, deterministic) from the static and matched n1 files; it is below 1e-4 of the power past
1.5 mm. Errors: model, standard error over the 8 groups of batches of each run (same-chain ratio per group); MC, from
its 8 photon groups (independent static and matched runs).
Usage: python results_modelC/tag_below/tag_below.py -> results_modelC/tag_below/tag_below.md
"""
import os, sys, math
sys.path.insert(0, os.getcwd())
import numpy as np
from ehf_core import rate

OUT = 'results_modelC/tag_below/tag_below.md'
MCF = {'matched': 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz',
       'static': 'results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz',
       'musb17.5': 'results_mcG12_cases/mcC_GX_blood_static_musb17.5_zg6000_cap15.npz'}
TA = 'results_modelC/tag_below/wide_blood_th20_n22s8tag.npz'
LA = 'results_modelC/libd_static/wide_blood_th20_n22s8.npz'
TB = 'results_modelC/case_static6/wide_blood_th20_n24s3lde_tag.npz'
N1 = {'static3': 'results_modelC/case_static/n1_blood_th20.npz', 'static6': 'results_modelC/case_static6/n1_blood_th20.npz',
      'matched': 'results_modelC/deep6_blood/n1_blood_th20.npz'}
LIB = 'results_kernel/mus/kc_n22s{s}_static_mu35_{m}_moments.npz'
B = [(1500, 2000), (2000, 2250), (2250, 2500), (2500, 2750), (2750, 3000), (2000, 3000), (3000, 4000), (4000, 5000),
     (5000, 6000)]
L = []
w = L.append


def lab():
    zf = lambda x: f'{x / 1000:.2f}' if x % 100 else f'{x / 1000:.1f}'
    return ' | '.join(f'{zf(lo)}-{zf(hi)}' for lo, hi in B)


def hdr(first):
    w(f'| {first} | ' + lab() + ' |'); w('|---' * (len(B) + 1) + '|')


def bsum(x, Z):                   # band sums over the last axis (nan where the band is not covered)
    return np.stack([x[..., (Z > lo) & (Z <= hi)].sum(-1) if Z.max() >= hi else np.full(x.shape[:-1], np.nan)
                     for lo, hi in B], -1)


def bgeo(x, Z):                   # geometric band means over the last axis
    with np.errstate(invalid='ignore', divide='ignore'):
        lx = np.log(x)
    return np.stack([np.exp(np.nanmean(lx[..., (Z > lo) & (Z <= hi)], -1)) if Z.max() >= hi
                     else np.full(x.shape[:-1], np.nan) for lo, hi in B], -1)


def fmt(x, e=None, f='{:.3f}'):
    e = np.full(len(x), np.nan) if e is None else e
    return ' | '.join('' if not np.isfinite(v) else f.format(v) + ('' if not np.isfinite(s) else f' ({f.format(s)})')
                      for v, s in zip(x, e))


def n1(key, Z):
    o = np.load(N1[key]); ix = [int(np.argmin(np.abs(o['Zg'] - z))) for z in Z]
    assert np.allclose(o['Zg'][ix], Z)
    return o['G1'][ix]                                          # (nZ, ntau)


# ---------------------------------------------------------------- MC
MC = {}
Z50 = np.arange(50.0, 6000.0 + 1e-6, 50.0)                      # the model's gate grid
for d, f in MCF.items():
    o = np.load(f)
    i5 = np.array([int(np.argmin(np.abs(o['Z'] - z))) for z in Z50]); assert np.allclose(o['Z'][i5], Z50)
    MC[d] = dict(Z=Z50, G=o['G'][i5], Gg=o['Ggroups'][:, i5], taus=o['taus'])
Zm = MC['matched']['Z']
assert np.allclose(Zm, MC['static']['Z'])
pM, pS = np.real(MC['matched']['G'][:, 0]), np.real(MC['static']['G'][:, 0])
gM, gS = np.real(MC['matched']['Gg'][:, :, 0]), np.real(MC['static']['Gg'][:, :, 0])
sh_mc = 1 - bsum(pM, Zm) / bsum(pS, Zm)
eM = bsum(gM, Zm).std(0, ddof=1) / np.sqrt(8) / bsum(gM, Zm).mean(0)
eS = bsum(gS, Zm).std(0, ddof=1) / np.sqrt(8) / bsum(gS, Zm).mean(0)
esh_mc = (1 - sh_mc) * np.sqrt(eM ** 2 + eS ** 2)
sh_h = 1 - bsum(pM, Zm) / bsum(np.real(MC['musb17.5']['G'][:, 0]), Zm)
tm = MC['matched']['taus']
rr = lambda G: rate(np.abs(G) / np.abs(G[:, :1]), tm)
rr_mc = bgeo(rr(MC['static']['G']) / rr(MC['matched']['G']), Zm)
rrg = np.array([bgeo(rr(a) / rr(b), Zm) for a, b in zip(MC['static']['Gg'], MC['matched']['Gg'])])
err_mc = rr_mc * np.nanstd(np.log(rrg), 0, ddof=1) / np.sqrt(8)
rr_h = bgeo(rr(MC['musb17.5']['G']) / rr(MC['matched']['G']), Zm)


# ---------------------------------------------------------------- tagged model-C runs
def tagged(f, n1s, zmax):
    T = np.load(f)
    Zc = T['Zc']; keep = (Zc >= 50) & (Zc <= zmax + 1e-6); Z = Zc[keep]
    taus = T['taus']
    G1s, G1m = n1(n1s, Z), n1('matched', Z)
    Hs = T['H'][:, :, keep].sum(0).T; Hb = T['Hbelow'][:, :, keep].sum(0).T          # (nZ, ntau)
    Gs, Gm = G1s + Hs, G1m + Hs - Hb
    Hg = T['Hg'][:, :, :, keep].sum(1).transpose(0, 2, 1); Hgb = T['Hgb'][:, :, :, keep].sum(1).transpose(0, 2, 1)
    Gsg, Gmg = G1s[None] + Hg, G1m[None] + Hg - Hgb
    r = lambda G: rate(np.abs(G) / np.abs(G[:, :1]), taus)
    sh = 1 - bsum(Gm[:, 0], Z) / bsum(Gs[:, 0], Z)
    shg = 1 - bsum(Gmg[:, :, 0], Z) / bsum(Gsg[:, :, 0], Z)
    rres = bgeo(r(Gs) / r(Gm), Z)
    rresg = np.array([bgeo(r(a) / r(b), Z) for a, b in zip(Gsg, Gmg)])
    ng = len(shg)
    n1sh = bsum(G1s[:, 0], Z) / bsum(Gs[:, 0], Z)
    return dict(T=T, Z=Z, Gs=Gs, Gm=Gm, sh=sh, esh=shg.std(0, ddof=1) / np.sqrt(ng),
                rr=rres, err=rres * np.nanstd(np.log(rresg), 0, ddof=1) / np.sqrt(ng), n1sh=n1sh,
                wsh=1 - bsum((Hs - Hb)[:, 0], Z) / bsum(Hs[:, 0], Z), Hs=Hs, Hb=Hb)


R = {}
if os.path.exists(TA):
    R['straight, seed 8, 2^22 (tagged)'] = tagged(TA, 'static3', 3000.0)
if os.path.exists(TB):
    R['leg diff + end delay, seed 3, 2^24 (tagged)'] = tagged(TB, 'static6', 6000.0)

w('# Model C\'s response to the backdrop below the channel from one set of chains (Claude, 4 Dec 2026)\n')
w('Produced by `results_modelC/tag_below/tag_below.py` (see its docstring). theta_c 20 deg, blood. Bands Z_g in mm '
  '(lower edge excluded). In brackets: standard errors (model: 8 groups of batches of the one run; MC: 8 photon groups '
  'of each of its two independent runs).\n')

# (A) checks of the straight seed-8 run against library seed 8
lib = {}
for s in (8, 9, 10, 11, 12):
    M0, M35 = np.load(LIB.format(s=s, m=0)), np.load(LIB.format(s=s, m=35))
    zc = M0['edges0'] + M0['dZ'] * (np.arange(int(M0['nb'])) + 0.5)
    lib[s] = (zc, M0['S0'].sum(0) / (int(M0['nchain']) * float(M0['dZ'])), M35['S0'].sum(0) / (int(M35['nchain']) * float(M35['dZ'])))
nmA = 'straight, seed 8, 2^22 (tagged)'
if nmA in R:
    A = R[nmA]; T = A['T']; Lr = np.load(LA)
    w('## (A) Checks: straight legs, seed 8 (the chains of static library seed 8)\n')
    dH = np.abs(T['H'] - Lr['H']).max() / np.abs(Lr['H']).max()
    w(f'- H of the tagged run against H of the library run {LA}: max difference {dH:.1e} of max |H| (bit for bit: '
      f'{np.array_equal(T["H"], Lr["H"])}; the GPU histograms add with atomic operations, so the summation order and '
      f'the last bits vary between runs); mean wide order {float(T["mean_order"]):.12f} and '
      f'{float(Lr["mean_order"]):.12f}. Same chains.')
    zc, s0, s35 = lib[8]
    keep = (zc >= 50) & (zc <= 3000 + 1e-6)
    shl = 1 - bsum(s0[keep], zc[keep]) / bsum(s35[keep], zc[keep])
    w('- Wide part only, share from below 2 mm, tag against the library reweighted to mu_2 = 0 (same chains; the '
      'library keeps 0.999 of the weight per bin):\n')
    hdr('wide share')
    w('| tagged run | ' + fmt(A['wsh']) + ' |')
    w('| library seed 8, reweighted | ' + fmt(shl) + ' |')
    w('')

# (B) shares and rate responses
w('## Share of the power G(Z_g, 0) from paths below 2 mm, 1 - G_matched / G_static\n')
hdr('model / data')
w('| MC (static and matched runs) | ' + fmt(sh_mc, esh_mc) + ' |')
w('| MC, mu_2 17.5/mm (musb17.5 and matched runs) | ' + fmt(sh_h) + ' |')
zc = lib[8][0]; keep = (zc >= 50) & (zc <= 3000 + 1e-6); Zl = zc[keep]
G1s3, G1m3 = n1('static3', Zl)[:, 0], n1('matched', Zl)[:, 0]
s0p = sum(lib[s][1][keep] for s in lib) / len(lib); s35p = sum(lib[s][2][keep] for s in lib) / len(lib)
shp = 1 - bsum(G1m3 + s0p, Zl) / bsum(G1s3 + s35p, Zl)
shs = np.array([1 - bsum(G1m3 + lib[s][1][keep], Zl) / bsum(G1s3 + lib[s][2][keep], Zl) for s in lib])
w('| model C, straight, libraries seeds 8-12 pooled (5 x 2^22), reweighted to mu_2 = 0 | '
  + fmt(shp, shs.std(0, ddof=1) / np.sqrt(len(lib))) + ' |')
for nm, x in R.items():
    w(f'| model C, {nm} | ' + fmt(x['sh'], x['esh']) + ' |')
w('\nResponse in power, static / matched = 1 / (1 - share):\n')
hdr('model / data')
w('| MC | ' + fmt(1 / (1 - sh_mc)) + ' |')
w('| model C, straight, libraries 8-12 pooled | ' + fmt(1 / (1 - shp)) + ' |')
for nm, x in R.items():
    w(f'| model C, {nm} | ' + fmt(1 / (1 - x['sh'])) + ' |')
w('\nModel share / MC share:\n')
hdr('model')
w('| straight, libraries 8-12 pooled | ' + fmt(shp / sh_mc, f='{:.2f}') + ' |')
for nm, x in R.items():
    w(f'| {nm} | ' + fmt(x['sh'] / sh_mc, f='{:.2f}') + ' |')

w('\n## 1/e rate response, static / matched\n')
hdr('model / data')
w('| MC | ' + fmt(rr_mc, err_mc) + ' |')
w('| MC, mu_2 17.5/mm | ' + fmt(rr_h) + ' |')
for nm, x in R.items():
    w(f'| model C, {nm} | ' + fmt(x['rr'], x['err']) + ' |')
w('\nn = 1 share of the static model power (model A):\n')
hdr('run')
for nm, x in R.items():
    w(f'| {nm} | ' + fmt(x['n1sh'], f='{:.1e}') + ' |')

# the seed-3 static leg-diffusion run against the MC (second estimate beside the seed-2 run)
nmB = 'leg diff + end delay, seed 3, 2^24 (tagged)'
if nmB in R:
    from model_b import p_per_sr
    from run_model_c import _medium
    from ehf_core import NIDX, LAM0
    x = R[nmB]; Z = x['Z']
    pdf, med = _medium('blood', 0.49, 2000.0)
    o = np.load(MCF['matched']); sg = float(o['fwhm_gate']) / (2 * math.sqrt(2 * math.log(2)))
    SCALE = med.mus * 1e-3 * p_per_sr(pdf)[-1] * (LAM0 / NIDX) ** 2 * sg * math.sqrt(2 * math.pi)
    ix = np.array([int(np.argmin(np.abs(Zm - z))) for z in Z])
    S2 = np.load('results_modelC/case_static6/modelC_blood_th20_n25lde.npz')
    j2 = np.array([int(np.argmin(np.abs(S2['Zg'] - z))) for z in Z])
    w('\n## Static leg-diffusion runs against the MC: seed 3 (2^24, this run) and seed 2 (2^25, case_static6)\n')
    hdr('quantity')
    w('| power C / MC, seed 3 | ' + fmt(bsum(x['Gs'][:, 0] * SCALE, Z) / bsum(pS[ix], Z)) + ' |')
    w('| power C / MC, seed 2 | ' + fmt(bsum(S2['G'][j2, 0] * SCALE, Z) / bsum(pS[ix], Z)) + ' |')
    w('| power, matched estimate from the seed-3 chains, C / MC matched | ' + fmt(bsum(x['Gm'][:, 0] * SCALE, Z) / bsum(pM[ix], Z)) + ' |')
    rs = rate(np.abs(x['Gs']) / np.abs(x['Gs'][:, :1]), x['T']['taus'])
    rm = rate(np.abs(x['Gm']) / np.abs(x['Gm'][:, :1]), x['T']['taus'])
    r2 = rate(np.abs(S2['G'][j2]) / np.abs(S2['G'][j2, :1]), S2['taus'])
    rmc_s, rmc_m = rr(MC['static']['G'])[ix], rr(MC['matched']['G'])[ix]
    w('| rate C / MC, static, seed 3 | ' + fmt(bgeo(rs / rmc_s, Z)) + ' |')
    w('| rate C / MC, static, seed 2 | ' + fmt(bgeo(r2 / rmc_s, Z)) + ' |')
    w('| rate C / MC, matched estimate from the seed-3 chains | ' + fmt(bgeo(rm / rmc_m, Z)) + ' |')
open(OUT, 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('ok', OUT)
