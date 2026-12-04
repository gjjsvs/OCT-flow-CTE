"""Kernel libraries with leg diffusion and end delay against straight legs and the MC (Claude, 4 Dec 2026).
See SUMMARY_mus_ld.md. Six static libraries each (seeds 2 and 8-12, 2^22 chains, theta_c 20, 3 mm medium):
  straight  results_modelC/libd_static (moments results_kernel/kc_n26_static_mu35_* (seed 2), mus/kc_n22s<s>_static_mu35_*),
            at mu_2 = 0, 8.75, 17.5, 26.25, 35/mm (mu_1 = 35)
  leg diff  results_modelC/libld_static, --leg-diff --end-delay --bf-nr 40001 (moments
            results_kernel/mus_ld/kc_n22s<s>lde_static_mu35_*), at mu_2 = 0 and 35 only (exact targets)
  hybrid    option A (kernel_param_mu.py --ld-hybrid): per-chain moments M_st(mu_2) + (1 - t) [M_ld(0) - M_st(0)]
            + t [M_ld(35) - M_st(35)], t = mu_2 / 35; the leg-diffusion model at 0 and 35
mu_2 = 0 is the matched backdrop (every chain with a point below 2 mm cut; for leg diffusion also legs that dip below
between two vertices, zdeep).

--moments (default): per band of Z_g (lower edge excluded), response to the backdrop mu_2 against the matched one:
  (1) share of the power G(Z_g, 0) from paths below 2 mm, 1 - G(0) / G(mu_2), n = 1 term (model A) added as in
      results_modelC/tag_below/tag_below.py (static3 at 35, matched at 0, linear between; below 1e-4 of the power past
      1.5 mm); libraries pooled (equal chain counts: mean of the per-chain moments), error from the spread of the six
      per-seed values / sqrt(6) (hybrid: seed s straight with seed s leg diffusion);
  (2) 1/e rate response G(mu_2) / G(0) of the kernel model's wide part at the true profile, Pade closure
      (kernel_analyse.pade, as the fits) on the MC's lags; geometric band mean of the per-gate ratio;
  (3) MC: static (35/mm), musb17.5 (17.5/mm) and matched runs as in tag_below.py.
--paths: from the leg-diffusion libraries, the path below 2 mm of the scores that reach the 2-3 mm gates through the
  backdrop (n_2 > 0): W-weighted quantiles of the mid-leg length below 2 mm (straight between vertices; legs that only
  dip between two vertices above count 0 here), of the expected number of kicks there (nsub l_2 / l per leg), and the
  variance factor Sum W^2 c^k / Sum W^2 with c = 1 / (rho (2 - rho)) for mu_2 = rho mu_ref, if the kicks were reweighted.
Usage: python results_kernel/mus_ld/ld_moments.py [--paths] -> results_kernel/mus_ld/ld_moments.md / ld_paths.md
"""
import os, sys, math, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
from ehf_core import rate
from kernel_analyse import pade
from kernel_closure import segcum

D = 2000.0
MREF = 35.0
SEEDS = (2, 8, 9, 10, 11, 12)
GRID = (0.0, 8.75, 17.5, 26.25, 35.0)
ST = {s: ('results_kernel/kc_n26_static_mu35_{m}_moments.npz' if s == 2 else
          f'results_kernel/mus/kc_n22s{s}_static_mu35_' + '{m}_moments.npz') for s in SEEDS}
LD = {s: f'results_kernel/mus_ld/kc_n22s{s}lde_static_mu35_' + '{m}_moments.npz' for s in SEEDS}
LDLIB = 'results_modelC/libld_static/paths/paths_blood_th20_n22s{s}lde.npz'
MCF = {'matched': 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz',
       'static': 'results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz',
       'musb17.5': 'results_mcG12_cases/mcC_GX_blood_static_musb17.5_zg6000_cap15.npz'}
N1 = {'static3': 'results_modelC/case_static/n1_blood_th20.npz', 'matched': 'results_modelC/deep6_blood/n1_blood_th20.npz'}
B = [(1500, 2000), (2000, 2250), (2250, 2500), (2500, 2750), (2750, 3000), (2000, 2500), (2500, 3000), (2000, 3000)]
L = []
w = L.append


def lab():
    zf = lambda x: f'{x / 1000:.2f}' if x % 100 else f'{x / 1000:.1f}'
    return ' | '.join(f'{zf(lo)}-{zf(hi)}' for lo, hi in B)


def hdr(first):
    w(f'| {first} | ' + lab() + ' |'); w('|---' * (len(B) + 1) + '|')


def bsum(x, Z):
    return np.stack([x[..., (Z > lo) & (Z <= hi)].sum(-1) for lo, hi in B], -1)


def bgeo(x, Z):
    with np.errstate(invalid='ignore', divide='ignore'):
        lx = np.log(x)
    return np.stack([np.exp(np.nanmean(lx[..., (Z > lo) & (Z <= hi)], -1)) for lo, hi in B], -1)


def fmt(x, e=None, f='{:.3f}'):
    e = np.full(len(x), np.nan) if e is None else e
    return ' | '.join('' if not np.isfinite(v) else f.format(v) + ('' if not np.isfinite(s) else f' ({f.format(s)})')
                      for v, s in zip(x, e))


def n1(key, Z):
    o = np.load(N1[key]); ix = [int(np.argmin(np.abs(o['Zg'] - z))) for z in Z]
    assert np.allclose(o['Zg'][ix], Z)
    return o['G1'][ix, 0].real


def load_seed(f, ms, Z):
    """{mu_2: per-chain S0, SQ, SR per gate of Z (classes summed; S0 / dZ in the units of the wide histogram)}."""
    out = {}
    for m in ms:
        M = np.load(f.format(m=f'{m:g}'))
        assert float(M['mu1']) == MREF and float(M['mu2']) == m and float(M['mu_ref']) == MREF
        Zc = float(M['edges0']) + float(M['dZ']) * (np.arange(int(M['nb'])) + 0.5)
        ix = np.array([int(np.argmin(np.abs(Zc - z))) for z in Z]); assert np.allclose(Zc[ix], Z)
        c = 1.0 / (int(M['nchain']) * float(M['dZ']))
        out[m] = {k: M[k2].sum(0)[ix] * c for k, k2 in (('S0', 'S0'), ('SQ', 'SQ_true'), ('SR', 'SR_true'))}
    return out


def mix(st, ld, m):
    t = m / MREF
    return {k: st[m][k] + (1 - t) * (ld[0.0][k] - st[0.0][k]) + t * (ld[MREF][k] - st[MREF][k]) for k in ('S0', 'SQ', 'SR')}


def mean_sets(sets):
    return {m: {k: np.mean([s[m][k] for s in sets], 0) for k in ('S0', 'SQ', 'SR')} for m in sets[0]}


def response(mom, m, taus, Z, G1):
    """Share of the power from below 2 mm and the Pade rate response, mu_2 = m against 0."""
    t = m / MREF
    g1m = t * G1['static3'] + (1 - t) * G1['matched']
    sh = 1 - bsum(G1['matched'] + mom[0.0]['S0'], Z) / bsum(g1m + mom[m]['S0'], Z)
    g = {x: pade(mom[x]['SQ'] / mom[x]['S0'], mom[x]['SR'] / mom[x]['S0'], taus) for x in (0.0, m)}
    return sh, bgeo(rate(g[m], taus) / rate(g[0.0], taus), Z)


def moments_report():
    # MC
    MC = {}
    Z = np.arange(50.0, 3000.0 + 1e-6, 50.0)
    for dd, f in MCF.items():
        o = np.load(f)
        i5 = np.array([int(np.argmin(np.abs(o['Z'] - z))) for z in Z]); assert np.allclose(o['Z'][i5], Z)
        MC[dd] = dict(G=o['G'][i5], Gg=o['Ggroups'][:, i5], taus=o['taus'])
    taus = MC['matched']['taus']
    rr = lambda G: rate(np.abs(G) / np.abs(G[:, :1]), taus)
    pM = np.real(MC['matched']['G'][:, 0]); gM = np.real(MC['matched']['Gg'][:, :, 0])
    eM = bsum(gM, Z).std(0, ddof=1) / np.sqrt(8) / bsum(gM, Z).mean(0)
    mc = {}
    for dd, m in (('musb17.5', 17.5), ('static', 35.0)):
        p = np.real(MC[dd]['G'][:, 0]); gg = np.real(MC[dd]['Gg'][:, :, 0])
        sh = 1 - bsum(pM, Z) / bsum(p, Z)
        e = bsum(gg, Z).std(0, ddof=1) / np.sqrt(8) / bsum(gg, Z).mean(0)
        r = bgeo(rr(MC[dd]['G']) / rr(MC['matched']['G']), Z)
        rg = np.array([bgeo(rr(x) / rr(y), Z) for x, y in zip(MC[dd]['Gg'], MC['matched']['Gg'])])
        mc[m] = dict(sh=sh, esh=(1 - sh) * np.sqrt(eM ** 2 + e ** 2), rr=r, err=r * np.nanstd(np.log(rg), 0, ddof=1) / np.sqrt(8))
    G1 = {'static3': n1('static3', Z), 'matched': n1('matched', Z)}
    st = [load_seed(ST[s], GRID, Z) for s in SEEDS]
    ld = [load_seed(LD[s], (0.0, MREF), Z) for s in SEEDS]
    hy = [{m: mix(a, b, m) for m in GRID} for a, b in zip(st, ld)]
    sets = {'straight': st, 'leg diff + end delay': ld, 'hybrid (option A)': hy}
    R = {}
    for nm, ss in sets.items():
        pooled = mean_sets(ss)
        for m in GRID[1:]:
            if m not in ss[0]:
                continue
            sh, r = response(pooled, m, taus, Z, G1)
            per = [response(s, m, taus, Z, G1) for s in ss]
            R[nm, m] = dict(sh=sh, esh=np.std([x[0] for x in per], 0, ddof=1) / math.sqrt(len(per)), rr=r,
                            err=r * np.nanstd(np.log([x[1] for x in per]), 0, ddof=1) / math.sqrt(len(per)),
                            per=per)
    # hybrid against its parts at the end points (identity of the mixing)
    for m in (MREF,):
        assert np.allclose(R['hybrid (option A)', m]['sh'], R['leg diff + end delay', m]['sh'], rtol=1e-9, atol=1e-12)

    w('# Kernel libraries with leg diffusion and end delay against straight legs and the MC (Claude, 4 Dec 2026)\n')
    w('Produced by `results_kernel/mus_ld/ld_moments.py` (see its docstring). Six static libraries of each kind (seeds 2 '
      'and 8-12, 2^22 chains); hybrid = option A (straight mu_2 dependence plus the leg-diffusion difference, linear in '
      'mu_2). Response to the backdrop mu_2 against the matched one (mu_2 = 0). Bands Z_g in mm, lower edge excluded. '
      'Model errors in brackets: spread of the six per-seed values / sqrt(6); MC: its 8 photon groups.\n')
    for m in (35.0, 17.5):
        w(f'## mu_2 = {m:g}/mm: share of the power G(Z_g, 0) from paths below 2 mm, 1 - G(0) / G(mu_2)\n')
        hdr('model / data')
        w(f'| MC ({"static" if m == 35 else "musb17.5"} and matched runs) | ' + fmt(mc[m]['sh'], mc[m]['esh']) + ' |')
        for nm in sets:
            if (nm, m) in R:
                w(f'| kernel, {nm} | ' + fmt(R[nm, m]['sh'], R[nm, m]['esh']) + ' |')
        w('\nModel share / MC share:\n')
        hdr('model')
        for nm in sets:
            if (nm, m) in R:
                w(f'| {nm} | ' + fmt(R[nm, m]['sh'] / mc[m]['sh'], f='{:.2f}') + ' |')
        w(f'\n## mu_2 = {m:g}/mm: 1/e rate response G(mu_2) / G(0), wide part at the true profile (Pade closure)\n')
        hdr('model / data')
        w(f'| MC (whole signal; n = 1 is below 1e-4 of the power past 1.5 mm) | ' + fmt(mc[m]['rr'], mc[m]['err']) + ' |')
        for nm in sets:
            if (nm, m) in R:
                w(f'| kernel, {nm} | ' + fmt(R[nm, m]['rr'], R[nm, m]['err']) + ' |')
        w('\nResponse excess over 1, model / MC (meaningless where the MC excess is within its error of 0):\n')
        hdr('model')
        for nm in sets:
            if (nm, m) in R:
                w(f'| {nm} | ' + fmt((R[nm, m]['rr'] - 1) / (mc[m]['rr'] - 1), f='{:.2f}') + ' |')
        w('')
    w('## Response over the mu_2 grid, 2-3 mm band (share in %; rate response)\n')
    w('| model | ' + ' | '.join(f'{m:g}/mm share' for m in GRID[1:]) + ' | ' + ' | '.join(f'{m:g}/mm rate' for m in GRID[1:]) + ' |')
    w('|---|' + '---|' * (2 * len(GRID[1:])))
    j = len(B) - 1
    w('| MC | ' + ' | '.join(f'{100 * mc[m]["sh"][j]:.1f} ({100 * mc[m]["esh"][j]:.1f})' if m in mc else '' for m in GRID[1:]) + ' | '
      + ' | '.join(f'{mc[m]["rr"][j]:.3f} ({mc[m]["err"][j]:.3f})' if m in mc else '' for m in GRID[1:]) + ' |')
    for nm in sets:
        w(f'| {nm} | ' + ' | '.join(f'{100 * R[nm, m]["sh"][j]:.1f} ({100 * R[nm, m]["esh"][j]:.1f})' if (nm, m) in R else ''
                                    for m in GRID[1:]) + ' | '
          + ' | '.join(f'{R[nm, m]["rr"][j]:.3f} ({R[nm, m]["err"][j]:.3f})' if (nm, m) in R else '' for m in GRID[1:]) + ' |')
    w('\n## Per seed (2, 8, 9, 10, 11, 12), mu_2 = 35/mm\n')
    hdr('library, share')
    for nm in ('straight', 'leg diff + end delay'):
        for s, p in zip(SEEDS, R[nm, MREF]['per']):
            w(f'| {nm}, seed {s} | ' + fmt(p[0]) + ' |')
    hdr('library, rate response')
    for nm in ('straight', 'leg diff + end delay'):
        for s, p in zip(SEEDS, R[nm, MREF]['per']):
            w(f'| {nm}, seed {s} | ' + fmt(p[1]) + ' |')
    open('results_kernel/mus_ld/ld_moments.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
    print('\n'.join(L))


def paths_report():
    bands = [(2000, 2500), (2500, 3000), (2000, 3000)]
    qs = (0.1, 0.25, 0.5, 0.75, 0.9)
    rhos = (0.75, 0.5, 0.25)
    acc = {b: dict(l2=[], k=[], W=[], Wall2=0.0, Wtag=0.0, Wall=0.0) for b in bands}
    for s in SEEDS:
        f = LDLIB.format(s=s)
        with np.load(f) as P:
            gid = P['gid']; z = P['z'].astype(float); ell = P['ell'].astype(float); W = P['W'].astype(float)
            Zg = P['Zg'].astype(float); zdeep = P['zdeep'].astype(float); nsub = int(P['nsub']) if 'nsub' in P else 8
            assert bool(P['leg_diff'])
        n = len(z)
        first = np.concatenate([[True], gid[1:] != gid[:-1]])
        kk = np.cumsum(first) - 1; st = np.nonzero(first)[0][kk]
        prev = np.maximum(np.arange(n) - 1, 0); za = z[prev]
        lo, hi = np.minimum(za, z), np.maximum(za, z)
        span = np.where(hi > lo, hi - lo, 1.0)
        frac = np.where(first, 0.0, np.where(hi <= D, 0.0, np.where(lo >= D, 1.0, (hi - D) / span)))
        l2 = ell * frac
        kick = nsub * frac
        below = (np.maximum(z, zdeep) >= D).astype(float)
        sc = np.nonzero(W > 0)[0]
        L2 = segcum(l2, st)[sc] * 1e-3; K2 = segcum(kick, st)[sc]; N2 = segcum(below, st)[sc]
        Ws, Zs = W[sc], Zg[sc]
        for b in bands:
            m = (Zs > b[0]) & (Zs <= b[1]); t = m & (N2 > 0)
            acc[b]['l2'].append(L2[t]); acc[b]['k'].append(K2[t]); acc[b]['W'].append(Ws[t])
            acc[b]['Wall2'] += float((Ws[m] ** 2).sum()); acc[b]['Wtag'] += float(Ws[t].sum()); acc[b]['Wall'] += float(Ws[m].sum())
        print(f'seed {s}: {n} vertices, {len(sc)} scores', flush=True)

    def wq(x, wt, q):
        o = np.argsort(x); c = np.cumsum(wt[o]); c /= c[-1]
        return np.interp(q, c, x[o])
    out = ['# Path below the 2 mm wall of the scores at 2-3 mm that pass through the backdrop (leg-diffusion libraries)\n',
           'Produced by `results_kernel/mus_ld/ld_moments.py --paths` (see its docstring). Six libraries '
           '(seeds 2, 8-12), scores with n_2 > 0 (a vertex, or a leg\'s deepest point, below 2 mm), weighted by W. '
           'l_2: mid-leg length below 2 mm, straight between vertices (the dressed in / out legs are not counted). '
           'k: expected number of kicks below 2 mm, nsub l_2 / l per leg.\n']
    out.append('| band (mm) | weight share through the backdrop | l_2 (mm), W-quantiles ' + ' / '.join(f'{q:g}' for q in qs)
               + ' | k, W-quantiles | W-mean of l_2 (mm) |')
    out.append('|---|---|---|---|---|')
    vif = {}
    for b in bands:
        a = acc[b]; l2 = np.concatenate(a['l2']); k = np.concatenate(a['k']); Wt = np.concatenate(a['W'])
        out.append(f'| {b[0] / 1000:g}-{b[1] / 1000:g} | {a["Wtag"] / a["Wall"]:.3f} | '
                   + ' / '.join(f'{wq(l2, Wt, q):.2f}' for q in qs) + ' | '
                   + ' / '.join(f'{wq(k, Wt, q):.1f}' for q in qs) + f' | {(Wt * l2).sum() / Wt.sum():.2f} |')
        vif[b] = []
        for rho in rhos:
            c = 1.0 / (rho * (2 - rho))
            with np.errstate(over='ignore'):
                num = (Wt ** 2 * np.exp(np.minimum(k * math.log(c), 700.0))).sum()
            vif[b].append(((a['Wall2'] - (Wt ** 2).sum()) + num) / a['Wall2'])
    out.append('\nVariance factor of the band power if the kicks below 2 mm were reweighted from 35/mm to mu_2 = rho 35/mm, '
               'Sum W^2 c^k / Sum W^2 over all scores of the band (scores above the wall: factor 1); per score, not per '
               'chain, and kicks only (the wide events and X\'/X add their own, smaller factors):\n')
    out.append('| band (mm) | ' + ' | '.join(f'mu_2 = {35 * r:g}/mm (c = {1 / (r * (2 - r)):.3f})' for r in rhos) + ' |')
    out.append('|---|' + '---|' * len(rhos))
    for b in bands:
        out.append(f'| {b[0] / 1000:g}-{b[1] / 1000:g} | ' + ' | '.join(f'{v:.3g}' for v in vif[b]) + ' |')
    open('results_kernel/mus_ld/ld_paths.md', 'w', encoding='utf-8').write('\n'.join(out) + '\n')
    print('\n'.join(out))


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--paths', action='store_true')
    a = p.parse_args()
    paths_report() if a.paths else moments_report()
