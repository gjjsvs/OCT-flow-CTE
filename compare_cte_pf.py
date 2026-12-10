"""Other phase functions and scattering coefficients in the correlation transfer (CPU, seconds; Claude, 8 Dec 2026).

Forward solves on the two-profile basis of cte_kernel.py (sets pshallow, pdeep; --pf, --mus): per gate the signal G0 and
<Omega^2> of Poiseuille and skewexp in the 2 mm channel (5 mm/s).

    python compare_cte_pf.py --stage alpha     blood with the Gegenbauer kernel alpha = 1.7 against alpha = 0.49 (same g = 0.96)
    python compare_cte_pf.py --stage ps        PS spheres of 5 um at 5 and 10 /mm against the gated MC (results_mcG12_d5)
-> results_cte/pf/alpha.md, ps.md, pf_<stage>.npz"""
import os, sys, math, argparse
sys.path.insert(0, os.getcwd())
import numpy as np
from cte_kernel import quad, phase_pdf
from invert_cte import mc_moments
from invert_cte_wide import uni_coef, profile

PROFS = ('pois', 'skewexp')


def load(out, tag, NS=48, ND=32, w=31.5, kxs='', kxd=''):
    """Per-gate results of the two-profile sets: dict of Z, G0, q (ng, nprof), par for pshallow, pdeep matched, pdeep static.
    kxs, kxd: extra wavenumber sets of the shallow and deep solves (cte_kernel.py --kuse), '' for the standard grid."""
    res = {}
    for st, N, grps, kx in (('pshallow', NS, ('matched900',), kxs), ('pdeep', ND, ('matched2000', 'static2000'), kxd)):
        f = f'{out}/kernel/gates_{st}{tag}_N{N}_w{w:g}' + (f'_kx{kx}' if kx else '') + '.npz'
        if not os.path.exists(f): print('(missing', f, ')'); continue
        g = np.load(f)
        for gr in grps:
            K = g[gr + '/K']; res[gr] = dict(Z=g['Z'], G0=g[gr + '/G0'], q=np.stack([K[:, i, i] for i in range(len(PROFS))], 1) / g[gr + '/G0'][:, None],
                                             par=(float(g['half']), float(g['T']), float(g['S'])))
    return res


def moments2(spec):
    from phasefn import _TH, _moments
    pdf = phase_pdf(spec); g, g2 = _moments(_TH, pdf); nrm = 2 * math.pi * np.trapezoid(pdf * np.sin(_TH), _TH)
    return g, g2, 4 * math.pi * pdf[-1] / nrm


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', default='alpha'); ap.add_argument('--out', default='results_cte'); ap.add_argument('--NS', type=int, default=48); ap.add_argument('--ND', type=int, default=32)
    ap.add_argument('--NS2', type=int, default=0, help='second number of ordinates of the shallow set, for the convergence column')
    ap.add_argument('--kxs', nargs='*', default=[''], help="extra wavenumber sets of the shallow solves, coarse to fine (std = standard grid); the last one gives the table")
    ap.add_argument('--kxd', nargs='*', default=[''], help='the same for the deep solves')
    ap.add_argument('--tag', default='')
    a = ap.parse_args(); a.kxs = ['' if x == 'std' else x for x in a.kxs]; a.kxd = ['' if x == 'std' else x for x in a.kxd]; od = f'{a.out}/pf'; os.makedirs(od, exist_ok=True); L = []; sv = {}
    def say(x=''): L.append(x); print(x, flush=True)

    if a.stage == 'project':                                              # raw uni-basis solves of alpha 0.49 -> two-profile basis, standard wavenumbers
        import glob
        sp = np.stack([uni_coef(profile(2000.0, 5000.0, pr)[1]) for pr in PROFS])
        for src, dst, grp in (('k_wshallow_N48_dz10_k0.16', 'k_pshallow_N48_dz10_k0.16', {'matched900': ('matched900',)}),
                              ('k_wide_N32_dz10_k0.08', 'k_pdeep_N32_dz10_k0.08', {'matched3500': ('matched2000', 'static2000')})):
            for f in sorted(glob.glob(f'{a.out}/kernel/{src}_i*.npz')):
                d = np.load(f); s = sp[:, d['hsel']]; o = {}
                for g0, gn in grp.items():
                    Kp = np.einsum('ai,pkij,bj->pkab', s, d[g0 + '/K'], s)
                    for g in gn: o[g + '/K'] = Kp; o[g + '/G0d'] = d[g0 + '/G0d']
                fo = f.replace(src, dst); np.savez(fo, ip=d['ip'], T=d['T'], KK=d['KK'], N=d['N'], dz=d['dz'], knots=np.zeros(0), hsel=np.arange(len(PROFS)),
                                                   groups=np.array(sorted(o_.split('/')[0] for o_ in o if o_.endswith('/K'))), **o)
                print('saved', fo, Kp.shape, flush=True)
        sys.exit()

    if a.stage == 'alpha':
        R = load(a.out, '_gk1.7_mu35', a.NS, a.ND, kxs=a.kxs[-1], kxd=a.kxd[-1])
        ref = load(a.out, '', a.NS, a.ND, kxs=a.kxs[-1], kxd=a.kxd[-1])   # alpha 0.49: the raw solves of results_cte/wide projected on the two profiles (--stage project), same settings
        (g1, g21, pb1), (g0, g20, pb0) = moments2('gk:1.7'), moments2('gk:0.49')
        say('# Blood phase function: Gegenbauer kernel alpha = 1.7 against alpha = 0.49 in the correlation transfer (compare_cte_pf.py --stage alpha)\n')
        say(f'Both with g = 0.96 and mu_s = 35 /mm; 2 mm channel, 5 mm/s, beam weight w = 31.5 um. alpha 0.49: g2 = {g20:.4f}, 4 pi p(180 deg) = {pb0:.4f}; alpha 1.7: g2 = {g21:.4f}, 4 pi p(180 deg) = {pb1:.4f}.')
        say(f'Diffusive scaling <Omega^2> ~ 1 / (1 - g2) would give a ratio {(1 - g20) / (1 - g21):.3f} at all gates. Backscatter ratio p(180 deg): {pb1 / pb0:.3f}.')
        say('Gates to 850 um: 900 um slab, N = 48, k to 0.16 /um; from 900 um: 2 mm slab, N = 32, k to 0.08 /um (alpha 0.49: the solves of results_cte/wide, same settings; 3.5 mm slab, which is blood at rest below 2 mm for these gates).')
        say(f"Wavenumber grids: shallow {a.kxs[-1] or 'standard'}, deep {a.kxd[-1] or 'standard'} (standard: 3 per octave; A, B: uniform steps down to 0.001 /um between 0.006 and 0.031 /um; M, Q: 6 and 12 per octave between 0.001 and 0.032 /um; cte_kernel.py --kadd).")
        say('Below the wall (2000 um) the rows are the static backdrop (blood at rest); the matched backdrop is the same above the wall.\n')
        say('| gate (um) | <Omega^2> ratio 1.7 / 0.49, Poiseuille | skewexp | signal G0 ratio | sqrt of the Poiseuille ratio (velocity scale) |'); say('|---|---|---|---|---|')
        rows = []
        for key, zlo, zhi in (('matched900', 0.0, 875.0), ('static2000', 875.0, 1e9)):
            if key not in R: continue
            r, f0 = R[key], ref[key]
            for i, z in enumerate(r['Z']):
                if not (zlo < z <= zhi): continue
                j = int(np.argmin(abs(f0['Z'] - z)))
                if abs(f0['Z'][j] - z) > 1e-6: continue
                rq = r['q'][i] / f0['q'][j]; rg = r['G0'][i] / f0['G0'][j]; rows.append((z, rq[0], rq[1], rg))
                say(f'| {z:g} | {rq[0]:.3f} | {rq[1]:.3f} | {rg:.3f} | {math.sqrt(rq[0]):.3f} |')
        rows = np.array(rows); sv = dict(Z=rows[:, 0], rq_pois=rows[:, 1], rq_skewexp=rows[:, 2], rG0=rows[:, 3])
        if 'matched2000' in R and 'static2000' in R:
            m = R['matched2000']['Z'] <= 1950.0
            say(f'\nCheck: matched against static backdrop at alpha 1.7, gates above the wall (800-1950 um): largest difference of <Omega^2> {100 * np.abs(R["matched2000"]["q"][m] / R["static2000"]["q"][m] - 1).max():.3f} %.')
        if 'matched900' in R and 'static2000' in R:
            za = [z for z in R['matched900']['Z'] if abs(R['static2000']['Z'] - z).min() < 1e-6]
            if za:
                ia = [int(np.argmin(abs(R['matched900']['Z'] - z))) for z in za]; ib = [int(np.argmin(abs(R['static2000']['Z'] - z))) for z in za]
                say(f'Check: gates held by both sets ({", ".join(f"{z:g}" for z in za)} um), 2 mm slab over thin slab - 1: ' + ', '.join(f'{100 * x:+.2f} %' for x in (R['static2000']['q'][ib, 0] / R['matched900']['q'][ia, 0] - 1)) + ' (Poiseuille).')
        for nm, tg in (('alpha 1.7', '_gk1.7_mu35'), ('alpha 0.49', '')):                       # convergence in the wavenumber grid
            for which, kxl in (('shallow', a.kxs), ('deep', a.kxd)):
                if len(kxl) < 2: continue
                key = 'matched900' if which == 'shallow' else 'static2000'
                Rl = [load(a.out, tg, a.NS, a.ND, **({'kxs': kx} if which == 'shallow' else {'kxd': kx})) for kx in kxl]
                if any(key not in r for r in Rl): continue
                say(f"\nWavenumber grid, {nm}, {which} set: <Omega^2> of Poiseuille (signal G0 in brackets) against the grid '{kxl[-1]}', in % per gate.\n")
                say('| grid | ' + ' | '.join(f'{z:g}' for z in Rl[-1][key]['Z']) + ' |'); say('|---|' + '---|' * len(Rl[-1][key]['Z']))
                for kx, r in zip(kxl[:-1], Rl[:-1]):
                    say(f"| {kx or 'standard'} | " + ' | '.join(f'{100 * (x / y - 1):+.1f} ({100 * (g / h - 1):+.1f})' for x, y, g, h in
                                                               zip(r[key]['q'][:, 0], Rl[-1][key]['q'][:, 0], r[key]['G0'], Rl[-1][key]['G0'])) + ' |')
        if a.NS2:
            R2 = load(a.out, '_gk1.7_mu35', a.NS2, a.ND)
            if 'matched900' in R2:
                say(f'\nConvergence in the ordinates at alpha 1.7, thin slab, N = {a.NS2} over N = {a.NS}, minus 1, in % per gate (Poiseuille): ' + ' '.join(f'{z:g}: {100 * x:+.2f}' for z, x in zip(R['matched900']['Z'], R2['matched900']['q'][:, 0] / R['matched900']['q'][:, 0] - 1)))

    if a.stage == 'ps':
        say('# PS spheres of 5 um (Mie, g = 0.889): correlation transfer against the gated MC (compare_cte_pf.py --stage ps)\n')
        say('2 mm channel, Poiseuille, 5 mm/s, no backdrop (MC: results_mcG12_d5, 10^7 walk pairs, cap 15 deg, gates every 10 um). Transfer: gates to 800 um from the 900 um slab (N = ' + str(a.NS) + ', k to 0.16 /um),')
        say('from 850 um from the 2 mm slab (N = ' + str(a.ND) + ', k to 0.08 /um), beam weight w = 31.5 um. Entries: <Omega^2> model / MC - 1 in % (MC standard error in %); signal: G0 model / MC normalised at 500 um.\n')
        for mu in (10, 5):
            f = f'results_mcG12_d5/mcC_GX_ps{mu}_d5_zg6000_cap15.npz'
            if not os.path.exists(f): say(f'(no MC file {f})'); continue
            d = np.load(f, allow_pickle=True); R = load(a.out, f'_mie5_mu{mu:g}', a.NS, a.ND, kxd=a.kxd[-1])      # --kxd M: deep gates on the refined wavenumber grid
            if not R: continue
            say(f'## mu_s = {mu} /mm (optical thickness of the channel {2 * mu:g}, transport mean free path {1e3 / (mu * (1 - float(moments2("mie:5")[0]))):.0f} um)\n')
            say('| gate (um) | <Omega^2> MC (1/s^2) | model / MC - 1 (%) | MC s.e. (%) | G0 model / MC (norm.) |'); say('|---|---|---|---|---|')
            Zs, es, qs, gsr = [], [], [], []
            for key, zlo, zhi in (('matched900', 0.0, 825.0 if 'matched2000' in R else 875.0), ('matched2000', 825.0, 1975.0)):   # thin slab: exact to 800 um
                if key not in R: continue
                r = R[key]; m = (r['Z'] > zlo) & (r['Z'] <= zhi); Z = r['Z'][m]; q, eq = mc_moments(d, Z, *r['par'])
                Zm = d['Z']; P0 = d['G'].real[:, 0]; half, T, S = r['par']
                dZ = Zm[:, None] - Zm[None, :]; Psm = np.exp(-0.5 * (2 * dZ / S) ** 2 + 12.0 / T * 2 * dZ) @ P0
                Pb = np.array([Psm[np.abs(Zm - zc) <= half + 1e-6].mean() for zc in Z])
                Zs += list(Z); es += list(100 * (r['q'][m, 0] / q - 1)); qs += list(zip(q, 100 * eq / q)); gsr += list(r['G0'][m] / Pb)
            Zs = np.array(Zs); es = np.array(es); gsr = np.array(gsr); gsr /= gsr[int(np.argmin(abs(Zs - 500.0)))]
            for z, e, (q, se), gr in zip(Zs, es, qs, gsr): say(f'| {z:g} | {q:.3e} | {e:+.2f} | {se:.2f} | {gr:.3f} |')
            say(f'\nMean abs deviation of <Omega^2>: {np.abs(es).mean():.2f} % (150-1950 um: {np.abs(es[Zs >= 150]).mean():.2f} %), largest {np.abs(es).max():.2f} % at {Zs[int(np.argmax(np.abs(es)))]:g} um.\n')
            if a.NS2 and os.path.exists(f'{a.out}/kernel/gates_pshallow_mie5_mu{mu:g}_N{a.NS2}_w31.5.npz'):
                R2 = load(a.out, f'_mie5_mu{mu:g}', a.NS2, a.ND); r1, r2 = R['matched900'], R2['matched900']
                say(f'Ordinates, thin slab: N = {a.NS2} over N = {a.NS}, minus 1, in % per gate, <Omega^2> (signal): ' + ' '.join(f'{z:g}: {100 * (x / y - 1):+.2f} ({100 * (g / h - 1):+.2f})' for z, x, y, g, h in zip(r1['Z'], r2['q'][:, 0], r1['q'][:, 0], r2['G0'], r1['G0'])) + '\n')
            sv[f'mu{mu}/Z'] = Zs; sv[f'mu{mu}/err'] = es; sv[f'mu{mu}/G0ratio'] = gsr; sv[f'mu{mu}/q_mc'] = np.array([x[0] for x in qs]); sv[f'mu{mu}/se'] = np.array([x[1] for x in qs])
    if a.stage == 'amc':                                                  # blood at alpha 1.7 against its own gated MC (10 Dec 2026)
        f = 'results_mcG12_a17/mcC_GX_blood_zg6000_cap15.npz'; d = np.load(f, allow_pickle=True)
        say('# Blood with the Gegenbauer kernel alpha = 1.7: correlation transfer against the gated MC (compare_cte_pf.py --stage amc)\n')
        say(f'2 mm channel, Poiseuille, 5 mm/s, g = 0.96, 35 /mm, matched backdrop (MC: {f}, 10^7 walk pairs, cap 15 deg). Transfer: gates to 800 um from the 900 um slab')
        say(f'(N = {a.NS}, k to 0.16 /um), from 850 um from the 2 mm slab (N = {a.ND}, k to 0.08 /um), beam weight w = 31.5 um. Entries: <Omega^2> model / MC - 1 in % for each wavenumber grid')
        say('(shallow / deep sets, std = 3 per octave), MC standard error in %; signal: G0 model / MC normalised at 500 um (finest grid).\n')
        grids = list(zip(a.kxs, a.kxd)) if len(a.kxs) == len(a.kxd) else [(a.kxs[-1], a.kxd[-1])]
        say('| gate (um) | <Omega^2> MC (1/s^2) | MC s.e. (%) | ' + ' | '.join(f"{s or 'std'} / {dd or 'std'}" for s, dd in grids) + ' | G0 model / MC (norm.) |'); say('|---|---|---|' + '---|' * (len(grids) + 1))
        cols = []
        for s, dd in grids:
            R = load(a.out, '_gk1.7_mu35', a.NS, a.ND, kxs=s, kxd=dd); Zs, es, qs, gsr = [], [], [], []
            for key, zlo, zhi in (('matched900', 0.0, 825.0), ('matched2000', 825.0, 1975.0)):
                r = R[key]; m = (r['Z'] > zlo) & (r['Z'] <= zhi); Z = r['Z'][m]; q, eq = mc_moments(d, Z, *r['par'])
                Zm = d['Z']; P0 = d['G'].real[:, 0]; half, T, S = r['par']
                dZ = Zm[:, None] - Zm[None, :]; Psm = np.exp(-0.5 * (2 * dZ / S) ** 2 + 12.0 / T * 2 * dZ) @ P0
                Pb = np.array([Psm[np.abs(Zm - zc) <= half + 1e-6].mean() for zc in Z])
                Zs += list(Z); es += list(100 * (r['q'][m, 0] / q - 1)); qs += list(zip(q, 100 * eq / q)); gsr += list(r['G0'][m] / Pb)
            Zs = np.array(Zs); gsr = np.array(gsr); gsr /= gsr[int(np.argmin(abs(Zs - 500.0)))]; cols.append(np.array(es))
        for i, z in enumerate(Zs): say(f'| {z:g} | {qs[i][0]:.3e} | {qs[i][1]:.2f} | ' + ' | '.join(f'{c[i]:+.2f}' for c in cols) + f' | {gsr[i]:.3f} |')
        say('')
        se = np.array([x[1] for x in qs])
        for (s, dd), c in zip(grids, cols):
            say(f"Grid {s or 'std'} / {dd or 'std'}: mean abs deviation {np.abs(c).mean():.2f} % (150-1950 um: {np.abs(c[Zs >= 150]).mean():.2f} %), largest {c[int(np.argmax(np.abs(c)))]:+.2f} % at {Zs[int(np.argmax(np.abs(c)))]:g} um; "
                f"rms of deviation / MC s.e. {np.sqrt(np.mean((c / se) ** 2)):.2f}, mean deviation {c.mean():+.2f} %.")
        sv = dict(Z=Zs, err=np.stack(cols), se=se, q_mc=np.array([x[0] for x in qs]), G0ratio=gsr)
    np.savez(f'{od}/pf_{a.stage}{a.tag}.npz', **sv)
    open(f'{od}/{a.stage}{a.tag}.md', 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
