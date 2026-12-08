"""Whole-curve fits for any channel width, with the outer iteration (CPU; Claude, 8 Dec 2026). Models doc section 12b.

Model as curve_model.py: g(Z, tau; v) = Phi_Z(y), y = <Omega^2>(Z; v) tau^2 / 2, with <Omega^2> = s^T K(Z) s / G0 from
the width-independent kernel (cte_kernel.py sets wshallow / wide, basis 'uni'; invert_cte_wide.py) and the shape Phi_Z
from exact curves of the correlation transfer at finite lag (run_cte_curve.py). The channel width D is an input: the
profile is a spline of v' on [0, D] (invert_cte_wide.WideBasis), gates from 100 um to D - 50 um, or to D + `below` with
blood at rest below the channel.

Shapes: the curve files give Phi at their own gates; a kernel gate between two of them gets the two tables blended
linearly in depth at equal y (the shape is a slow function of the gate; each table carries the second moment of its own
solve, so only the dimensionless shape is transferred). Iteration 0 uses the shapes of --start (default: Poiseuille in
the 2 mm channel, whatever D is); iteration n solves the transfer at the estimate of iteration n - 1 on the sets slean
(gates 100..750 um) and wmid --zmax (gates 800 um to the deepest gate used; static backdrop, i.e. medium at rest beyond
the slab), lags up to the largest one the fit uses, then refits.

    python curve_wide.py --case D1000v10 --dtau 3.3e-5 --iters 2 --procs 11 --tag w1
    python curve_wide.py --case pois_static --dtau 0 --iters 0 --tag chk      (dtau 0: the lags of the MC)
-> results_cte/curve/wide/outer_<tag>.md, fit_<tag>it<n>.npz; solves and logs as run_cte_curve.py (tag <tag>it<n>)."""
import os, sys, math, time, argparse, subprocess
sys.path.insert(0, os.getcwd())
import numpy as np
from cte_kernel import quad
from invert_cte import resid, lm
from invert_cte_wide import MC, profile, uni_coef, load_kernel, WideBasis, fit as fit_ms
from curve_model import Shape, CurveBlock, resample
from curve_shape_mc import curves

TAUS = 2e-6 * 10.0 ** (4 * np.arange(26) / 25)                      # lags of run_cte_curve.py (those of the gated MC)


def gather(sets, d, D, below, margin, blw, zmin):
    """Gates, kernel, G0 and the MC's curves (each kernel set with its own bins and smoothing)."""
    zhi = D + blw if below == 'blood' else D - margin; Z, K, G0, C, Cg = [], [], [], [], []
    for s in sets:
        m = (s['Z'] >= zmin - 1e-6) & (s['Z'] <= zhi + 1e-6)
        if not m.any(): continue
        Z.append(s['Z'][m]); K.append(s['K'][m]); G0.append(s['G0'][m]); c, cg = curves(d, s['Z'][m], *s['par']); C.append(c); Cg.append(cg)
    cat = np.concatenate
    return cat(Z), cat(K), cat(G0), cat(C), cat(Cg)


def shape_from_files(files, key, Zk, gmin_tab=0.02):
    """Shape at the kernel gates Zk from the curve files' tables (case `key`), blended linearly in depth at equal y.
    Returns the Shape and, per gate, the depths of the two tables used."""
    tabs = []
    for f in files:
        d = np.load(f)
        if key + '/g' not in d.files: continue
        for j, z in enumerate(d['Z']):
            try: sh = Shape([(d['taus'], d[key + '/g'][j], d[key + '/q'][j])], gmin=gmin_tab)
            except AssertionError: continue                             # too few usable lags at this gate
            u, f_, P, dP = sh.tab[0]; tabs.append((float(z), u[0], u[-1], P))
    assert len(tabs) >= 2, f'no curves of {key} in {files}'
    tabs.sort(key=lambda t: t[0]); zt = np.array([t[0] for t in tabs]); rows = []; used = []
    for z in Zk:
        i = int(np.clip(np.searchsorted(zt, z + 1e-6) - 1, 0, len(zt) - 2)); a, b = tabs[i], tabs[i + 1]
        t = float(np.clip((z - a[0]) / (b[0] - a[0]), 0.0, 1.0)); lo, hi = max(a[1], b[1]), min(a[2], b[2]); assert hi > lo, f'tables at {a[0]:g} and {b[0]:g} um do not overlap in y'
        u = np.linspace(lo, hi, 48); f_ = (1 - t) * a[3](u) + t * b[3](u)
        rows.append((np.sqrt(2 * np.exp(u)), np.exp(-np.exp(f_)), 1.0)); used.append((a[0], b[0], t))
    return Shape(rows, gmin=0.0, dmin=0.0), used


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='D1000v10', help='an MC run of invert_cte_wide.MC')
    ap.add_argument('--dtau', type=float, default=0.0, help='A-line period (s) at the MC run\'s own velocity; 0: the lags of the MC')
    ap.add_argument('--nlag', type=int, default=16); ap.add_argument('--gmin', type=float, default=0.1); ap.add_argument('--gmax', type=float, default=0.995)
    ap.add_argument('--eps', type=float, default=0.02); ap.add_argument('--nk', type=int, default=10); ap.add_argument('--lam', type=float, default=1.0)
    ap.add_argument('--below', type=float, default=300.0); ap.add_argument('--margin', type=float, default=50.0); ap.add_argument('--zmin', type=float, default=100.0)
    ap.add_argument('--Doff', type=float, default=0.0, help='assumed width minus the true one (um)')
    ap.add_argument('--start', nargs='+', default=['results_cte/curve/curve_shallow_N32.npz', 'results_cte/curve/curve_mid_N20_dz20t8.npz'], help='curve files of the first shapes')
    ap.add_argument('--startkey', default='pois_matched'); ap.add_argument('--iters', type=int, default=2); ap.add_argument('--procs', type=int, default=11)
    ap.add_argument('--sets', nargs='+', default=['slean:24:10', 'wmid:20:20'], help='set:ordinates:cell size (um)')
    ap.add_argument('--tol', type=float, default=1e-8); ap.add_argument('--nalpha', type=int, default=2)
    ap.add_argument('--NS', type=int, default=48); ap.add_argument('--NW', type=int, default=32); ap.add_argument('--w', type=float, default=31.5)
    ap.add_argument('--out', default='results_cte'); ap.add_argument('--tag', default='w1')
    a = ap.parse_args(); oc = f'{a.out}/curve'; od = f'{oc}/wide'; os.makedirs(od, exist_ok=True); os.makedirs(f'{oc}/logs', exist_ok=True)
    env = dict(os.environ, MKL_NUM_THREADS='1', OMP_NUM_THREADS='1'); py = sys.executable
    fmc, D, V, prof, below = MC[a.case]; d = np.load(fmc if os.path.exists(fmc) else '../../../' + fmc, allow_pickle=True); Df = D + a.Doff
    sets = load_kernel(a.out, a.NS, a.NW, a.w); Z, K, G0, C, Cg = gather(sets, d, Df, below, a.margin, a.below, a.zmin)
    vt, dvt = profile(D, V, prof); st = uni_coef(dvt); taus = d['taus']; ng = Cg.shape[1]
    if a.dtau > 0: t = a.dtau * np.arange(1, a.nlag + 1); g = resample(taus, C, t); gg = resample(taus, Cg, t)
    else: t = taus[1:]; g = C[:, 1:]; gg = Cg[:, :, 1:]
    B = WideBasis(Df, a.nk, a.lam); zf = np.linspace(0.0, D, 401); qb = [(i * D / 4, (i + 1) * D / 4) for i in range(4)]
    bandsf = lambda e: [(float(np.median(e[(zf > lo) & (zf < hi)])), float(np.sqrt(np.mean(e[(zf > lo) & (zf < hi)] ** 2)))) for lo, hi in qb]
    sd = 'blood at rest below' if below == 'blood' else 'no backdrop'
    print(f'{a.case}: D {D:g} um (assumed {Df:g}), v_max {V:g} um/s, {sd}; gates {Z[0]:g}-{Z[-1]:g} um ({len(Z)}), lags ' + (f'n x {1e6 * a.dtau:g} us, n = 1..{a.nlag}' if a.dtau else 'of the MC'), flush=True)

    def fit(it, files, key):
        fo = f'{od}/fit_{a.tag}it{it}.npz'
        if os.path.exists(fo): return fo
        sh, used = shape_from_files(files, key, Z)
        with np.errstate(invalid='ignore', divide='ignore'):
            mask = np.isfinite(g) & (g >= a.gmin) & (g <= a.gmax) & np.isfinite(gg).all(1) & (g >= sh.glow[:, None])
            gs_ = np.where(mask, g, 0.5); sig = np.sqrt(np.where(mask, gg.std(1, ddof=1), 0.0) ** 2 / ng + (a.eps * gs_ * np.abs(np.log(gs_))) ** 2)
        blk = CurveBlock(Z, t, np.where(mask, g, 0.5), sig, mask, K, G0, sh); rt = blk.resid_s(st)
        c, f, ib, fs = fit_ms(blk, B, Df); zz = np.linspace(0.0, max(D, Df), 801); ve = B.phi(zf) @ c; s = B.P @ c
        np.savez(fo, z=zz, v_est=B.phi(zz) @ c, v_true=vt(zz), vf=ve, c=c, s=s, basis='uni', chi2=f, chi2_true=float(rt @ rt), n=blk.n, bands=np.array(bandsf(100 * (ve - vt(zf)) / V)),
                 Z=Z, taus=t, g=g, mask=mask, sig=sig, g_fit=blk.model(s)[0], g_true=blk.model(st)[0], tmax=float((mask * t[None, :]).max()), D=D, Dfit=Df, V=V,
                 above=int((blk.model(s)[2] & mask).sum()))
        return fo

    def solve(it, prof_file, tmax):
        tag = f'{a.tag}it{it}'; files = []; zdeep = float(Z[-1])
        for spec in a.sets:
            sn, N, dz = spec.split(':')
            if sn == 'wmid' and zdeep < 800.0 - 1e-6: continue
            if sn == 'slean' and Z[0] > 750.0 + 1e-6: continue
            zopt = ['--zmax', f'{math.ceil(zdeep / 50.0) * 50.0:g}'] if sn == 'wmid' else []
            nm = f'{sn}' + (f'_z{zopt[1]}' if zopt else '') + f'_N{N}_{tag}'; files.append(f'{oc}/curve_{nm}.npz')
            if os.path.exists(files[-1]): continue
            common = ['--set', sn, '--N', N, '--tag', tag, '--prof', f'est={prof_file}', '--taumax', f'{1.001 * tmax:.4e}'] + zopt
            t0 = time.time(); procs = []
            for i in range(a.procs):
                if os.path.exists(f'{oc}/c_{nm}_p{i}of{a.procs}.npz'): continue
                log = open(f'{oc}/logs/c_{nm}_p{i}of{a.procs}.log', 'a')
                procs.append(subprocess.Popen([py, 'run_cte_curve.py', '--stage', 'solve', '--dz', dz, '--tol', str(a.tol), '--cases', 'est:static', '--nalpha', str(a.nalpha),
                                               '--part', f'{i}/{a.procs}'] + common, env=env, stdout=log, stderr=subprocess.STDOUT))
            rc = [p.wait() for p in procs]; assert not any(rc), f'solve {nm}: exit codes {rc}'
            with open(f'{oc}/logs/report_{nm}.log', 'w') as log:
                subprocess.run([py, 'run_cte_curve.py', '--stage', 'report'] + common, check=True, env=env, stdout=log)
            print(f'   iteration {it}, set {sn} (N = {N}, cells {dz} um): {time.time() - t0:.0f} s', flush=True)
        return files

    rows = []; f = fit(0, a.start, a.startkey)
    for it in range(a.iters + 1):
        if it > 0:
            tmax = min(float(TAUS[-1]), 1.05 * float(np.load(f)['tmax'])); tmax = float(TAUS[TAUS >= tmax * (1 - 1e-9)][0]) if tmax < TAUS[-1] else float(TAUS[-1])
            f = fit(it, solve(it, f, tmax), 'est_static')
        r = np.load(f); rows.append(r)
        print(f'iteration {it}: chi2 / n {float(r["chi2"]) / int(r["n"]):.2f} (true {float(r["chi2_true"]) / int(r["n"]):.2f}, n {int(r["n"])}, above the table {int(r["above"])}); '
              + ' | '.join(f'{m:+.1f} ({s_:.1f})' for m, s_ in r['bands']) + f'; v_max {r["vf"].max():.0f}', flush=True)
    L = [f'# Whole-curve fit with the width-independent kernel: {a.case}, D = {D:g} um' + (f' (assumed {Df:g})' if a.Doff else '') + f', {sd} (curve_wide.py, tag {a.tag})', '',
         f'Gates {Z[0]:g}-{Z[-1]:g} um, lags ' + (f'n x {1e6 * a.dtau:g} us (n = 1..{a.nlag}; v_max dtau = {V * a.dtau:.2f} um per A-line)' if a.dtau else 'of the MC') + f', g in [{a.gmin:g}, {a.gmax:g}], spline of v\' with {a.nk} knot intervals, lam {a.lam:g}.',
         f'Iteration 0: shapes of {a.startkey} from {", ".join(os.path.basename(x) for x in a.start)}; iteration n: exact curves at the estimate of iteration n - 1 (sets {", ".join(a.sets)} as set:ordinates:cell size, tolerance {a.tol:g}).',
         'chi2 / n of the fit and of the true profile with the iteration\'s shapes; errors: median (rms) of v_est - v_true in % of v_max per quarter of the channel; change: rms of v_est against the previous iteration, % of v_max.', '',
         '| iteration | points | chi2 / n | of the true profile | 0-0.25 D | 0.25-0.5 D | 0.5-0.75 D | 0.75-1 D | v_max est / true | change |', '|---|---|---|---|---|---|---|---|---|---|']
    for i, r in enumerate(rows):
        ch = '' if i == 0 else f'{100 * float(np.sqrt(np.mean((r["vf"] - rows[i - 1]["vf"]) ** 2))) / V:.2f}'
        L.append(f'| {i} | {int(r["n"])} | {float(r["chi2"]) / int(r["n"]):.2f} | {float(r["chi2_true"]) / int(r["n"]):.2f} | ' + ' | '.join(f'{m:+.1f} ({s_:.1f})' for m, s_ in r['bands']) + f' | {r["vf"].max() / V:.3f} | {ch} |')
    open(f'{od}/outer_{a.tag}.md', 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n'); print('\n'.join(L))
