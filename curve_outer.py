"""Outer iteration of the whole-curve fits: fit with the shapes Phi_Z of a reference, recompute the exact curves of the
correlation transfer at the estimate, refit (CPU, hours per iteration; Claude, 7 Dec 2026).

    python curve_outer.py --profile skew0.8 --dtau 6.7e-5 --start cte:pois --iters 3 --procs 11 --tag o1

Iteration 0: curve_model.py with --shape <start>. Iteration n: run_cte_curve.py at the estimate of iteration n - 1 (sets
slean and mid: gates 100..750 and 900..2300 um, coarser in angle and depth than the validation runs, which changes the
level crossings by about 0.03 %; the parts as separate processes with one thread each, logs in
results_cte/curve/logs), its report, then curve_model.py with the shapes of that solve (gates deeper than 2.3 mm keep the
start's shapes). An interrupted run continues from the files on disk. --also name ..: further profiles solved in the
first iteration's runs (e.g. pois, to compare the lean sets with the full ones).
-> results_cte/curve/outer_<tag>.md"""
import os, sys, glob, time, argparse, subprocess
import numpy as np

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--profile', default='skew0.8'); ap.add_argument('--backdrop', default='matched')
    ap.add_argument('--dtau', type=float, default=6.7e-5); ap.add_argument('--nlag', type=int, default=16)
    ap.add_argument('--start', nargs='+', default=['cte:pois']); ap.add_argument('--iters', type=int, default=3)
    ap.add_argument('--sets', nargs='+', default=['slean:24:10', 'mid:20:20'], help='set:ordinates:cell size (um)')
    ap.add_argument('--tol', type=float, default=1e-8, help='Krylov tolerance (the Laplace inversion amplifies the residual with the path length)')
    ap.add_argument('--procs', type=int, default=11); ap.add_argument('--nalpha', type=int, default=2)
    ap.add_argument('--zmax', type=float, default=2300.0); ap.add_argument('--gmin', type=float, default=0.1)
    ap.add_argument('--basis', default='spline'); ap.add_argument('--lam', type=float, default=1.0)
    ap.add_argument('--also', nargs='*', default=[]); ap.add_argument('--extra', nargs='*', default=[], help='further options of curve_model.py, without the dashes (eps=0.02)')
    ap.add_argument('--out', default='results_cte'); ap.add_argument('--tag', default='o1')
    a = ap.parse_args(); od = f'{a.out}/curve'; os.makedirs(f'{od}/logs', exist_ok=True); bd = a.backdrop
    env = dict(os.environ, MKL_NUM_THREADS='1', OMP_NUM_THREADS='1'); py = sys.executable

    def fit(it, specs):
        tag = f'{a.tag}it{it}'; bn = f'spl200' if a.basis == 'spline' else 'K4'
        f = f'{od}/fits/fit_{tag}_{a.profile}_{bd}_{"+".join(x.replace(":", "-") for x in specs)}_dt{1e6 * a.dtau:g}_{bn}.npz'
        if not os.path.exists(f):
            cmd = [py, 'curve_model.py', '--profiles', a.profile, '--backdrop', bd, '--shape', *specs, '--dtau', str(a.dtau), '--nlag', str(a.nlag), '--zmax', str(a.zmax),
                   '--gmin', str(a.gmin), '--basis', a.basis, '--lam', str(a.lam), '--tag', tag] + [y for x in a.extra for y in ('--' + x.split('=')[0], x.split('=')[1])]
            subprocess.run(cmd, check=True, env=env)
        return f

    def solve(it, prof_file):
        tag = f'{a.tag}it{it}'; cases = [f'est:{bd}'] + ([f'{x}:{bd}' for x in a.also] if it == 1 else [])
        for spec in a.sets:
            st, N, dz = spec.split(':'); nm = f'{st}_N{N}_{tag}'
            if os.path.exists(f'{od}/curve_{nm}.npz'): continue
            t0 = time.time(); procs = []
            for i in range(a.procs):
                if os.path.exists(f'{od}/c_{nm}_p{i}of{a.procs}.npz'): continue
                log = open(f'{od}/logs/c_{nm}_p{i}of{a.procs}.log', 'a')
                procs.append(subprocess.Popen([py, 'run_cte_curve.py', '--stage', 'solve', '--set', st, '--N', N, '--dz', dz, '--tol', str(a.tol), '--cases', *cases, '--prof', f'est={prof_file}',
                                               '--nalpha', str(a.nalpha), '--part', f'{i}/{a.procs}', '--tag', tag], env=env, stdout=log, stderr=subprocess.STDOUT))
            rc = [p.wait() for p in procs]; assert not any(rc), f'solve {nm}: exit codes {rc}'
            with open(f'{od}/logs/report_{nm}.log', 'w') as log:
                subprocess.run([py, 'run_cte_curve.py', '--stage', 'report', '--set', st, '--N', N, '--tag', tag, '--prof', f'est={prof_file}'], check=True, env=env, stdout=log)
            print(f'   iteration {it}, set {st} (N = {N}, cells {dz} um): {time.time() - t0:.0f} s', flush=True)
        return [f'cte:est:{tag}']

    rows = []; f = fit(0, a.start); specs = a.start
    for it in range(a.iters + 1):
        if it > 0: specs = solve(it, f) + a.start; f = fit(it, specs)
        d = np.load(f); b = d['bands']; rows.append((it, ' '.join(specs), d))
        print(f'iteration {it}: chi2 / n {float(d["chi2"]) / int(d["n"]):.2f} (true {float(d["chi2_true"]) / int(d["n"]):.2f}); ' + ' | '.join(f'{m:+.1f} ({r:.1f})' for m, r in b) + f'; v_max {d["v_est"].max():.0f}', flush=True)
    L = [f'# Outer iteration of the whole-curve fit: {a.profile}, {bd} backdrop, lags n x {1e6 * a.dtau:g} us (curve_outer.py, tag {a.tag})', '',
         f'Gates 100-{a.zmax:g} um, g >= {a.gmin:g}, basis {a.basis}. Iteration 0: shapes {" ".join(a.start)}; iteration n: shapes of the exact curves at the estimate of iteration n - 1 (sets {", ".join(a.sets)} as set:ordinates:cell size, tolerance {a.tol:g}).',
         'chi2 / n of the fit and of the true profile with the iteration\'s shapes; errors: median (rms) of v_est - v_true in % of v_max per depth band; change: rms over 0-2 mm of v_est against the previous iteration, % of v_max.', '',
         '| iteration | shapes | chi2 / n | of the true profile | 0-0.5 mm | 0.5-1 | 1-1.5 | 1.5-2 | v_max est | change |', '|---|---|---|---|---|---|---|---|---|---|']
    for i, (it, sp, d) in enumerate(rows):
        ch = '' if i == 0 else f'{100 * float(np.sqrt(np.mean((d["v_est"] - rows[i - 1][2]["v_est"]) ** 2))) / 5000.0:.2f}'
        L.append(f'| {it} | {sp} | {float(d["chi2"]) / int(d["n"]):.2f} | {float(d["chi2_true"]) / int(d["n"]):.2f} | ' + ' | '.join(f'{m:+.1f} ({r:.1f})' for m, r in d['bands']) + f' | {d["v_est"].max():.0f} | {ch} |')
    open(f'{od}/outer_{a.tag}.md', 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n'); print('\n'.join(L))
