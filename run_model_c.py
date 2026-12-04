"""Forward runs of model C (model_c_path.py: wide events to all orders) for PS 5/mm, PS 10/mm and blood, true flow
profile, for one or more split angles theta_c (Claude, 27 Nov 2026).

Stages (default 'all' runs them as separate processes and then combines):
  n1     CPU: n = 1 term = model A (ehf_delay, Gaussian-cumulant delay) with the forward kernel b_<theta_c, and the
         plain EHF; -> <out>/n1_<medium>_th<thc>.npz. One process per (medium, theta_c), --jobs in parallel.
  wide   GPU: wide-event chains (orders n >= 2); -> <out>/wide_<medium>_th<thc>.npz, plus the pruned path library of
         the first --nstore chains in <out>/paths/paths_<medium>_th<thc>.npz (frozen paths for inversion), checked
         against the run's own histogram of the same chains. One process, serial over media and angles.
  n1lobe CPU: as n1 with the backscatter lobe (PS): D x C(z_m, tau), C = (EHF + lobe) / EHF with the same kernel;
         -> <out>/n1lobe_<medium>_th<thc>.npz. Run as --stage n1lobe; combine --lobe then uses it (-> ..._lobe.npz).
  combine -> <out>/modelC_<medium>_th<thc>.npz: Zg (50 um), taus, G = G1 + G2 + G3 + G4p, G1, G2, G3, G4p, se (tau = 0
         standard errors of G2, G3, G4p), Gehf, thc, mean_order, wide_frac.
The first run (26-27 Nov, theta_c = 60 with G1 taken from results_modelB) is modelC_<medium>.npz; not overwritten.
Usage: python run_model_c.py --media ps5 ps10 blood --thc 60 45 30 20 --jobs 12
       python run_model_c.py --media blood --thc 20 15 --nchain 67108864 --seed 2 --label _n26 --reuse-n1
--label tags the wide/library/modelC files (n1 files are shared, keyed by medium and theta_c only).
--dch/--vmax/--skew set the true profile (invert_global.vprof); runs for other profiles go to their own --out folder,
since the n1 files are keyed by medium and theta_c only. --zmax is the depth of the scattering medium of the model.
--zgate (30 Nov 2026, default zmax): deepest gate. Gates below the medium (matched backdrop) collect the long paths
that turn in the medium: n = 1 delay grid to zgate with turnarounds cut at zmax (ehf_delay.gate_profile zcut; the n = 1
term vanishes within ~50 um below the medium), chain path-length cap Lmax = 2 zgate + 100 (stored in the library),
plain EHF NaN below the medium. With zgate = zmax the output is identical to before (checked bit for bit).
"""
import os, sys, time, argparse, subprocess
import numpy as np


def _medium(name, gk_alpha, zmax):
    from invert_global import Medium
    from ehf_core import NIDX, LAM0
    if name.startswith('blood'):
        from phasefn import GK, _TH
        return GK.matched(gk_alpha, 0.96).pdf(_TH), Medium('blood', gk_alpha, zdata=zmax)
    from phasefn import mie_table
    n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
    return mie_table(4.0, n_ps, NIDX, LAM0, cv=0.02).p, Medium(name)


def _vtrue(a):
    """True profile of the run: invert_global.vprof with --dch, --vmax, --skew (defaults: vtrue)."""
    from invert_global import vprof
    dch, vmax, skew = getattr(a, 'dch', 2000.0), getattr(a, 'vmax', 5000.0), getattr(a, 'skew', 0.0)
    return lambda z: vprof(z, dch, vmax, skew)


def _zgate(a):
    """Deepest gate (um); default the medium depth --zmax. Deeper gates collect long paths that turn above zmax."""
    return getattr(a, 'zgate', None) or a.zmax


def _zcut(a):
    """Turnaround cut at the medium bottom when gates go deeper than the medium (None: default behaviour)."""
    return a.zmax if _zgate(a) > a.zmax else None


def _tag(name, thc, label=''):
    return f'{name}_th{thc:g}{label}'


def _n1_density(a, name, thc, log='', vfun=None, pmap=None):
    """Model A delay densities D (planes Zp, taus, u) with the forward kernel b_<theta_c (profile vfun, default true)."""
    from ehf_delay import EHFdelay
    from model_b import kernel_cut
    vfun = vfun or _vtrue(a)
    t0 = time.time()
    pdf, med = _medium(name, a.gk_alpha, a.zmax)
    taus = np.load(os.path.join(a.ref, f'mcC_GX_{name}{a.suffix}.npz'))['taus']
    v = vfun(med.zc)
    rho, bf = kernel_cut(pdf, thc)
    E = EHFdelay(med.mus, med.g, med.dz, med.nz, kernel=(rho, bf), kind='real')
    step = max(1, int(round(a.dzp / med.dz)))
    js = np.arange(step - 1, int(round(a.zmax / med.dz)), step)
    u = np.arange(-20.0, _zgate(a) + 0.5, 0.5)                  # delay grid to the deepest gate
    Zp = E.Zb[js]
    D = np.zeros((len(js), len(taus), len(u)))
    if pmap is not None:              # pool over planes (deep first); threads are slower than serial here (GIL-bound)
        order = list(range(len(js)))[::-1]
        for i, Di in zip(order, pmap(lambda i: E.delay_density(js[i], v, float(vfun(Zp[i])), taus, u)[0], order)):
            D[i] = Di
    for i, j in enumerate(js):
        if pmap is not None:
            break
        D[i] = E.delay_density(j, v, float(vfun(Zp[i])), taus, u)[0]
        if i % 20 == 0:
            print(f'{name} thc {thc:g} n=1{log} plane {i + 1}/{len(js)}, {time.time() - t0:.0f} s', flush=True)
    return dict(pdf=pdf, med=med, taus=taus, v=v, rho=rho, bf=bf, Zp=Zp, D=D, u=u, t0=t0)


def lobe_factor(pdf, med, kernel, v, vfun_plane, taus, Zl, nang=2, panel=1.0, npan=3, pmap=None):
    """C(Z, tau) = G_lobe / G_plain of the EHF with forward kernel `kernel` (ehf_backscatter.EHFback, panel nodes as
    in iterate_lobe.py) on planes Zl; the lobe is p(pi - psi)/p(pi) of the full phase function pdf (on _TH)."""
    from ehf_backscatter import EHFback, lobe_kernel, panel_nodes
    from phasefn import _TH
    psi = np.pi - _TH[::-1]; prel = pdf[::-1] / pdf[-1]
    nodes = panel_nodes(lobe_kernel(psi, prel), nang=nang, panel=panel, npan=npan)
    EB = EHFback(med.mus, med.g, med.dz, med.nz, kernel=kernel)
    C = np.ones((len(Zl), len(taus)))

    def one(i):
        z = Zl[i]
        j = int(round(z / med.dz)) - 1; vp = float(vfun_plane(z))
        G0 = EB.curve_sep(j, v, vp, taus, 0.0, 0.0)
        GL = np.zeros(len(taus))
        for wt, dx, dy in nodes:
            GL = GL + wt * EB.curve_sep(j, v, vp, taus, dx, dy)
        ok = np.abs(G0) > 1e-9 * abs(G0[0])
        return np.clip(np.where(ok, GL / np.where(ok, G0, 1.0), GL[0] / G0[0]), 0.0, 2.0)
    order = list(range(len(Zl)))[::-1]
    for i, Ci in zip(order, (pmap or map)(one, order)):
        C[i] = Ci
    return C, len(nodes)


def stage_n1(a, name, thc):
    vtrue = _vtrue(a)
    from ehf_delay import gate_profile
    from ehf_fast import EHFfast
    r = _n1_density(a, name, thc)
    med, taus, v, t0 = r['med'], r['taus'], r['v'], r['t0']
    Zg = np.arange(a.dzc, _zgate(a) + 0.1, a.dzc)
    G1 = gate_profile(r['Zp'], r['D'], r['u'], Zg, zcut=_zcut(a))
    Eh = EHFfast(med.mus, med.g, med.dz, med.nz, kernel=med.table)
    # plain EHF (plane model, gate = turnaround): none for gates below the medium (NaN)
    Gehf = np.array([Eh.curve(int(round(z / med.dz)) - 1, v, float(vtrue(z)), taus) if z <= a.zmax + 1e-6
                     else np.full(len(taus), np.nan) for z in Zg])
    np.savez(os.path.join(a.out, f'n1_{_tag(name, thc)}.npz'), Zg=Zg, taus=taus, G1=G1, Gehf=Gehf, thc=thc,
             bf0=r['bf'][0], seconds=time.time() - t0, zmed=a.zmax, zgate=_zgate(a))
    print(f'{name} thc {thc:g} n=1 done in {time.time() - t0:.0f} s', flush=True)


def stage_n1lobe(a, name, thc):
    """n = 1 term with the backscatter lobe: D(z_m, u, tau) x C(z_m, tau), C from lobe_factor on planes every --dzl um
    (C = 1 at z = 0, linear in z). Exact for the u-integral of D at each plane; within a plane the correlation between
    the delay and the arrival angle is left out. -> <out>/n1lobe_<medium>_th<thc>.npz"""
    vtrue = _vtrue(a)
    from ehf_delay import gate_profile
    r = _n1_density(a, name, thc, log=' (lobe run)')
    med, taus, t0 = r['med'], r['taus'], r['t0']
    Zl = np.arange(a.dzl, a.zmax + 0.1, a.dzl)
    C, nn = lobe_factor(r['pdf'], med, (r['rho'], r['bf']), r['v'], vtrue, taus, Zl)
    print(f'{name} thc {thc:g}: lobe factor on {len(Zl)} planes ({nn} nodes), {time.time() - t0:.0f} s; C(tau = 0) at '
          '0.3/1/1.9 mm ' + ' '.join(f'{np.interp(z, Zl, C[:, 0]):.3f}' for z in (300, 1000, 1900)), flush=True)
    Zn = np.concatenate([[0.0], Zl]); Cn = np.concatenate([np.ones((1, len(taus))), C])
    Cp = np.array([[np.interp(z, Zn, Cn[:, t]) for t in range(len(taus))] for z in r['Zp']])
    Zg = np.arange(a.dzc, _zgate(a) + 0.1, a.dzc)
    G1 = gate_profile(r['Zp'], r['D'], r['u'], Zg, zcut=_zcut(a))
    G1L = gate_profile(r['Zp'], r['D'] * Cp[:, :, None], r['u'], Zg, zcut=_zcut(a))
    np.savez(os.path.join(a.out, f'n1lobe_{_tag(name, thc)}.npz'), Zg=Zg, taus=taus, G1=G1, G1L=G1L, lobeZ=Zl,
             lobeC=C, thc=thc, nodes=nn, seconds=time.time() - t0)
    print(f'{name} thc {thc:g} n=1 with lobe done in {time.time() - t0:.0f} s', flush=True)


def stage_wide(a, name, thc):
    vtrue = _vtrue(a)
    from model_c_path import WidePaths
    t0 = time.time()
    pdf, med = _medium(name, a.gk_alpha, a.zmax)
    taus = np.load(os.path.join(a.ref, f'mcC_GX_{name}{a.suffix}.npz'))['taus']
    mus_w = getattr(a, "mus", None) or med.mus                     # --mus: other mu_s (wide stage only)
    C = WidePaths(mus_w, pdf, vtrue, thc_deg=thc, zmed=a.zmax, leg_diff=a.leg_diff, nsub=a.nsub,
                  end_delay=a.end_delay, bf_nr=getattr(a, 'bf_nr', 4001))
    tag = _tag(name, thc, a.label)
    print(f'{tag}: mu_w {C.muw * 1e3:.4f}/mm, wide fraction {C.wide_frac:.5f} (1 - b_f(0) = {1 - C.bf0:.5f}); '
          f'leg_diff {C.leg_diff} (nsub {C.nsub}, D_th {C.Dth * 1e3:.4f} rad^2/mm), end_delay {C.end_delay}', flush=True)
    Lmax = 2 * _zgate(a) + 100.0                                 # path length cap from the deepest gate
    r = C.run(taus, nchain=a.nchain, batch=a.batch, Lmax=Lmax, dZ=a.dZ, seed=a.seed, nstore=a.nstore,
              log=lambda s: print(f'{tag}: {s}, {time.time() - t0:.0f} s', flush=True), checkpoints=a.checkpoints,
              zbelow=getattr(a, "tag_below", None))
    se = r['Hb'].std(axis=0) / np.sqrt(r['Hb'].shape[0])
    extra = dict(H_cp=r['H_cp'], n_cp=r['n_cp']) if 'H_cp' in r else {}
    if 'Hbelow' in r:                            # --tag-below: part of H from paths deeper than zbelow, groups of batches
        extra.update(Hbelow=r['Hbelow'], zbelow=r['zbelow'], Hg=r['Hg'], Hgb=r['Hgb'], ngc=r['ngc'])
    if 'paths' in r:
        args = (r['edges0'], r['dZ'], r['nb'])
        P = r['paths']; Hs = r['Hs'].sum(axis=0)
        if a.lib_chunk > 0:                     # large libraries: chunked evaluation (same result up to rounding)
            ev = lambda Q: C.eval_paths_chunked(Q, vtrue, taus, *args, chunk=a.lib_chunk).sum(axis=0)
        else:
            ev = lambda Q: C.eval_paths(Q, vtrue, taus, *args).sum(axis=0)
        E = ev(P)
        Pp = C.prune_paths(P, *args, frac=a.frac)
        Ep = ev(Pp)
        sc = np.abs(Hs).max()
        extra.update(lib_err_unpruned=np.abs(E - Hs).max() / sc, lib_err_pruned=np.abs(Ep - Hs).max() / sc,
                     lib_vertices=len(P['z']), lib_vertices_pruned=len(Pp['z']), lib_nchain=P['nchain'], Hs=r['Hs'])
        os.makedirs(os.path.join(a.out, 'paths'), exist_ok=True)
        np.savez(os.path.join(a.out, 'paths', f'paths_{tag}.npz'), gid=Pp['gid'].astype(np.int32), n=Pp['n'].astype(np.int16),
                 z=Pp['z'], ell=Pp['ell'], sxo=Pp['sxo'], W=Pp['W'].astype(np.float32), Zg=Pp['Zg'],
                 nchain=Pp['nchain'], edges0=r['edges0'], dZ=r['dZ'], nb=r['nb'], thc=thc, frac=a.frac,
                 leg_diff=a.leg_diff, nsub=a.nsub, end_delay=a.end_delay,
                 mus=mus_w, seed=a.seed, taus=taus, zmed=a.zmax, zgate=_zgate(a), Lmax=Lmax, bf_nr=C.bf_nr,
                 **({'d': Pp['d']} if 'd' in Pp else {}),     # lateral distance per vertex (for mu_s reweighting)
                 **({'zdeep': Pp['zdeep']} if 'zdeep' in Pp else {}))   # leg_diff: deepest point of the incoming leg
        print(f'{tag}: library {len(P["z"])} -> {len(Pp["z"])} vertices; max |eval - run| / max: unpruned '
              f'{extra["lib_err_unpruned"]:.1e}, pruned {extra["lib_err_pruned"]:.1e}', flush=True)
    np.savez(os.path.join(a.out, f'wide_{tag}.npz'), Zc=r['Zc'], H=r['H'], se=se, taus=taus, thc=thc,
             mean_order=r['mean_order'], wide_frac=r['wide_frac'], nchain=a.nchain, dZ=a.dZ, seed=a.seed,
             leg_diff=a.leg_diff, nsub=a.nsub, end_delay=a.end_delay, bf_nr=C.bf_nr,
             seconds=time.time() - t0, **extra)
    print(f'{tag}: wide done in {time.time() - t0:.0f} s, mean wide order (n >= 2) {r["mean_order"]:.2f}', flush=True)


def stage_combine(a, name, thc):
    tag = _tag(name, thc, a.label)
    N = np.load(os.path.join(a.out, f'n1_{_tag(name, thc)}.npz')); W = np.load(os.path.join(a.out, f'wide_{tag}.npz'))
    Zg = N['Zg']
    G1 = N['G1']; out = f'modelC_{tag}.npz'
    if a.lobe:
        NL = np.load(os.path.join(a.out, f'n1lobe_{_tag(name, thc)}.npz'))
        assert np.abs(NL['G1'] - G1).max() <= 1e-9 * np.abs(G1).max()
        G1 = NL['G1L']; out = f'modelC_{tag}_lobe.npz'
    ix = np.array([int(np.argmin(np.abs(W['Zc'] - z))) for z in Zg])
    assert np.allclose(W['Zc'][ix], Zg)
    H = W['H'][:, :, ix]
    G2, G3, G4p = (H[c].T for c in range(3))
    tagged = dict(Gbelow=W['Hbelow'][:, :, ix].sum(axis=0).T, zbelow=W['zbelow']) if 'Hbelow' in W.files else {}
    np.savez(os.path.join(a.out, out), Zg=Zg, taus=N['taus'], G=G1 + G2 + G3 + G4p,
             G1=G1, G2=G2, G3=G3, G4p=G4p, se=W['se'][:, ix], Gehf=N['Gehf'], thc=thc,
             mean_order=W['mean_order'], wide_frac=W['wide_frac'], nchain=W['nchain'], lobe=a.lobe, **tagged)
    print(f'{tag}: combined -> {out}', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--stage', default='all', choices=['all', 'n1', 'n1lobe', 'wide', 'combine'])
    p.add_argument('--media', nargs='+', default=['ps5', 'ps10', 'blood'])
    p.add_argument('--thc', nargs='+', type=float, default=[60.0])
    p.add_argument('--out', default='results_modelC')
    p.add_argument('--ref', default='results_mcG12')
    p.add_argument('--suffix', default='_zg6000_cap15')
    p.add_argument('--zmax', type=float, default=2000.0, help='medium depth (um); matched backdrop below')
    p.add_argument('--zgate', type=float, default=None, help='deepest gate (um), default zmax; deeper gates collect '
                   'long paths that turn above zmax (use a separate --out: n1 files are shared by tag)')
    p.add_argument('--dzp', type=float, default=20.0, help='plane spacing of the n = 1 delay densities')
    p.add_argument('--dzc', type=float, default=50.0, help='gate spacing of the output')
    p.add_argument('--dZ', type=float, default=50.0, help='Z_g bin width of the chains; bins centred on the output grid')
    p.add_argument('--nchain', type=int, default=2 ** 24)
    p.add_argument('--batch', type=int, default=2 ** 16)
    p.add_argument('--nstore', type=int, default=2 ** 22, help='chains kept in the path library (0: none)')
    p.add_argument('--frac', type=float, default=0.999, help='weight fraction kept per Z_g bin in the library')
    p.add_argument('--lib-chunk', type=int, default=0, help='library checks with PathEval in blocks of this many vertices '
                   '(0: eval_paths at once; needed for libraries much larger than 2^22 chains)')
    p.add_argument('--seed', type=int, default=1)
    p.add_argument('--gk-alpha', type=float, default=0.49)
    p.add_argument('--mus', type=float, default=None, help='scattering coefficient (1/mm) of the wide stage (--stage wide only; default that of the medium)')
    p.add_argument('--jobs', type=int, default=12, help='parallel n1 processes')
    p.add_argument('--dzl', type=float, default=50.0, help='plane spacing of the lobe factor (n1lobe)')
    p.add_argument('--lobe', action='store_true', help='combine: use the lobe-corrected n = 1 term (n1lobe files)')
    p.add_argument('--label', default='', help='suffix of the wide/library/modelC file tags (n1 files are shared)')
    p.add_argument('--reuse-n1', action='store_true', help='skip n1 jobs whose output file exists (n1 is deterministic)')
    p.add_argument('--dch', type=float, default=2000.0, help='channel depth of the true profile (um)')
    p.add_argument('--vmax', type=float, default=5000.0, help='maximum velocity of the true profile (um/s)')
    p.add_argument('--skew', type=float, default=0.0, help='profile skew (invert_global.vprof)')
    p.add_argument('--leg-diff', action='store_true', help='narrow-angle diffusion in the mid legs of the chains '
                   '(model_c_path docstring); use a --label of its own')
    p.add_argument('--nsub', type=int, default=8, help='sub-steps per leg with --leg-diff')
    p.add_argument('--end-delay', action='store_true', help='path delay of the dressed in/out legs (n >= 2)')
    p.add_argument('--checkpoints', nargs='*', type=int, default=[], help='chain counts (multiples of --batch) at which '
                   'the running wide histogram is saved too (H_cp, n_cp in the wide file): convergence in the chain number')
    p.add_argument('--tag-below', type=float, default=None, help='depth (um): also save the part of the wide histogram '
                   'from paths that have been deeper (Hbelow, and H / Hbelow in 8 groups of batches, Hg / Hgb, in the wide '
                   'file); H - Hbelow is the same chains\' estimate with the medium cut there (matched backdrop). Off by default')
    p.add_argument('--bf-nr', type=int, default=4001, help='points of the b_f(rho) table on 0-200 um (wide stage); '
                   '40001 removes most of the numerical floor of the beam overlap X (results_modelC/x_floor); default '
                   '4001 as all earlier runs')
    a = p.parse_args()
    os.makedirs(os.path.join(a.out, 'logs'), exist_ok=True)
    pairs = [(m, t) for t in a.thc for m in a.media]
    if a.stage != 'all':
        fn = dict(n1=stage_n1, n1lobe=stage_n1lobe, wide=stage_wide, combine=stage_combine)[a.stage]
        for m, t in pairs:
            fn(a, m, t)
        sys.exit(0)
    t0 = time.time()
    common = ['--out', a.out, '--ref', a.ref, '--suffix', a.suffix, '--zmax', str(a.zmax), '--dzp', str(a.dzp),
              *(['--zgate', str(a.zgate)] if a.zgate else []),
              '--dzc', str(a.dzc), '--dZ', str(a.dZ), '--nchain', str(a.nchain), '--batch', str(a.batch),
              '--nstore', str(a.nstore), '--frac', str(a.frac), '--lib-chunk', str(a.lib_chunk), '--seed', str(a.seed),
              '--gk-alpha', str(a.gk_alpha),
              '--label', a.label, '--dch', str(a.dch), '--vmax', str(a.vmax), '--skew', str(a.skew),
              '--nsub', str(a.nsub), *(['--leg-diff'] if a.leg_diff else []), *(['--end-delay'] if a.end_delay else []),
              *(['--checkpoints', *map(str, a.checkpoints)] if a.checkpoints else []),
              *(['--tag-below', str(a.tag_below)] if a.tag_below is not None else []), '--bf-nr', str(a.bf_nr)]
    env1 = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1')
    logs = os.path.join(a.out, 'logs')
    thc_args = [f'{t:g}' for t in a.thc]
    gpu = subprocess.Popen([sys.executable, '-u', __file__, '--stage', 'wide', '--media', *a.media, '--thc', *thc_args]
                           + common, stdout=open(os.path.join(logs, f'wide{a.label}.log'), 'w'), stderr=subprocess.STDOUT)
    queue = [q for q in pairs if not (a.reuse_n1 and os.path.exists(os.path.join(a.out, f'n1_{_tag(*q)}.npz')))]
    print('n1 jobs:', [_tag(*q) for q in queue], flush=True)
    running = []; codes = {}
    while queue or running:
        while queue and len(running) < a.jobs:
            m, t = queue.pop(0)
            lg = open(os.path.join(logs, f'n1_{_tag(m, t)}.log'), 'w')
            running.append(((m, t), subprocess.Popen([sys.executable, '-u', __file__, '--stage', 'n1', '--media', m,
                                                      '--thc', f'{t:g}'] + common, stdout=lg, stderr=subprocess.STDOUT,
                                                     env=env1)))
        time.sleep(5)
        for item in list(running):
            if item[1].poll() is not None:
                codes[item[0]] = item[1].returncode; running.remove(item)
    gpu.wait()
    print('n1 exit codes', codes, '; wide exit code', gpu.returncode, f'; {time.time() - t0:.0f} s', flush=True)
    if gpu.returncode == 0 and all(c == 0 for c in codes.values()):
        for m, t in pairs:
            stage_combine(a, m, t)
