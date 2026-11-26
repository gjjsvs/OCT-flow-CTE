"""Layer peeling with the real-phase-function EHF (ehf_fast), on whole |g(tau)| curves (Claude, 24 Nov 2026).

Unknowns: v at the MC backscattering planes Z_i (every `stride`-th plane). Layer velocities between planes are linear
interpolations, v(0) = 0. Plane i is fitted with v at all shallower planes fixed. Objective per plane:
    chi2_i = Sum_tau ((g_model - g_data) / sigma)^2 + prior
prior: 'none'; 'cont' ((v_i - v_{i-1}) / s)^2; 'smooth' ((v_i - (2 v_{i-1} - v_{i-2})) / s)^2.
Search: grid on [0, vcap] (quadratic spacing) + golden refinement around the best grid point.
Usage: python peel_real.py case prior s [stride] [noise] [zmax]   e.g.  ps5:XM:real smooth 100
       case medium:mode:kernel[:subfolder[:gk_alpha]], e.g. blood:GX:real:results_mcG:0.49 smooth 100 8 0 2000
"""
import sys, math, time, os
import numpy as np
from invert_global import Medium, load, vtrue
from ehf_fast import EHFfast

GR = (math.sqrt(5) - 1) / 2


def peel(med, M, Zp, taus, gd, sig, prior, s, vcap=12000.0, ngrid=25, niter=14):
    n = len(Zp); vp = np.zeros(n); chi = np.zeros(n)
    js = np.round(Zp / med.dz).astype(int) - 1
    for i in range(n):
        def vlayers(vi):
            zk = np.concatenate([[0.0], Zp[:i + 1]]); vk = np.concatenate([[0.0], vp[:i], [vi]])
            return np.interp(med.zc[:js[i] + 1], zk, vk)

        def obj(vi):
            g, _ = M.g1([js[i]], vlayers(vi), [vi], taus)
            r = float(np.sum(((g[0, 1:] - gd[i, 1:]) / sig[i]) ** 2))
            if prior == 'cont' and i >= 1:
                r += ((vi - vp[i - 1]) / s) ** 2
            if prior == 'smooth':
                pred = 2 * vp[i - 1] - vp[i - 2] if i >= 2 else (vp[i - 1] * (i + 1) / i if i == 1 else None)
                if pred is not None:
                    r += ((vi - pred) / s) ** 2
            return r
        grid = vcap * np.linspace(0, 1, ngrid) ** 2
        vals = np.array([obj(x) for x in grid]); ib = int(np.argmin(vals))
        lo, hi = grid[max(ib - 1, 0)], grid[min(ib + 1, ngrid - 1)]
        c1 = hi - GR * (hi - lo); c2 = lo + GR * (hi - lo); f1, f2 = obj(c1), obj(c2)
        for _ in range(niter):
            if f1 < f2: hi, c2, f2 = c2, c1, f1; c1 = hi - GR * (hi - lo); f1 = obj(c1)
            else: lo, c1, f1 = c1, c2, f2; c2 = lo + GR * (hi - lo); f2 = obj(c2)
        fb, xb = min([(vals[ib], grid[ib]), (f1, c1), (f2, c2)])
        vp[i] = xb; chi[i] = fb
    return vp, chi


if __name__ == '__main__':
    case, prior, s = sys.argv[1], sys.argv[2], float(sys.argv[3])
    stride = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    mname, mode, kernel = case.split(':')[:3]
    sub = case.split(':')[3] if len(case.split(':')) > 3 else 'results_mcC'
    alpha = float(case.split(':')[4]) if len(case.split(':')) > 4 else (0.49 if 'gk049' in sub else 1.0)
    zmax = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0          # fit planes with Z <= zmax only (0 = all)
    if mode != 'SELF':
        Zp, taus, gd, sig_mc = load('.', sub, mode, mname, stride)
        if zmax > 0:
            keep = Zp <= zmax; Zp, gd, sig_mc = Zp[keep], gd[keep], sig_mc[keep]
    med = Medium(mname, gk_alpha=alpha, zdata=None if mode == 'SELF' else float(Zp.max()))
    M = med.model(kernel)
    if mode == 'SELF':
        Zp = (np.arange(stride * (1 if mname == 'blood' else 2) - 1, med.nz, stride * (1 if mname == 'blood' else 2)) + 1) * med.dz
        taus = np.concatenate([[0], np.logspace(np.log10(2e-6), np.log10(2e-2), 26)])
        js = np.round(Zp / med.dz).astype(int) - 1
        vl = np.interp(med.zc, np.concatenate([[0], Zp]), np.concatenate([[0], vtrue(Zp)]))
        gd = np.array([M.g1([j], vl[:j + 1], [vtrue(Z)], taus)[0][0] for j, Z in zip(js, Zp)])
        noise = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
        if noise > 0:
            gd = gd + np.random.default_rng(3).normal(0, noise, gd.shape) * (np.arange(gd.shape[1]) > 0)
        sig = np.full(len(Zp), max(noise, 0.005))
    else:
        sig = np.sqrt(sig_mc ** 2 + 0.005 ** 2)
    t0 = time.time()
    vp, chi = peel(med, M, Zp, taus, gd, sig, prior, s)
    e = 100 * (vp - vtrue(Zp)) / 5000
    mz = med.mus * 1e-3 * Zp
    out = []
    for lo, hi in [(0, 2.5), (2.5, 10), (10, 1e9)]:
        m = (mz >= lo) & (mz < hi)
        out.append(f'{np.median(e[m]):+.1f} ({np.sqrt(np.mean(e[m] ** 2)):.1f})' if m.any() else '-')
    bad = np.where(np.abs(e) > 10)[0]
    tag = f"{case.replace(':', '_')}_{prior}{s:g}" + (f"_n{sys.argv[5]}" if mode == 'SELF' and len(sys.argv) > 5 else '') \
        + (f"_z{zmax:g}" if zmax > 0 else '')
    os.makedirs('results_peelreal', exist_ok=True)
    np.savez(f'results_peelreal/peel_{tag}.npz', Z=Zp, v_est=vp, v_true=vtrue(Zp), chi2=chi, mz=mz)
    print(f"{tag}: err % vmax median (rms) by mus z [<2.5, 2.5-10, >10]: {', '.join(out)}; first |err|>10%: "
          f"{(Zp[bad[0]] / 1000 if len(bad) else float('nan')):.3f} mm; median chi2/lag {np.median(chi) / 26:.2f}; {time.time() - t0:.0f} s",
          flush=True)
