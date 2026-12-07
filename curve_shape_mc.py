"""Shape of the whole curve g(tau) per gate in the gated MC, against closures built on the second moment.

With y = <Omega^2> tau^2 / 2 (q = <Omega^2> from the small lags, as invert_cte.mc_moments): Gaussian exp(-y); gamma
mixture of Gaussians (1 + c y)^(-1/c) with c fitted to the curve (c = (kurtosis - 3) / 3 if the mixture were exact).
For each gate: the lag at which g crosses the levels 0.9, 0.7, 0.5, 0.3, 0.1 (interpolated in ln(-ln g) against
ln tau), closure / MC - 1 in %. A ratio r of the lags is a factor 1 / r in the velocity scale if the closure were
fitted at that level alone.

    python curve_shape_mc.py [--cases pois skewexp ...] [--gates 100 300 ...] -> results_cte/curve/shape_mc.md
CPU, a minute."""
import os, sys, math, argparse
import numpy as np
from invert_cte import fitq

MCF = {'pois': 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz',
       'skew0.8': 'results_mcG12_cases/mcC_GX_blood_skew0.8_zg6000_cap15.npz',
       'skewexp': 'results_mcG12_cases/mcC_GX_blood_skewexp_zg6000_cap15.npz',
       'blunt3': 'results_mcG12_cases/mcC_GX_blood_blunt3_zg6000_cap15.npz',
       'pois_static': 'results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz',
       'D1000v10': 'results_mcG12_cases/mcC_GX_blood_D1000_v10_zg6000_cap15.npz'}
LEV = np.array([0.9, 0.7, 0.5, 0.3, 0.1])


def curves(d, ZZ, half, T, S):
    """g(tau) per gate bin (real part, smoothed in depth and binned as mc_moments), and the same per group."""
    Z = d['Z']; m = Z <= ZZ[-1] + half + 2.5 * S; Z = Z[m]; G = d['G'].real[m]; Gg = d['Ggroups'].real[:, m]
    dZ = Z[:, None] - Z[None, :]; KZ = np.exp(-0.5 * (2 * dZ / S) ** 2 + 12.0 / T * 2 * dZ); G = KZ @ G; Gg = np.einsum('ij,gjt->git', KZ, Gg)
    out = []; outg = []
    for zc in ZZ:
        dz_ = np.abs(Z - zc); wt = np.where(dz_ < half - 1e-6, 1.0, np.where(dz_ < half + 1e-6, 0.5, 0.0))
        y = wt @ G; out.append(y / y[0]); yg = np.einsum('z,gzt->gt', wt, Gg); outg.append(yg / yg[:, :1])
    return np.array(out), np.array(outg)


def tau_at(taus, g, lev):
    """Lags at which g crosses the levels (first crossing), interpolated in ln(-ln g) against ln tau; nan if not reached."""
    out = np.full(len(lev), np.nan); t = taus[1:]; gg = g[1:]
    for i, L in enumerate(lev):
        k = np.nonzero(gg < L)[0]
        if len(k) == 0 or k[0] == 0: continue
        a, b = k[0] - 1, k[0]
        if not (0 < gg[b] < gg[a] < 1): continue
        fa, fb, fL = (math.log(-math.log(x)) for x in (gg[a], gg[b], L))
        out[i] = math.exp(math.log(t[a]) + (fL - fa) / (fb - fa) * math.log(t[b] / t[a]))
    return out


def tau_closure(q, c, lev):
    y = -np.log(lev) if abs(c) < 1e-9 else (lev ** (-c) - 1) / c
    return np.sqrt(2 * y / q)


def cfit(q, tm):
    """c of the gamma closure that fits the level crossings best (least squares in ln tau), q fixed."""
    ok = np.isfinite(tm); cs = np.linspace(-0.3, 3.0, 3301)
    e = [np.sum(np.log(tau_closure(q, c, LEV[ok]) / tm[ok]) ** 2) for c in cs]
    return float(cs[int(np.argmin(e))])


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--cases', nargs='+', default=list(MCF)); ap.add_argument('--out', default='results_cte/curve')
    ap.add_argument('--gates', type=float, nargs='+', default=[100, 150, 200, 300, 400, 500, 750, 1100, 1500, 1900, 2500, 3100, 4100, 5100])
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    gs = np.load('results_cte/kernel/gates_shallow_N48_w31.5.npz'); gd = np.load('results_cte/kernel/gates_deep_N32_w31.5.npz')
    L = ['# Shape of g(tau) per gate in the gated MC against closures on the second moment (curve_shape_mc.py)', '',
         'Lag at which g crosses a level, closure / MC - 1 in %. Gaussian: exp(-y), y = <Omega^2> tau^2 / 2 with <Omega^2> from the small lags',
         '(1 - g < 0.08). Gamma: (1 + c y)^(-1/c), c fitted to the five crossings. sd: scatter of the MC crossing lag over its eight groups / sqrt(8), in %.', '']
    allc = {}
    for cs in a.cases:
        f = MCF[cs]; d = np.load(f if os.path.exists(f) else '../../../' + f, allow_pickle=True); taus = d['taus']
        L += [f'## {cs}', '', '| gate (um) | c | Gaussian at 0.9 / 0.7 / 0.5 / 0.3 / 0.1 | gamma at 0.9 / 0.7 / 0.5 / 0.3 / 0.1 | sd at 0.5 | lags between 0.9 and 0.1 |', '|---|---|---|---|---|---|']
        for g in (gs, gd):
            sel = [i for i, z in enumerate(g['Z']) if any(abs(z - x) < 1e-6 for x in a.gates)]
            if not sel: continue
            ZZ = g['Z'][sel]; C, Cg = curves(d, ZZ, float(g['half']), float(g['T']), float(g['S']))
            for i, z in enumerate(ZZ):
                q = fitq(taus, C[i]); tm = tau_at(taus, C[i], LEV); c = cfit(q, tm)
                tg = np.array([tau_at(taus, x, LEV) for x in Cg[i]]); sd = 100 * np.nanstd(tg[:, 2], ddof=1) / math.sqrt(len(tg)) / tm[2]
                r0 = 100 * (tau_closure(q, 0.0, LEV) / tm - 1); r1 = 100 * (tau_closure(q, c, LEV) / tm - 1)
                nl = int(np.sum((C[i] < 0.9) & (C[i] > 0.1))); allc[(cs, float(z))] = c
                L.append(f'| {z:.0f} | {c:.3f} | ' + ' / '.join(f'{x:+.1f}' for x in r0) + ' | ' + ' / '.join(f'{x:+.1f}' for x in r1) + f' | {sd:.2f} | {nl} |')
        L.append('')
    L += ['## c per gate across the cases', '', '| gate (um) | ' + ' | '.join(a.cases) + ' |', '|---|' + '---|' * len(a.cases)]
    for z in sorted({k[1] for k in allc}):
        L.append(f'| {z:.0f} | ' + ' | '.join(f'{allc[(cs, z)]:.3f}' if (cs, z) in allc else '' for cs in a.cases) + ' |')
    open(f'{a.out}/shape_mc.md', 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n'); print('\n'.join(L))
