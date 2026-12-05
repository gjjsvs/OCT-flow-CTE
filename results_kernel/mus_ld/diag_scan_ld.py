"""Per gate band: the kernel model with the leg-diffusion hybrid (kernel_param_mu.py --ld-hybrid, tag pool11ld) against
the straight model (pool11) at the mu_2 scans' estimates, both with the kappa stored by the scans (no library passes).
Rates of model / own data, the model's mu_2 response, and chi2 per band.

    python results_kernel/mus_ld/diag_scan_ld.py results_kernel/mus_ld/diag_scan_ld.md
"""
import os, sys; sys.path.insert(0, os.getcwd())
import numpy as np
import invert_model_c as IMC
from invert_model_c import load_data, smooth_matrix
import kernel_analyse as KA, kernel_closure as KC, kernel_param as KP, kernel_param_mu as KPM
from ehf_core import rate
from model_b import kernel_cut
from concurrent.futures import ThreadPoolExecutor
IMC.POOL = ThreadPoolExecutor(3)
o = open(sys.argv[1], 'w', encoding='utf-8')
pm = [dict(np.load(f, allow_pickle=True)) for f in KPM.POOL_MOM]
KC.use_case('static'); KA.use_case('static')
M, Zp, taus, _, _, bins = KA.load_all(); sm = smooth_matrix(Zp, 1000.0, 200.0)
G2 = [0, 8.75, 17.5, 26.25, 35]
Kc, fc = KA.kernel_arrays(M, bins, Zp, sm)
Delta = np.load(KA.MCFIT, allow_pickle=True)['Delta']
T = np.load(KA.CTRUE); ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp]); W0ref = np.real(T['G'][ix, 0] - T['G1'][ix, 0])
DS = ('matched', 'musb17.5', 'static')
TRUE = {'matched': 0.0, 'musb17.5': 17.5, 'static': 35.0}
D = {k: load_data(KPM.DATA[k], 3000, 50.0) for k in DS}
r = lambda g: rate(np.abs(g), taus)
RD = {k: r(D[k][2]) for k in DS}
RM, CH = {}, {}
for tag, ld in (('pool11', ()), ('pool11ld', KPM.LD_GRID)):
    grid = KPM.MuGrid([35.0], G2, bins, Zp, sm, 'results_kernel/kc_n26_static', pool=pm, spool=KPM.SPOOL_GRID, ld=ld)
    KMd = KPM.MuModel(Zp, taus, Kc, fc, W0ref, Delta, 'pade', np.zeros(len(Zp))); KMd.E1_kernel = kernel_cut(KMd.pdf, 20.0)
    KMd.setup_mu(grid, W0ref, Delta, 35.0)
    for d in DS:
        R = np.load(f'results_kernel/param/fitpmu_scan_{d}_z3000_K2_{tag}.npz')
        for i, m2 in enumerate(R['m2']):
            KMd.kappa_fixed = R['kappa'][i]; KMd.set_mu(35.0, float(m2))
            Fp = KP.ParamFit(KMd, D[d][2], D[d][3], 2)
            g = Fp.g(R['a'][i])[0]
            RM[(tag, d, float(m2))] = r(g)
            CH[(tag, d, float(m2))] = (((np.abs(g) - D[d][2]) / D[d][3][:, None]) ** 2)[:, 1:].sum(1)
        print(tag, d, 'chi2 from stored a, kappa:', ' '.join(f'{CH[(tag, d, float(m))].sum():.1f}' for m in R['m2']),
              ' scan:', ' '.join(f'{c:.1f}' for c in R['chi2']), flush=True)
B = [(0, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 2250), (2250, 2500), (2500, 2750), (2750, 3000)]
sel = lambda lo, hi: (Zp > lo) & (Zp <= hi)
bm = lambda x, lo, hi: float(np.mean(x[sel(lo, hi)]))
bnames = ' | '.join(f'{lo / 1000:.2f}-{hi / 1000:.2f}' for lo, hi in B)
hdr = '| | ' + bnames + ' | all |\n|---|' + '---|' * (len(B) + 1) + '\n'
hdr0 = '| | ' + bnames + ' |\n|---|' + '---|' * len(B) + '\n'
o.write('# Leg-diffusion hybrid against the straight model, per gate band\n\n'
        'Fits of the mu_2 scans (gates to 3 mm, N_a = 2, mu_1 = 35/mm, kappa at the estimate as stored by the scans); '
        'pool11 = straight model, eleven pooled libraries; pool11ld = the same plus the leg-diffusion difference '
        '(option A, `kernel_param_mu.py --ld-hybrid`). Produced by diag_scan_ld.py.\n\n')
o.write('## chi2 per band at mu_2 = 0 (the scans\' minimum for every data set and both models)\n\n' + hdr)
for d in DS:
    for tag in ('pool11', 'pool11ld'):
        c = CH[(tag, d, 0.0)]
        o.write(f'| {d} {tag} | ' + ' | '.join(f'{c[sel(lo, hi)].sum():.0f}' for lo, hi in B) + f' | {c.sum():.0f} |\n')
o.write('\nNumber of gates per band: ' + ', '.join(f'{int(sel(lo, hi).sum())}' for lo, hi in B)
        + f' (times {D["static"][2].shape[1] - 1} lags each).\n\n')
o.write('## chi2 at the true mu_2 minus chi2 at 0, per band\n\n' + hdr)
for d in ('musb17.5', 'static'):
    for tag in ('pool11', 'pool11ld'):
        c = CH[(tag, d, TRUE[d])] - CH[(tag, d, 0.0)]
        o.write(f'| {d} {tag} | ' + ' | '.join(f'{c[sel(lo, hi)].sum():.0f}' for lo, hi in B) + f' | {c.sum():.0f} |\n')
o.write('\n## 1/e rate, model (fit at mu_2 = 0 to its own data) / data\n\n' + hdr0)
for d in DS:
    for tag in ('pool11', 'pool11ld'):
        o.write(f'| {d} {tag} | ' + ' | '.join(f'{bm(RM[(tag, d, 0.0)] / RD[d], lo, hi):.3f}' for lo, hi in B) + ' |\n')
o.write('\n## 1/e rate, model at the true mu_2 (fit to its own data) / data\n\n' + hdr0)
for d in DS:
    for tag in ('pool11', 'pool11ld'):
        o.write(f'| {d} {tag}, mu_2 = {TRUE[d]:g} | ' + ' | '.join(f'{bm(RM[(tag, d, TRUE[d])] / RD[d], lo, hi):.3f}' for lo, hi in B) + ' |\n')
o.write('\n## Rate response to mu_2: model at mu_2 / model at 0 (fits to the static data); data static or musb17.5 / matched\n\n'
        + hdr0)
for tag in ('pool11', 'pool11ld'):
    for m2 in (17.5, 35.0):
        o.write(f'| {tag}, mu_2 = {m2:g} | ' + ' | '.join(f'{bm(RM[(tag, "static", m2)] / RM[(tag, "static", 0.0)], lo, hi):.3f}' for lo, hi in B) + ' |\n')
for d in ('musb17.5', 'static'):
    o.write(f'| data {d} / matched | ' + ' | '.join(f'{bm(RD[d] / RD["matched"], lo, hi):.3f}' for lo, hi in B) + ' |\n')
o.write('\n## 1/e rate, hybrid / straight at the same data and mu_2 = 0 (each at its own fit)\n\n'
        + hdr0)
for d in DS:
    o.write(f'| {d} | ' + ' | '.join(f'{bm(RM[("pool11ld", d, 0.0)] / RM[("pool11", d, 0.0)], lo, hi):.3f}' for lo, hi in B) + ' |\n')
o.close()
print('done')
