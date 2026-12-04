"""Per gate band: 1/e rates of the three MC data sets and of the kernel model (eleven pooled libraries) at the scans'
estimates; the model's mu_2 response against the data's."""
import os, sys; sys.path.insert(0, os.getcwd())
import numpy as np
import invert_model_c as IMC
from invert_model_c import load_data, smooth_matrix
import kernel_analyse as KA, kernel_closure as KC, kernel_param as KP, kernel_param_mu as KPM
from ehf_core import rate
from concurrent.futures import ThreadPoolExecutor
IMC.POOL = ThreadPoolExecutor(4)
o = open(sys.argv[1], 'w', encoding='utf-8')
pm = [dict(np.load(f, allow_pickle=True)) for f in KPM.POOL_MOM]
KC.use_case('static'); KA.use_case('static')
M, Zp, taus, _, _, bins = KA.load_all(); sm = smooth_matrix(Zp, 1000.0, 200.0)
grid = KPM.MuGrid([35.0], [0, 8.75, 17.5, 26.25, 35], bins, Zp, sm, 'results_kernel/kc_n26_static', pool=pm, spool=KPM.SPOOL_GRID)
Kc, fc = KA.kernel_arrays(M, bins, Zp, sm)
Delta = np.load(KA.MCFIT, allow_pickle=True)['Delta']
T = np.load(KA.CTRUE); ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp]); W0ref = np.real(T['G'][ix, 0] - T['G1'][ix, 0])
from model_b import kernel_cut
KMd = KPM.MuModel(Zp, taus, Kc, fc, W0ref, Delta, 'pade', np.zeros(len(Zp))); KMd.E1_kernel = kernel_cut(KMd.pdf, 20.0)
KMd.setup_mu(grid, W0ref, Delta, 35.0)
DS = ('matched', 'musb17.5', 'static')
D = {k: load_data(KPM.DATA[k], 3000, 50.0) for k in DS}
r = lambda g: rate(np.abs(g), taus)
RD = {k: r(D[k][2]) for k in DS}
RM, CH = {}, {}
for d in DS:
    R = np.load(f'results_kernel/param/fitpmu_scan_{d}_z3000_K2_pool11.npz')
    for i, m2 in enumerate(R['m2']):
        KMd.kappa_fixed = R['kappa'][i]; KMd.set_mu(35.0, float(m2))
        Fp = KP.ParamFit(KMd, D[d][2], D[d][3], 2)
        g = Fp.g(R['a'][i])[0]
        RM[(d, float(m2))] = r(g)
        CH[(d, float(m2))] = (((np.abs(g) - D[d][2]) / D[d][3][:, None]) ** 2)[:, 1:].sum(1)
B = [(1000, 1500), (1500, 2000), (2000, 2250), (2250, 2500), (2500, 2750), (2750, 3000)]
bm = lambda x, lo, hi: float(np.mean(x[(Zp > lo) & (Zp <= hi)]))
o.write('band (mm)            ' + ' '.join(f'{lo / 1000:.2f}-{hi / 1000:.2f}' for lo, hi in B) + '\n')
o.write('data rate / matched data:\n')
for d in ('musb17.5', 'static'):
    o.write(f'  {d:9s}          ' + ' '.join(f'{bm(RD[d] / RD["matched"], lo, hi):9.3f}' for lo, hi in B) + '\n')
o.write('model (fit at mu_2 = 0, own data) / its data:\n')
for d in DS:
    o.write(f'  {d:9s}          ' + ' '.join(f'{bm(RM[(d, 0.0)] / RD[d], lo, hi):9.3f}' for lo, hi in B) + '\n')
o.write('model at the true mu_2 (fit to own data) / its data:\n')
for d, mt in (('matched', 0.0), ('musb17.5', 17.5), ('static', 35.0)):
    o.write(f'  {d:9s} mu_2={mt:4.1f} ' + ' '.join(f'{bm(RM[(d, mt)] / RD[d], lo, hi):9.3f}' for lo, hi in B) + '\n')
o.write('model response (fits to the static data): rate at mu_2 / rate at 0:\n')
for m2 in (17.5, 35.0):
    o.write(f'  mu_2 = {m2:4.1f}        ' + ' '.join(f'{bm(RM[("static", m2)] / RM[("static", 0.0)], lo, hi):9.3f}' for lo, hi in B) + '\n')
o.write('chi2 at the true mu_2 minus chi2 at 0 (own data), per band:\n')
for d, mt in (('musb17.5', 17.5), ('static', 35.0)):
    dc = CH[(d, mt)] - CH[(d, 0.0)]
    o.write(f'  {d:9s}          ' + ' '.join(f'{dc[(Zp > lo) & (Zp <= hi)].sum():9.1f}' for lo, hi in B)
            + f'   (shallower than 1 mm: {dc[Zp <= 1000].sum():.1f})\n')
