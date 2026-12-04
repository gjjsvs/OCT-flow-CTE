"""Smoothing over gates as a cause of the model's excess at 2-2.25 mm: the kernel model (eleven pooled libraries) at the static scan's
estimates with half the smoothing window and with none, against the fits' window (the sd lines of the output are meaningless here)."""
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
Kc, fc = KA.kernel_arrays(M, bins, Zp, sm)
Delta = np.load(KA.MCFIT, allow_pickle=True)['Delta']
T = np.load(KA.CTRUE); ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp]); W0ref = np.real(T['G'][ix, 0] - T['G1'][ix, 0])
from model_b import kernel_cut
D = load_data(KPM.DATA['static'], 3000, 50.0)
R = np.load('results_kernel/param/fitpmu_scan_static_z3000_K2_pool11.npz')
M2 = [0.0, 8.75, 17.5, 26.25, 35.0]
PRE = ['results_kernel/kc_n26_static'] + KPM.SPOOL_GRID


def model_rates(grid):
    KMd = KPM.MuModel(Zp, taus, Kc, fc, W0ref, Delta, 'pade', np.zeros(len(Zp))); KMd.E1_kernel = kernel_cut(KMd.pdf, 20.0)
    KMd.setup_mu(grid, W0ref, Delta, 35.0); out = {}
    for i, m2 in enumerate(R['m2']):
        if float(m2) not in (0.0, 35.0):
            continue
        KMd.kappa_fixed = R['kappa'][i]; KMd.set_mu(35.0, float(m2))
        out[float(m2)] = rate(np.abs(KP.ParamFit(KMd, D[2], D[3], 2).g(R['a'][i])[0]), taus)
    return out


pooled = model_rates(KPM.MuGrid([35.0], M2, bins, Zp, sm, PRE[0], pool=pm, spool=PRE[1:]))
sm2 = smooth_matrix(Zp, 1000.0, 100.0); sm0 = np.eye(len(Zp))
alt = [model_rates(KPM.MuGrid([35.0], M2, bins, Zp, s_, PRE[0], pool=pm, spool=PRE[1:])) for s_ in (sm2, sm0)]
single = alt
B = [(1000, 1500), (1500, 2000), (2000, 2250), (2250, 2500), (2500, 2750), (2750, 3000)]
bm = lambda x, lo, hi: float(np.mean(x[(Zp > lo) & (Zp <= hi)]))
o.write('band (mm)          ' + ' '.join(f'{lo / 1000:.2f}-{hi / 1000:.2f}' for lo, hi in B) + '\n')
for m2 in (0.0, 35.0):
    o.write(f'mu_2 = {m2:g}: model rate with the smoothing width below / with the fit window (200 um x Z / 1 mm), eleven libraries\n')
    A = np.array([[bm(s[m2] / pooled[m2], lo, hi) for lo, hi in B] for s in single])
    for lab, a in zip(['width 100', 'none'], A):
        o.write(f'  {lab:8s}         ' + ' '.join(f'{x:9.3f}' for x in a) + '\n')
    sd = A.std(0, ddof=1)
    o.write(f'  sd one library   ' + ' '.join(f'{x:9.3f}' for x in sd) + '\n')
    o.write(f'  sd of the pooled ' + ' '.join(f'{x:9.3f}' for x in sd / np.sqrt(len(A))) + '\n')
