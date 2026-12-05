"""Chain noise of the leg-diffusion hybrid's rate: the kernel model at the static pool11ld scan's estimates (mu_2 = 0 and
35/mm, kappa as stored) with each leg-diffusion library alone, against the six pooled. At mu_2 = 0 and 35 the hybrid is
the leg-diffusion model alone at every gate, so this is the seed spread of that model (compare
results_kernel/mus/seed_rate_spread.md for the straight static libraries).

    python results_kernel/mus_ld/ld_seed_spread.py results_kernel/mus_ld/ld_seed_spread.md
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
Kc, fc = KA.kernel_arrays(M, bins, Zp, sm)
Delta = np.load(KA.MCFIT, allow_pickle=True)['Delta']
T = np.load(KA.CTRUE); ix = np.array([int(np.argmin(np.abs(T['Zg'] - z))) for z in Zp]); W0ref = np.real(T['G'][ix, 0] - T['G1'][ix, 0])
D = load_data(KPM.DATA['static'], 3000, 50.0)
R = np.load('results_kernel/param/fitpmu_scan_static_z3000_K2_pool11ld.npz')
M2 = [0.0, 8.75, 17.5, 26.25, 35.0]


def model_rates(ld):
    grid = KPM.MuGrid([35.0], M2, bins, Zp, sm, 'results_kernel/kc_n26_static', pool=pm, spool=KPM.SPOOL_GRID, ld=ld)
    KMd = KPM.MuModel(Zp, taus, Kc, fc, W0ref, Delta, 'pade', np.zeros(len(Zp))); KMd.E1_kernel = kernel_cut(KMd.pdf, 20.0)
    KMd.setup_mu(grid, W0ref, Delta, 35.0); out = {}
    for i, m2 in enumerate(R['m2']):
        if float(m2) not in (0.0, 35.0):
            continue
        KMd.kappa_fixed = R['kappa'][i]; KMd.set_mu(35.0, float(m2))
        out[float(m2)] = rate(np.abs(KP.ParamFit(KMd, D[2], D[3], 2).g(R['a'][i])[0]), taus)
    return out


pooled = model_rates(KPM.LD_GRID)
single = []
for p in KPM.LD_GRID:
    single.append(model_rates([p])); print('done', p, flush=True)
B = [(0, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 2250), (2250, 2500), (2500, 2750), (2750, 3000)]
bm = lambda x, lo, hi: float(np.mean(x[(Zp > lo) & (Zp <= hi)]))
o.write('# Seed spread of the leg-diffusion model\'s rate\n\nProduced by ld_seed_spread.py: the kernel model at the static '
        'pool11ld scan\'s estimates (mu_2 = 0 and 35/mm, kappa as stored) with one leg-diffusion library (2^22 chains) '
        'instead of the six pooled; at these mu_2 the hybrid is the leg-diffusion model alone at every gate. Rate of one '
        'library / rate of the six pooled, band means.\n\n')
hdr = '| | ' + ' | '.join(f'{lo / 1000:.2f}-{hi / 1000:.2f}' for lo, hi in B) + ' |\n|---|' + '---|' * len(B) + '\n'
for m2 in (0.0, 35.0):
    o.write(f'## mu_2 = {m2:g}/mm\n\n' + hdr)
    A = np.array([[bm(s[m2] / pooled[m2], lo, hi) for lo, hi in B] for s in single])
    for s, a in zip(KPM.LD_SEEDS, A):
        o.write(f'| seed {s} | ' + ' | '.join(f'{x:.3f}' for x in a) + ' |\n')
    sd = A.std(0, ddof=1)
    o.write('| sd one library | ' + ' | '.join(f'{x:.3f}' for x in sd) + ' |\n')
    o.write('| sd of the pooled six | ' + ' | '.join(f'{x:.3f}' for x in sd / np.sqrt(len(A))) + ' |\n\n')
o.close()
print('done')
