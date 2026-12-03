"""v_est - v_true (% of v_max) at single depths 0.9-1.4 mm and the minimum at 0.8-1.5 mm, for the exact-model and MC fits of the
seed ensemble and the earlier seed-2 fits (CPU; 3 Dec 2026). Usage: python results_modelC/fits/checks/dip_depths.py
"""
import os, sys; sys.path.insert(0, os.getcwd())
import numpy as np
F='results_modelC/fits/'
names = ['invc_blood_synthC20s3_zg6000_cap15_C_th20_z3000_n26', 'invc_blood_synthC20s3w200_zg6000_cap15_C_th20_z3000_n26w200',
         'invc_blood_synthC20s3w200_zg6000_cap15_C_th20_z3000_n26w200L24'] + \
        [f'invc_blood_synthC20s3w200_zg6000_cap15_C_th20_z3000_n26w200s{s}' for s in (4,5,6,7)] + \
        ['invc_blood_zg6000_cap15_C_th20_z3000_n26w200'] + [f'invc_blood_zg6000_cap15_C_th20_z3000_n26w200s{s}' for s in (4,5,6,7)]
zs = [900, 1000, 1050, 1100, 1150, 1200, 1300, 1400]
print('fit'.ljust(70), ' '.join(f'{z:>6d}' for z in zs), '  min at')
for n in names:
    R = np.load(F + n + '.npz', allow_pickle=True); z = R['zc']; e = 100*(R['v_est']-R['v_true'])/5000
    m = (z > 800) & (z < 1500); i = np.argmin(np.where(m, e, 1e9))
    print(n[-40:].ljust(70), ' '.join(f'{np.interp(zz, z, e):+6.1f}' for zz in zs), f'  {e[i]:+.1f} at {z[i]:.0f}')
