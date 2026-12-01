import numpy as np
for lab, f in (('matched', 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz'), ('static', 'results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz')):
    o = np.load(f, allow_pickle=True); c = o['cap_lost']; co = float(o['coarse']); zc = (np.arange(len(c)) + 0.5) * co
    print(lab, 'cap_lost (share of weight removed by the 15 deg cap) at', ' '.join(f'{z/1e3:g} mm: {np.mean(c[(zc > z - 100) & (zc < z + 100)]):.3f}' for z in (500, 1000, 1500, 2000, 2500, 3000, 4000, 5000, 5800)))
