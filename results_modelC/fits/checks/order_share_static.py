import numpy as np
B = [(300, 1000), (1000, 2000), (2000, 2500), (2500, 3000), (3000, 4500), (4500, 6000)]
for lab, fn in (('matched', 'results_mcG12/mcC_GX_blood_zg6000_cap15.npz'), ('static', 'results_mcG12_cases/mcC_GX_blood_static_zg6000_cap15.npz')):
    o = np.load(fn, allow_pickle=True)
    wide = list(np.asarray(o['wide'], float)); coarse = float(o['coarse'])
    print(f'== MC {lab}: thresholds {wide}, coarse {coarse:g} um, Hwide shape {o["Hwide"].shape}')
    for thr in wide:
        Hw = o['Hwide'][wide.index(thr)]
        zc = (np.arange(Hw.shape[0]) + 0.5) * coarse
        row = []
        for b0, b1 in B:
            m = (zc >= b0) & (zc < b1)
            if not m.any(): row.append('-'); continue
            h = Hw[m].sum(0); sh = np.array([h[0], h[1], h[2], h[3], h[4:].sum()]) / h.sum()
            row.append('/'.join(f'{x:.2f}' for x in sh))
        print(f'  thr {thr:g}: n=0/1/2/3/>=4 per band ' + ' | '.join(f'{b0/1e3:g}-{b1/1e3:g}: {r}' for (b0, b1), r in zip(B, row)))
for lab, fn in (('matched', 'results_modelC/deep_blood/modelC_blood_th20_n26.npz'), ('static', 'results_modelC/case_static/modelC_blood_th20_n26.npz')):
    C = np.load(fn); Z = C['Zg']
    print(f'== model C th20 {lab}: |G_n(Z,0)| shares n=1/2/3/>=4')
    for b0, b1 in B:
        m = (Z >= b0) & (Z < b1)
        if not m.any(): continue
        c = np.array([np.abs(C[k][m, 0]).sum() for k in ('G1', 'G2', 'G3', 'G4p')]); 
        print(f'  {b0/1e3:g}-{b1/1e3:g} mm: ' + '/'.join(f'{x:.2f}' for x in c / c.sum()))
