"""Forward test of the EHF with angle-dependent backscatter against the gated MC (results_mcG): decorrelation rate
with and without the lobe at a few depths. Usage: python test_backscatter_forward.py ps5 200,500,1000 4/1.0/4
(nodes per config nang/panel_um/nodes_per_panel). Writes nothing; prints one line per depth and config."""
import sys, time, math, numpy as np
from typing import Any
from invert_global import Medium, vtrue
from ehf_backscatter import EHFback, lobe_from_pf, lobe_kernel, panel_nodes
from ehf_core import rate
from phasefn import mie_table
from mc_core import LAM0, NIDX
k = 2 * math.pi * NIDX / LAM0
n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
pf = mie_table(4.0, n_ps, NIDX, LAM0, cv=0.02)
name = sys.argv[1]; zs = [float(x) for x in sys.argv[2].split(',')]
cfgs: list[dict[str, Any]] = [dict(nang=int(a), panel=float(p), npan=int(n)) for a, p, n in (c.split('/') for c in sys.argv[3].split(','))]
med = Medium(name); E = EHFback(med.mus, med.g, med.dz, med.nz, kernel=med.table)
LK = lobe_kernel(*lobe_from_pf(pf, k))
o = np.load(f'results_mcG/mcC_GX_{name}.npz'); taus = o['taus']
rm = rate(np.abs(o['G']) / np.abs(o['G'][:, :1]), taus)
for z in zs:
    j = int(round(z / med.dz)) - 1; vp = float(vtrue(z)); m = np.argmin(abs(o['Z'] - z))
    G0 = E.curve_sep(j, vtrue(med.zc), vp, taus, 0, 0); r0 = rate((abs(G0) / abs(G0[0]))[None], taus)[0]
    for c in cfgs:
        E.nodes = panel_nodes(LK, **c); t0 = time.time()
        G = E.curve(j, vtrue(med.zc), vp, taus); rx = rate((abs(G) / abs(G[0]))[None], taus)[0]
        print(f'{name} {z:.0f} {c}: MC {rm[m]:.1f} EHF {r0:.1f} EHF+lobe {rx:.1f}  MC/EHF {rm[m]/r0:.3f}  MC/EHF+lobe {rm[m]/rx:.3f}  power {G[0]/G0[0]:.3f}  ({time.time()-t0:.0f} s)', flush=True)
