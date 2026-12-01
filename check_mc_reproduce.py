"""Rerun of a gated-MC case with other Hwide thresholds against the original run (Claude, 1 Dec 2026).

Same arguments and seed give the same walks, so G, P0 and the Hwide counts at the thresholds both runs share must
agree (to rounding of the GPU sums). Usage: python check_mc_reproduce.py <new mcC_GX npz> <reference mcC_GX npz>
"""
import sys
import numpy as np
A, B = np.load(sys.argv[1], allow_pickle=True), np.load(sys.argv[2], allow_pickle=True)
sc = np.abs(B['G']).max()
print(f'G: max |diff| / max {np.abs(A["G"] - B["G"]).max() / sc:.1e}; P0: max rel diff '
      f'{np.max(np.abs(np.real(A["P0"]) - np.real(B["P0"])) / np.maximum(np.abs(np.real(B["P0"])), 1e-300)):.1e}')
for t in sorted(set(np.asarray(A['wide'], float)) & set(np.asarray(B['wide'], float))):
    ha = A['Hwide'][list(np.asarray(A['wide'], float)).index(t)]; hb = B['Hwide'][list(np.asarray(B['wide'], float)).index(t)]
    print(f'Hwide at {t:g} deg: max |diff| / max {np.abs(ha - hb).max() / np.abs(hb).max():.1e}')
