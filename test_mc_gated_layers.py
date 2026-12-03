"""CPU checks of the gated-MC options added 3 Dec 2026 (asked by Gijs): out-of-family flow profiles (--profile skewexp,
blunt3) and a static bottom with its own scattering coefficient (--mus-bottom).
(1) defaults unchanged: the committed mc_gated.py (git HEAD, passed as --old) and the new one give bit-identical G for
    blood, matched and static bottom (same seed, small run);
(2) profiles: MCG.v against kernel_closure.xprofile (the profiles of the exact-model tests);
(3) two-layer free paths: survival probability through the interface, downward and upward, against
    exp(-integral of mus along the ray);
(4) the two-layer code path with mus_bottom equal to mus (up to 1e-12) reproduces the static run of the same seed;
(5) single-scattering limit with two layers (4 um PS, mus 0.05/mm above and 0.025/mm below a 1 mm channel bottom):
    G(Z, 0) against the analytic confocal result with mus(Z) and the layered attenuation.
Usage: python test_mc_gated_layers.py --old <path to the HEAD version of mc_gated.py>
"""
import os, sys, math, argparse, importlib.util, time
sys.path.insert(0, os.getcwd())
import numpy as np
from mc_core import LAM0, NIDX
from phasefn import GK, mie_table
from mc_gated import MCG, pdf_table

p = argparse.ArgumentParser(); p.add_argument('--old', required=True); a = p.parse_args()
spec = importlib.util.spec_from_file_location('mc_gated_old', a.old); OLD = importlib.util.module_from_spec(spec)
spec.loader.exec_module(OLD)
TAUS = np.concatenate([[0], np.logspace(np.log10(2e-6), np.log10(2e-2), 26)])
PFB = GK.matched(0.49, 0.96)
ok_all = True


def report(name, ok, msg):
    global ok_all
    ok_all &= bool(ok)
    print(f'{"PASS" if ok else "FAIL"} {name}: {msg}', flush=True)


# (1) bit-identical defaults
Zp = np.arange(5.0, 1500.0 + 1e-6, 5.0)
for bottom in ('matched', 'static'):
    t0 = time.time()
    o_new = MCG(35.0, Zp, PFB, bottom=bottom).run(TAUS, 2048, 1024, seed=7, cap_deg=15.0, verbose=False)
    o_old = OLD.MCG(35.0, Zp, PFB, bottom=bottom).run(TAUS, 2048, 1024, seed=7, cap_deg=15.0, verbose=False)
    same = all(np.array_equal(o_new[k], o_old[k]) for k in ('G', 'Ggroups', 'Hzmax', 'Hwide', 'W0c'))
    report(f'defaults bit-identical ({bottom})', same, f'max |dG| {np.abs(o_new["G"] - o_old["G"]).max():.3g}, '
           f'G(Z,0) at 1 mm {o_new["P0"][199]:.4g} ({time.time() - t0:.0f} s)')

# (2) profiles
import kernel_closure as KC
z = np.linspace(-50.0, 2050.0, 42001)
for prof in ('skewexp', 'blunt3'):
    M = MCG(35.0, Zp, PFB, profile=prof)
    d = np.abs(M.v(z) - KC.xprofile(prof, 5000.0)(z)).max()
    report(f'profile {prof}', d < 1e-6, f'max |v_MC - v_xprofile| {d:.2g} um/s; max v {M.v(z).max():.2f} um/s, '
           f'at z = {z[np.argmax(M.v(z))]:.0f} um')

# (3) two-layer free paths
M = MCG(35.0, Zp, PFB, bottom='static', mus_bottom=17.5)
rs = np.random.RandomState(3); N = 2000000
for z0, sz, zs in ((1980.0, 0.8, (1995.0, 2010.0, 2040.0, 2080.0)), (2040.0, -0.6, (2010.0, 1995.0, 1985.0, 1970.0))):
    ell = M._flight(rs, np.full(N, z0), np.full(N, sz))
    for zt in zs:
        t = (zt - z0) / sz                                        # path length to depth zt
        lo, hi = sorted((z0, zt))
        od = M.mus * max(0.0, min(hi, M.Dch) - lo) + M.mus2 * max(0.0, hi - max(lo, M.Dch))
        P = float((ell > t).mean()); Pa = math.exp(-od / abs(sz)); se = math.sqrt(Pa * (1 - Pa) / N)
        report(f'flight z0 {z0:g} sz {sz:+g} -> {zt:g}', abs(P - Pa) < 4 * se and Pa > 1e-3,   # Pa > 1e-3: not vacuous
               f'P {P:.5f} analytic {Pa:.5f} (+-{se:.5f}); homogeneous mus would give {math.exp(-M.mus * abs(t)):.5f}')

# (4) two-layer branch with mus2 = mus
Zp2 = np.arange(5.0, 2500.0 + 1e-6, 5.0)
o_s = MCG(35.0, Zp2, PFB, bottom='static').run(TAUS, 1024, 1024, seed=5, cap_deg=15.0, verbose=False)
M = MCG(35.0, Zp2, PFB, bottom='static', mus_bottom=35.0); M.mus2 = M.mus * (1 + 1e-12)
o_l = M.run(TAUS, 1024, 1024, seed=5, cap_deg=15.0, verbose=False)
r = np.abs(o_l['G'] - o_s['G']).max() / np.abs(o_s['G']).max()
report('two-layer branch, mus2 = mus', r < 1e-6, f'max |dG| / max |G| {r:.2g}')

# (5) single scattering with two layers
n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
PFM = mie_table(4.0, n_ps, NIDX, LAM0, cv=0.02)
Zs = np.array([300., 700., 1300., 1700., 2100.]); m1, m2, Dch = 0.05, 0.025, 1000.0
M = MCG(m1, Zs, PFM, Dch=Dch, bottom='static', mus_bottom=m2)
t0 = time.time(); o = M.run(TAUS, 40000, 2048, seed=11, verbose=False)
V = M.w0 ** 2 / 4 + (1 / (M.k * M.w0)) ** 2 * (Zs - M.zf) ** 2
pb = pdf_table(PFM, M.k)[1][-1]
mz = np.where(Zs < Dch, m1, m2) * 1e-3
od = (m1 * np.minimum(Zs, Dch) + m2 * np.maximum(Zs - Dch, 0)) * 1e-3
G0a = mz * pb * M.etendue * np.exp(-2 * od) * M.sig_gate * math.sqrt(2 * math.pi) / (4 * math.pi * V)
rat = o['P0'] / G0a; se = o['sigG'][:, 0].real / o['P0']
report('single scattering, two layers', np.all(np.abs(rat - 1) < 4 * se + 0.01),
       'MC / analytic ' + ' '.join(f'{x:.3f}' for x in rat) + ' (+-' + ' '.join(f'{x:.3f}' for x in se)
       + f') at Z = ' + ' '.join(f'{x:g}' for x in Zs) + f' um, bottom of the upper layer at {Dch:g} um ({time.time() - t0:.0f} s)')
print('ALL PASS' if ok_all else 'SOME CHECKS FAILED')
