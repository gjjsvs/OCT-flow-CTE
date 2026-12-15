"""Driver for the coherence-gated OCT Monte Carlo (mc_gated.py, junction estimator).

Output: <out>/mcC_GX_<medium>[_static].npz  (GX = gated, exact kinematics, real phase function), loadable with
        invert_global.load(base, '<out>', 'GX', '<medium>[_static]', stride), plus a log of run statistics.
Media (same as mc_stageC): ps5, ps10 (4 um PS, Mie, g = 0.925), blood (Gegenbauer kernel, alpha from --gk-alpha,
g = 0.96, mus = 35/mm). Beam w0 = 30 um at zf = 1000 um, 2 mm channel, parabolic flow vmax = 5 mm/s.
Source: Gaussian spectrum, FWHM --dlam (um) around 1.31 um -> |gamma_c|^2 FWHM 4.0 um in depth for 0.100 um.
Bottom: --bottom matched (index-matched, non-scattering) or static (same scattering medium, no motion).
Channel: --dch (depth, um), --vmax (um/s), --skew (asymmetric profile, invert_global.vprof); tags _D<dch>, _v<mm/s>,
_skew<s> when not the defaults (2000 um, 5 mm/s, 0).
--profile skewexp | blunt3: out-of-family test profiles (kernel_closure.xprofile), tag _<profile>; --mus-bottom (1/mm,
with --bottom static): static bottom with another scattering coefficient, tag _musb<x> (3 Dec 2026, asked by Gijs).
--ps-d: diameter of the PS spheres (um; default 4), tag _d<d> after the medium (8 Dec 2026, asked by Gijs: 5 um).

--check: single-scattering limit (PS, mus = 0.05/mm): G(Z,0) against the analytic confocal result and g(tau)
         against the EHF transit decay. Run this first on a new machine/library version.
--pconst: diagnostic only; the junction uses p(180 deg) for every turn angle (direction-independent backscatter,
          as in the EHF and the plane-model MC).
Usage: python run_mc_gated.py [--media ps5 ps10 blood] [--nphot 10000000] [--batch 32768] [--bottom matched]
          [--gk-alpha 0.49] [--dlam 0.1] [--out results_mcG] [--check] [--pconst] [--cpu]
"""
import os, time, math, argparse
import numpy as np
from ehf_core import get_xp
from mc_core import LAM0, NIDX
from phasefn import GK, mie_table
from mc_gated import MCG

p = argparse.ArgumentParser()
p.add_argument('--media', nargs='+', default=['ps5', 'ps10', 'blood'])
p.add_argument('--nphot', type=int, default=10000000)
p.add_argument('--batch', type=int, default=32768)
p.add_argument('--bottom', default='matched', choices=['matched', 'static'])
p.add_argument('--gk-alpha', type=float, default=0.49)
p.add_argument('--blood-g', type=float, default=0.96)
p.add_argument('--dlam', type=float, default=0.100)
p.add_argument('--dch', type=float, default=2000.0, help='channel depth (um); scatterers below follow --bottom')
p.add_argument('--vmax', type=float, default=5000.0, help='maximum velocity (um/s)')
p.add_argument('--skew', type=float, default=0.0, help='profile (1 - u^2)(1 - skew u), u = 2z/dch - 1, max vmax')
p.add_argument('--profile', default='poly', choices=['poly', 'skewexp', 'blunt3'],
               help='poly: (1 - u^2)(1 - skew u); skewexp, blunt3: kernel_closure.xprofile; all with maximum vmax')
p.add_argument('--mus-bottom', type=float, default=None, help='scattering coefficient below the channel (1/mm), --bottom static only')
p.add_argument('--ps-d', type=float, default=4.0, help='diameter of the PS spheres of the media ps<mus> (um); tag _d<d> when not 4')
p.add_argument('--dzj', type=float, default=5.0)
p.add_argument('--cap-deg', type=float, default=0.0, help='cap the junction phase function at p(cap_deg) for turns below cap_deg (removes spikes; 0 = off)')
p.add_argument('--zgmax', type=float, default=2000.0, help='deepest gate depth tallied (um); paths up to ~2*zgmax')
p.add_argument('--out', default='results_mcG')
p.add_argument('--seed', type=int, default=1)
p.add_argument('--tilt', type=float, default=0.0, help='tilt of the beam from the channel normal, along the flow, inside the medium (deg); tag _tilt<t>; with --check: the single-scattering check at this tilt')
p.add_argument('--wide', nargs='+', type=float, default=[30.0, 60.0, 90.0], help='angle thresholds (deg) of the Hwide tally (signal by number of events above each); counting only, the walks do not change')
p.add_argument('--check', action='store_true')
p.add_argument('--pconst', action='store_true')
p.add_argument('--cpu', action='store_true')
a = p.parse_args()
xp = get_xp(a.cpu)
os.makedirs(a.out, exist_ok=True)
TAUS = np.concatenate([[0], np.logspace(np.log10(2e-6), np.log10(2e-2), 26)])
n_ps = 1.5725 + 0.0031080 / LAM0 ** 2 + 0.00034779 / LAM0 ** 4
PF_MIE = mie_table(a.ps_d, n_ps, NIDX, LAM0, cv=0.02)
log = open(os.path.join(a.out, 'run_mc_gated.log'), 'a', encoding='utf-8')


def say(s):
    print(s, flush=True); log.write(s + '\n'); log.flush()


def check():
    from ehf_fast import EHFfast
    from invert_global import vtrue
    from mc_gated import pdf_table
    Zp = np.array([200., 600., 1000., 1400., 1800.]); mus = 0.05
    M = MCG(mus, Zp, PF_MIE, dlam=a.dlam, xp=xp, tilt=a.tilt)
    t0 = time.time(); o = M.run(TAUS, 400000, 8192, verbose=False)
    V = M.w0 ** 2 / 4 + (1 / (M.k * M.w0)) ** 2 * (Zp - M.zf) ** 2
    pb = pdf_table(PF_MIE, M.k)[1][-1]
    G0a = mus * 1e-3 * pb * M.etendue * np.exp(-2 * mus * 1e-3 * Zp) * M.sig_gate * math.sqrt(2 * math.pi) / (4 * math.pi * V)
    say(f'CHECK single scattering ({time.time() - t0:.0f} s): G(Z,0) MC/analytic ' +
        ' '.join(f'{x:.3f}' for x in o['P0'] / G0a) + '  (+-' + ' '.join(f'{x:.3f}' for x in o['sigG'][:, 0].real / o['P0']) + ')')
    if a.tilt:                                              # Doppler shift of the single-scattered light: arg g = -2 k sin(tilt) v(Z cos(tilt)) tau
        th = math.radians(a.tilt); jt = 8; g = o['G'] / o['G'][:, :1]
        wd = -np.angle(g[:, jt]) / TAUS[jt]; ws = 2 * M.k * math.sin(th) * np.array([float(vtrue(z * math.cos(th))) for z in Zp])
        say(f'CHECK tilt {a.tilt:g} deg: Doppler frequency -arg g / tau at {TAUS[jt]:.1e} s, MC / 2 k sin(tilt) v(Z cos(tilt)): ' + ' '.join(f'{x:.4f}' for x in wd / ws)
            + '; |g| there: ' + ' '.join(f'{x:.4f}' for x in abs(g[:, jt])))
        return
    E = EHFfast(1e-9, 0.9, 10.0, 200)
    dev = []
    for i, z in enumerate(Zp):
        j = int(round(z / 10)) - 1; v = float(vtrue(z))
        gm, _ = E.g1([j], np.full(j + 1, v), [v], TAUS)
        gmc = np.abs(o['G'][i]) / abs(o['G'][i, 0])
        dev.append(np.max(np.abs(gmc - gm[0])))
    say('CHECK g(tau) max |MC - EHF| per depth: ' + ' '.join(f'{x:.3f}' for x in dev) + '  (expect < 0.02)')


if a.check:
    check()

for name in a.media:
    if name == 'blood':
        pf = GK.matched(a.gk_alpha, a.blood_g); mus = 35.0; dz = 5.0
    else:
        pf = PF_MIE; mus = float(name[2:]); dz = 10.0
    Zp = np.arange(dz, a.zgmax + 1e-6, dz)
    tag = name + (f'_d{a.ps_d:g}' if name != 'blood' and a.ps_d != 4.0 else '') + ('_static' if a.bottom == 'static' else '') + ('_pconst' if a.pconst else '')         + (f'_D{a.dch:g}' if a.dch != 2000.0 else '') + (f'_v{a.vmax / 1000:g}' if a.vmax != 5000.0 else '')         + (f'_skew{a.skew:g}' if a.skew != 0.0 else '')         + (f'_{a.profile}' if a.profile != 'poly' else '')         + (f'_musb{a.mus_bottom:g}' if a.mus_bottom is not None else '')         + (f'_zg{a.zgmax:g}' if a.zgmax != 2000.0 else '') + (f'_cap{a.cap_deg:g}' if a.cap_deg > 0 else '') + (f'_tilt{a.tilt:g}' if a.tilt else '')
    M = MCG(mus, Zp, pf, Dch=a.dch, vmax=a.vmax, skew=a.skew, bottom=a.bottom, dlam=a.dlam, xp=xp, wide=tuple(a.wide),
            profile=a.profile, mus_bottom=a.mus_bottom, tilt=a.tilt)
    if a.pconst:
        pb = float(M.p_of(xp.asarray([-1.0]))[0]); M.p_of = lambda ct: xp.full_like(ct, pb)
    say(f'{tag}: {pf.name if hasattr(pf, "name") else pf}, mus {mus}/mm, bottom {a.bottom}'
        + (f' (mus {a.mus_bottom}/mm)' if a.mus_bottom is not None else '') + f', profile {a.profile}, gate FWHM {M.fwhm_gate:.2f} um, '
        f'{a.nphot} walk pairs, batch {a.batch}')
    t0 = time.time()
    o = M.run(TAUS, a.nphot, a.batch, seed=a.seed + 17 * len(tag) + int(mus), dzj=a.dzj, verbose=True, cap_deg=a.cap_deg)
    o.update(seconds=time.time() - t0, nphot=a.nphot, mus=mus, pf=getattr(pf, 'name', ''), w0=M.w0, zf=M.zf,
             Dch=M.Dch, vmax=M.vmax, skew=M.skew, profile=a.profile, mus_bottom=np.nan if a.mus_bottom is None else a.mus_bottom,
             bottom=a.bottom, dlam=a.dlam, gk_alpha=a.gk_alpha if name == 'blood' else np.nan)
    f = os.path.join(a.out, f'mcC_GX_{tag}.npz'); np.savez(f, **o)
    rel = o['sigG'][:, 0].real / np.maximum(o['P0'], 1e-300)
    say(f'  done in {o["seconds"]:.0f} s -> {f}; first crossings per walk {o["crossings_per_walk"].mean():.0f}, '
        f'pairs per walk {o["pairs_per_walk"]:.0f}; rel. error of G(Z,0) at 0.5/1/1.5/2 mm: ' +
        ' '.join(f'{np.interp(z, Zp, rel):.3f}' for z in (500, 1000, 1500, 2000)) + (f'; at 3/4/6 mm: ' + ' '.join(f'{np.interp(z, Zp, rel):.3f}' for z in (3000, 4000, 6000)) if a.zgmax > 2000 else ''))
log.close()
