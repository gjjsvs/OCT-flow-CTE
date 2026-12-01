"""Checks of model D (model_d.py) (CPU; Claude, 1 Dec 2026).

1. Numerics: at tau = 0 in a semi-infinite medium (static, v = 0) R(s) from the eigenvector / FFT evaluation equals the
   double offset integral of the analytic image solution of the 1D diffusion equation with the extrapolated boundary,
   G = (4 pi D sigma)^-1/2 [exp(-(z - z')^2 / 4 D sigma) - exp(-(z + z' + 2 z_b)^2 / 4 D sigma)], same q and clamp.
2. Physics of the decorrelation term: a Monte Carlo of the Doppler phase for walkers with the blood phase function
   (GK alpha 0.49, g 0.96) in uniform shear v = c z, a = K0 tau c, unbounded medium. Summed by parts,
   a Sum_events (s_out - s_in)_x z_event = -a Sum_legs s_x s_z l + [s_x z] at the two ends. In OCT the in and out
   directions are along z (s_x = 0), so only the bulk term -a Sum_legs s_x s_z l counts; its <phi^2> per unit path
   must equal 2 a^2 l2 / 15 (model D's mu_dec = <phi^2> / 2 per unit path), l2 = 1 / (mu_s (1 - g2)). The full sum
   of free walkers (random end directions) is printed too: its end term grows with the random-walk depth.
Usage: python test_model_d.py
"""
import os, sys, math
sys.path.insert(0, os.getcwd())
import numpy as np
from model_d import CorrDiff
from run_model_c import _medium
from phasefn import GK

pdf, med = _medium('blood', 0.49, 2000.0)
zero = lambda z: np.zeros_like(np.asarray(z, float))

# 1. numerics
M = CorrDiff(med.mus, pdf, zero, bottom='static', zbot=40000.0)
R = M.R([0.0])[0]
D, zb, dz = M.D, M.zb, M.dz
zj = M.z[M.med]; qj = M.q[M.med]
print(f'1. D {D:.1f} um, z_b {zb:.0f} um, l* {M.lstar:.0f} um, l2 {M.l2:.0f} um, grid {len(M.z)} nodes')
for s in (2000.0, 4000.0, 6000.0, 8000.0, 12000.0):
    m = zj <= s
    a, b = np.meshgrid(zj[m], zj[m], indexing='ij')
    sig = s - a - b; ok = sig > 0
    sg = np.where(ok, sig, 1.0)
    Gi = (np.exp(-(a - b) ** 2 / (4 * D * sg)) - np.exp(-(a + b + 2 * zb) ** 2 / (4 * D * sg))) / np.sqrt(4 * math.pi * D * sg)
    tr = 1 / (4 * math.pi * D * np.maximum(sg, M.sigma_min))
    Ran = dz * dz * (qj[m][:, None] * qj[m][None, :] * Gi * tr * ok).sum()
    print(f'   s {s:6.0f} um: R model D {R[int(round(s / dz))]:.6e}, image solution {Ran:.6e}, ratio {R[int(round(s / dz))] / Ran:.5f}')

# 2. phase variance in uniform shear
rs = np.random.RandomState(7)
pf = GK.matched(0.49, 0.96)
mus = med.mus * 1e-3
Nw, smax = 40000, 30000.0
s = rs.normal(size=(Nw, 3)); s /= np.linalg.norm(s, axis=1, keepdims=True)
z = np.zeros(Nw); L = np.zeros(Nw); phi = np.zeros(Nw); pb = np.zeros(Nw); a = 1e-3


def rotate(s, ct, ph):
    st = np.sqrt(np.clip(1 - ct * ct, 0, None)); ux, uy, uz = s.T
    den = np.sqrt(np.clip(1 - uz * uz, 1e-12, None))
    nx = st * (ux * uz * np.cos(ph) - uy * np.sin(ph)) / den + ux * ct
    ny = st * (uy * uz * np.cos(ph) + ux * np.sin(ph)) / den + uy * ct
    nz = -st * np.cos(ph) * den + uz * ct
    o = np.stack([nx, ny, nz], 1); return o / np.linalg.norm(o, axis=1, keepdims=True)


nstep = int(smax * mus); rec = []                       # record at fixed event counts, against the mean path length
for k in range(1, nstep + 1):
    ell = -np.log1p(-rs.random_sample(Nw)) / mus
    pb = pb - a * s[:, 0] * s[:, 2] * ell
    z = z + ell * s[:, 2]; L = L + ell
    sn = rotate(s, pf.sample_ct(rs, Nw, np), 2 * math.pi * rs.random_sample(Nw))
    phi = phi + a * (sn[:, 0] - s[:, 0]) * z
    s = sn
    if k % 70 == 0:
        rec.append((L.mean(), (pb ** 2).mean(), (phi ** 2).mean()))
rec = np.array(rec); ks = rec[:, 0]; v = rec[:, 1]; vf = rec[:, 2]
i0 = len(ks) // 3
slope = np.polyfit(ks[i0:], v[i0:], 1)[0]; slf = np.polyfit(ks[i0:], vf[i0:], 1)[0]
print(f'2. <phi^2> per um of path (fit over mean path {ks[i0]:.0f}-{ks[-1]:.0f} um, {Nw} walkers): MC {slope:.4e}, '
      f'model D 2 a^2 l2 / 15 = {2 * a * a * M.l2 / 15:.4e}, ratio {slope / (2 * a * a * M.l2 / 15):.3f}')
print(f'   full sum of free walkers (with the end terms): {slf:.4e} per um, ratio {slf / (2 * a * a * M.l2 / 15):.3f}')
print('   bulk <phi^2> at mean path', ', '.join(f'{k / 1000:.1f} mm: {x:.4f}' for k, x in zip(ks[::4], v[::4])))
