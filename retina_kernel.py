"""Screen kernel of a Gegenbauer-kernel (GK) phase function for the retina scripts (Claude, 7 Dec 2026).

Used by retina_field.py and retina_model_r.py with --kernel gk. The thin vessel is a Gaussian phase screen whose
power spectrum is the small-angle part of the phase function p(theta) (paraxial: Q = k sin(theta), dOmega =
d^2Q / (k^2 cos(theta))). Scattering beyond the cut angle theta_c (backward hemisphere included) does not enter the
screen; it is counted as loss, an amplitude factor exp(-(1 - f_in) sigma^2 / 2) with sigma^2 = mus l(x), where f_in
is the fraction of the scattering within theta_c. The screen itself has phase variance f_in sigma^2 and correlation

    b(rho) = int_{theta < theta_c} p J0(k rho sin(theta)) dOmega / int_{theta < theta_c} p dOmega     (b(0) = 1)

GK(alpha, gGK) is phasefn.GK (Reynolds-McCormick); gGK is chosen so that the full phase function has mean cosine g.
"""
import math
import numpy as np
from scipy.special import j0
from phasefn import GK, _TH

_trapz = getattr(np, 'trapezoid', None) or getattr(np, 'trapz')


def gk_screen(alpha, g, k, thc_deg):
    """Returns dict: pf (phasefn.GK), fin, S (function of Q^2 on a grid: power spectrum, unnormalised),
    rho, b (radial table of the normalised correlation, b = 0 beyond rho[-1])."""
    pf = GK.matched(alpha, g)
    thc = math.radians(thc_deg)
    w = pf.pdf(_TH) * np.sin(_TH)
    sel = _TH <= thc
    th, ws = _TH[sel], w[sel]
    fin = float(_trapz(ws, th) / _trapz(w, _TH))
    rho = np.concatenate([np.linspace(0, 2, 1001), np.linspace(2, 120, 5901)[1:]])
    b = np.empty(len(rho))
    for i0 in range(0, len(rho), 400):
        r = rho[i0:i0 + 400, None]
        b[i0:i0 + 400] = _trapz(ws[None, :] * j0(k * np.sin(th)[None, :] * r), th, axis=1)
    b /= b[0]

    def S(Q2):
        s = np.sqrt(Q2) / k
        ok = s < math.sin(thc)
        out = np.zeros_like(Q2, dtype=float)
        so = s[ok]
        out[ok] = pf.pdf(np.arcsin(so)) / np.sqrt(1 - so ** 2)
        return out

    return dict(pf=pf, fin=fin, S=S, rho=rho, b=b)


def tissue_layout(H, ta, dz):
    """Static tissue as a stack of thin screens (midpoint rule), shared by retina_field.py and retina_model_r.py.

    Above the vessel: the layer of thickness ta is split into ceil(ta / dz) equal sublayers with a screen at each
    midpoint; returns (zeta, t): distance of each screen above the vessel plane and the thickness it stands for.
    Below: each gap between consecutive planes (0, h_1, h_2, ...; H ascending) is split into ceil(gap / dz) equal
    sublayers with a screen at each midpoint; returns (z, t): depth below the vessel plane and thickness. The plane at
    h lies below all screens with z < h. Phase variance of a screen: mus f_in t.
    """
    H = np.asarray(H, float)
    assert np.all(np.diff(H) > 0) and H[0] >= 0, 'planes must be ascending'
    na = int(math.ceil(ta / dz - 1e-9)) if ta > 0 else 0
    zeta = (np.arange(na) + 0.5) * ta / na if na else np.zeros(0)
    tza = np.full(na, ta / na) if na else np.zeros(0)
    z, tz = [], []
    lo = 0.0
    for h in H:
        gap = h - lo
        if gap > 0:
            n = int(math.ceil(gap / dz - 1e-9))
            z += list(lo + (np.arange(n) + 0.5) * gap / n); tz += [gap / n] * n
        lo = h
    return (zeta, tza), (np.array(z), np.array(tz))
