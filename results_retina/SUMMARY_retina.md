# Retina regime: thin vessels over static tissue (model R), first step (7 Dec 2026)

Question (Gijs, 7 Dec 2026): for slow flow in retinal capillaries and arterioles/venules over static, scattering tissue,
can the decorrelation of deeper static layers (the OCTA projection artifact) be modelled with the EHF alone?

Short answer from this step: an EHF-type paraxial wave model is the right tool, but the project's EHF (second moment,
independent in and out legs) underestimates the projected decorrelation of a static layer below a thin vessel by about
a factor 2. The missing piece is the double passage: the return path crosses the same realisation of the vessel. With a
Gaussian double-passage rule, G = int [2 Gamma^2 - |c|^4], the EHF's own second moment Gamma reproduces a 3D field
simulation within about 0.01 in |g| from 10 um below the vessel (model R, retina_model_r.py).

## Files

| file | role |
|---|---|
| `retina_field.py` | Reference: 3D paraxial field simulation, Gaussian beam, thin vessel screen (continuum Gaussian phase screen with Gaussian-Born or cell kernel, or discrete red cells in single file), static delta-correlated plane at depth h below; exact shared-path signal int <U(0)^2 U*(d)^2>, plus the EHF (int Gamma^2) and the Gaussian rule from the same realisations; GPU (CuPy) or CPU |
| `retina_model_r.py` | Model R, deterministic: coherent field c and second moment Gamma of a thin Gaussian phase screen by an expansion in powers of b (each power a superposition of tilts, i.e. a Fourier-space product with b(d y - h kappa / k)^n), circular double-passage rule; compares with a field run |
| `results_retina/dp_rule_splitstep.py` | Double-passage rule against the 2D split-step runs of 16 Oct 2026 (shared vs independent screens) |
| `results_retina/summarise_field.py`, `plot_projection.py` | Tables of the field runs, figure |
| `results_retina/run_field_v1.sh` | The five field runs of this step |

## Checks

- h = 0 (plane on the screen), continuum screen: simulated |g| against the exact int |U_i|^4 exp(-4 sigma^2 (1 - b(d)))
  (logs/field_cap_gauss.log): agreement within the Monte Carlo noise (0.790 / 0.566 / 0.466 vs 0.787 / 0.563 / 0.469 at
  d = 0.5 / 1 / 2 um, 100 realisations; 400 realisations in the runs).
- Vessel 12 um off axis (w0 = 8 um): |g| >= 0.9996 at the plane, as it should be.
- Model R's second moment against the field's sample Gamma: the EHF values (integral of Gamma^2) agree, e.g. capillary,
  g = 0.98, centred: P_EHF 0.372 / 0.349 / 0.268 / 0.151 / 0.088 / 0.029 / 0.014 (model) against 0.371 / 0.348 / 0.268 /
  0.152 / 0.091 / 0.032 / 0.015 (field) at h = 0 / 10 / 25 / 50 / 75 / 150 / 250 um.
- Double-passage rule in the 2D split-step (dp_rule_splitstep.md): the circular rule recovers 60-75 % of the shared-path
  rate excess at mus Z ~ 0.5 and agrees within the noise from mus Z ~ 1. There the medium is extended and moving
  everywhere, so part of the scattering happens just above each plane (the rule's weak spot, see below).

## Results (settings: 840 nm, n = 1.38, w0 = 8 um, focus at the vessel, blood mus = 80/mm as a placeholder)

Projection strength P = 1 - |g| at uT >= 12 um, beam centred unless stated; field (exact) / model R / EHF (independent
legs). Full tables: SUMMARY_field_tables.md (field, with the rule from the sample moments) and modelr_*.md (model R).

| vessel | h = 25 um | 75 um | 150 um | 250 um |
|---|---|---|---|---|
| capillary 6 um, continuum, g = 0.98 | 0.42 / 0.42 / 0.27 | 0.17 / 0.16 / 0.09 | 0.060 / 0.057 / 0.029 | 0.029 / 0.027 / 0.014 |
| capillary 6 um, continuum, cell kernel (g = 0.998) | 0.55 / 0.52 / 0.35 | 0.44 / 0.42 / 0.27 | 0.29 / 0.28 / 0.16 | 0.18 / 0.18 / 0.10 |
| capillary 6 um, discrete cells (model R = continuum above) | 0.64 / 0.52 / 0.35 | 0.51 / 0.42 / 0.27 | 0.33 / 0.28 / 0.16 | 0.22 / 0.18 / 0.10 |
| arteriole 30 um, continuum, g = 0.98 | 0.99 / 0.99 / 0.98 | 0.95 / 0.94 / 0.89 | 0.84 / 0.83 / 0.71 | 0.71 / 0.70 / 0.54 |
| vessel 80 um, beam at its edge (x_v = 40 um) | 0.51 / 0.51 / 0.34 | 0.23 / 0.23 / 0.13 | 0.11 / 0.11 / 0.06 | 0.068 / 0.065 / 0.033 |

1. The EHF with independent legs gives 0.5-0.65 of the exact projection below thin vessels and vessel edges; where the
   vessel scatters nearly all light (80 um vessel, beam centred: P >= 0.998 at all depths) its normalised g is right
   and only the power doubles.
2. The projection fades with depth below the vessel as scattered light leaves the beam; how fast depends on the
   small-angle kernel (capillary: 0.42 -> 0.03 from 25 to 250 um with g = 0.98, 0.55 -> 0.18 with the cell kernel).
3. Displacement scale: half the plateau at uT ~ 0.9 / 1.7 / 3.0 / 4.6 um at h = 25 / 75 / 150 / 250 um (capillary,
   g = 0.98); 2.5-4.9 um with the cell kernel. Deeper planes need a longer uT.
4. Model R accuracy: g = 0.98 kernel, |g| within 0.015 at all displacements for h >= 10 um (capillary, arteriole, edge
   of the 80 um vessel); 80 um vessel centred: |g| falls to 0 within uT = 0.5 um and model and field differ by up to
   0.08 at that lag (P agrees; window edge holds up to 36 % of the power). Cell kernel: up to 0.06 in |g| (0.03 in P)
   at h = 10-50 um, 0.006-0.013 from 150 um. The circular rule needs h >~ k rho_c^2 (Fresnel distance of the blood's
   correlation length): ~10 um for rho_c = 0.97 um, ~100 um for cell-sized structure. At h = 0 it is off by 0.04-0.23.
5. Discrete cells: 15-25 % more projection than the continuum with the same kernel and scattering per um; the Gaussian
   rule with Pi from the cells' own sample moments recovers the exact value within 0.01-0.016, so the gap is in the
   second moment of a cell chain (Campbell form), not in the rule.

Figure: projection.png (plot_projection.py).

## Caveats

- Placeholder optics: blood mus = 80/mm, Gaussian-Born kernel g = 0.98 or a smooth cell phase profile (g = 0.998); the
  real blood kernel at 840 / 1060 nm is the next input and decides the depth reach. Literature (checked 7 Dec 2026,
  full table and DOIs in the retina tab of the models doc): whole blood at 840 nm, haematocrit 45 %, mus = 74.7/mm,
  g = 0.983 (Bosschaart et al. 2014, doi:10.1007/s10103-013-1446-7); at 850 nm, 42 %, mus about 80/mm, g <= 0.97, best
  phase function Gegenbauer kernel with alpha = 1.7 (Friebel et al. 2006, doi:10.1117/1.2203659). So mus and g of the
  placeholder are close; the kernel shape is not. Note: the tube work uses alpha = 0.49, which Friebel attributes to
  Hammer et al. 2001 at 514 nm (not checked).
- Retinal capillaries 3.5-6 um, 0.3-3.3 mm/s (mean 1.3); with clinical inter-scan times of 4-5 ms, uT ~ 6 um, beyond the
  projection's half-saturation scale at every depth computed here; at 1.5 ms (research systems) uT ~ 2 um.
- Window 256 um: for a >= 15 um at h >= 150 um, 11-36 % of the power reaches the outer 10 % band (art30, ves80); those
  numbers are indicative until rerun on a larger grid.
- Not included: static tissue scattering, the vessel's own signal, the coherence gate, axial flow, lensing, Poiseuille
  flow, propagation inside thick vessels (thin screen).

## Reproduce

    python results_retina/dp_rule_splitstep.py results_retina/dp_rule_splitstep.md
    sh results_retina/run_field_v1.sh            (PY = the env.bat python; GPU, about 5 min in all)
    python retina_model_r.py --like results_retina/field_<case> --out results_retina/modelr_<case>   (CPU, 2-3 min each)
    python results_retina/summarise_field.py results_retina/SUMMARY_field_tables.md results_retina/field_cap_gauss \
        results_retina/field_cap_cellkernel results_retina/field_cap_rbc results_retina/field_art30_gauss results_retina/field_ves80_gauss
    python results_retina/plot_projection.py results_retina/projection.png
