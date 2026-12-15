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
- Not included: static tissue scattering (added in step 4), the vessel's own signal, the coherence gate, axial flow, lensing, Poiseuille
  flow, propagation inside thick vessels (thin screen).

## Step 2: kernel shape and wavelength (7 Dec 2026)

Question: how much does the shape of blood's phase function matter, at fixed mus and mean cosine? Gijs agreed to compare
the Gegenbauer kernel (GK) with alpha = 1.7 (Friebel et al. 2006, best fit for whole blood at 250-1100 nm) with the
alpha = 0.49 of the tube work (attributed to Hammer et al. 2001, 514 nm), and asked for 1060 nm (swept-source OCTA)
next to 840 nm (spectral-domain).

Files: `retina_kernel.py` (GK screen kernel: the phase function within theta_c = 30 deg forms the screen, the rest,
2-3 % of mus at g = 0.98, is loss); `retina_field.py` and `retina_model_r.py` with `--kernel gk --alpha --thc` (model R
also `--dmin`); `results_retina/run_field_gk.sh` (840 nm, mus 80/mm, g 0.98, as the Gaussian-Born runs),
`run_field_gk1060.sh` (1060 nm with the 1050 nm blood optics of Bosschaart et al. 2014: mus 60.15/mm, g 0.980; both GK
kernels and the Gaussian-Born kernel); `kernel_compare.py` -> `kernel_compare.md/.png` (840 nm),
`kernel_compare1060.md/.png`. Grid N = 1024, dx = 0.25 um (spectrum up to sin theta = 1.22 at 840 nm), u T up to 64 um,
400 realisations, w0 = 8 um at both wavelengths.

Checks: the grid's b(d) and the radial (continuum) b agree within 1e-4; at h = 0 the simulated |g| matches the analytic
value within the Monte Carlo noise in all 10 new runs (logs); the old code path is unchanged (model R on field_cap_gauss
reproduces modelr_cap_gauss.npz bit for bit); window edge band holds at most 6 % of the power (arteriole, deepest plane).

Kernels at g = 0.98, 840 nm: share of the scattering within 10 deg 0.90 (alpha 0.49) and 0.70 (alpha 1.7); b(rho) falls
to 1/2 at about 3.7 um (alpha 0.49), 1.05 um (alpha 1.7); Gaussian-Born b = exp(-rho^2 / rho0^2), rho0 = 0.97 um.

Capillary 6 um, beam centred. P = 1 - |g| on the plateau (mean over the two largest u T), field simulation; d_half =
u T at half of P; share = fraction of P reached at u T = 6 um (mean capillary speed 1.3 mm/s, inter-scan 4.5 ms).

| kernel | 840 nm: P at h = 25 / 75 / 150 / 250 um | d_half (um) | share at 6 um | 1060 nm: P | d_half (um) | share at 6 um |
|---|---|---|---|---|---|---|
| Gaussian-Born | 0.42 / 0.16 / 0.058 / 0.027 | 0.9 / 1.7 / 2.9 / 4.4 | 1.00 / 1.00 / 0.96 / 0.77 | 0.35 / 0.13 / 0.044 / 0.023 | 1.2 / 2.1 / 4.0 / 7.0 | 1.00 / 0.96 / 0.74 / 0.42 |
| GK alpha 1.7 | 0.45 / 0.23 / 0.098 / 0.050 | 1.2 / 1.9 / 3.2 / 5.2 | 1.00 / 0.98 / 0.87 / 0.60 | 0.38 / 0.18 / 0.076 / 0.043 | 1.5 / 2.5 / 4.1 / 6.3 | 1.00 / 0.96 / 0.75 / 0.48 |
| GK alpha 0.49 | 0.52 / 0.41 / 0.28 / 0.20 | 2.9 / 4.2 / 5.8 / 7.3 | 0.78 / 0.67 / 0.52 / 0.39 | 0.44 / 0.32 / 0.22 / 0.16 | 3.9 / 5.7 / 7.6 / 9.3 | 0.66 / 0.53 / 0.39 / 0.29 |

Arteriole 30 um, beam centred, P at h = 250 um: 840 nm 0.71 / 0.79 / 0.985 (Gaussian-Born / GK 1.7 / GK 0.49);
1060 nm 0.53 / 0.66 / 0.98.

6. Kernel shape matters as much as mus: at the same mus and mean cosine, the capillary's projection at 150-250 um is 3-4
   times stronger with alpha = 0.49 than with alpha = 1.7 (Gaussian-Born weaker still). The depth reach is set by the
   light scattered within a few degrees, which stays inside the beam; the HG-like kernel puts more of its scattering
   there.
7. It also sets the displacement scale: d_half is 2-2.5 times longer with alpha = 0.49 at 25-75 um. At a clinical
   4.5 ms and the mean capillary speed (u T ~ 6 um), the projection is saturated to 75 um with alpha = 1.7, but only
   at 2/3 with alpha = 0.49. Where it is not saturated, the projected decorrelation depends on speed and inter-scan
   time, which is the handle a flow model (unlike local variance) can use.
8. 840 -> 1060 nm (mus 80 -> 60/mm; the 840 nm runs use the 80/mm placeholder, Bosschaart gives 74.7/mm): P lower by
   14-24 % in the capillary, d_half longer by 1.2-1.4 times (1.6 for Gaussian-Born at 250 um, where P = 0.02 and noisy).
   The spot was kept at 8 um; with the same pupil it is larger at 1060 nm (not computed).
9. Model R: Gaussian-Born and GK 1.7 within 0.017 in |g| from h = 10 um (capillary; arteriole within 0.033 at 10 um and
   0.027 from 25 um), P within 0.01. With alpha = 0.49: capillary within 0.046 (P within 0.01); arteriole up to 0.15-0.18
   at h = 10-25 um and 0.05-0.07 at 250 um, and P too low by up to 0.06 (1060 nm, 250 um). Cause: the double-passage
   rule, not Gamma. The circular rule built from the field's own Gamma and c gives model R's curves; adding Pi = <U^2>
   from the field's samples (Gaussian, non-circular rule) closes half to two-thirds of the arteriole gap (P over
   u T >= 12 um at 250 um: 840 nm circular 0.942, with Pi 0.964, exact 0.965; 1060 nm 0.882, 0.924, 0.938); the rest is
   non-Gaussian statistics. With alpha = 0.49 the vessel's phase stays correlated over several um (b(8 um) = 0.21), on
   the beam's scale, so a thick vessel steers and focuses the beam as a whole instead of randomising it, and the rule's
   condition h >~ k rho_c^2 (over 100 um here) is not met in the layers of interest.

Caveats of step 2: cut angle 30 deg not varied yet (2-3 % of mus treated as loss); 'sat' in kernel_compare*.md is noisy
where P < 0.05; whole blood at 42-45 % haematocrit, while capillary blood carries fewer cells (single file; the
discrete-cell runs of step 1 cover that case with a smooth cell profile, not with a measured kernel).

## Step 3: single red cell, orientation and the choice of alpha (8 Dec 2026)

Gijs asked two questions:
- Does an exact single-cell phase function look more like GK alpha 0.49 or 1.7?
- Does orientation matter when cells pass in single file?

Models doc, retina tab: "Single red cell, orientation and the choice of alpha" and Figure R.4. The same section
spells out step 2's finding 9 (why the rule fails for alpha 0.49) step by step.

Files:
- `rbc_single_cell.py` writes `rbc_single_cell.md` (all tables, GK fits) and `rbc_single_cell.png`.
- Log: `logs/rbc_single_cell.log`.
- CPU only, about 25 min at Idle priority.

Method:
- The Evans-Fung cell of Karlsson et al. 2005 (doi 10.1109/TBME.2004.839634): n_cell 1.406 in plasma 1.345.
- Thin screen (Rytov / anomalous diffraction): far field |FT[exp(i phi) - 1]|^2 of the path length through the
  rotated cell.
- Four orientations: face-on; edge-on with the symmetry axis along the flow (disc across the vessel); edge-on with the
  disc plane along the flow; random (axis tilt weighted by sin, +-10 % Gaussian size spread).
- GK fits over 0.75-15 deg (Hammer et al. 1998's range), alpha on a grid, on log or on linear intensity.
- The GK comparison rows are the kernels of the step-2 runs (g 0.98, cut 30 deg, tissue index 1.38).

Checks:
- Cell volume 94.1 um^3 (Karlsson et al.: 94).
- Face-on at 632.8 nm, power per 1-deg bin: main lobe at 1-3 deg, minimum at 4-5 deg, second lobe at 5-7 deg, little
  beyond 10 deg. This is Karlsson et al.'s FDTD/DDA structure (their Fig. 5); the thin screen's minimum and second
  lobe sit up to about 0.5 deg closer in.
- Karlsson et al. report the Rytov pattern accurate to about 30 deg against FDTD (face-on).

Sources read in full:
- Hammer et al. 1998, Appl Opt 37:7410.
- Hammer et al. 2001, Phys Med Biol 46:N65.
- Friebel et al. 2006, J Biomed Opt 11:034021.
- Karlsson et al. 2005.
- Abstracts only: Skalak & Branemark 1969 (Science 164:717, doi 10.1126/science.164.3880.717) and Fedosov et al.
  2014 (Soft Matter 10:4258, doi 10.1039/C4SM00248B).
- Not opened: the T-matrix, DDA and FDTD papers of Nilsson 1998, Bi & Yang 2013, Yurkin 2005 and Lu 2005.

| 840 nm | g | within 5 deg | b_half along the flow (um) | b_half across (um) |
|---|---|---|---|---|
| cell, face-on | 0.9928 | 0.763 | 2.59 | 2.59 |
| cell, edge-on, axis along the flow | 0.9755 | 0.461 | 1.06 | 3.26 |
| cell, edge-on, disc plane along the flow | 0.9755 | 0.461 | 3.26 | 1.06 |
| cell, random orientation, size +-10 % | 0.9874 | 0.665 | 2.00 | 2.00 |
| GK alpha 0.49 (runs) | 0.9800 | 0.788 | 3.64 | 3.64 |
| GK alpha 1.7 (runs) | 0.9800 | 0.322 | 1.04 | 1.04 |

At 1060 nm:
- The cell's b_half hardly changes (1.09 / 3.32 / 2.59 / 2.01 um), because it is set by the cell's geometry.
- The GK kernels' b_half scales with lambda, to 4.60 and 1.32 um.
- The cell's share within 5 deg falls (random 0.570).

Findings:
10. A single cell is not GK-shaped. It has a flat-topped diffraction core about lambda/D wide, side lobes and a slowly
    falling tail. A GK fit matches either the core or the tail:
    - on linear intensity, the best alpha is 3 or more (5, the edge of the grid, for single orientations);
    - on log intensity, it is 0.49-0.75 for random orientation;
    - under Hammer's 1998 conditions (577 nm, buffer 1.33) the split is the same: 0.49 on log, 5 or more on linear.
    Their measured alpha = 1.5, and the alpha-g correlation they report, fit this picture. A single cell's alpha depends
    on the fit, not on the cell.
11. Random orientation lies between the two kernels of the runs, in forward share (0.67 within 5 deg against 0.79 and
    0.32) and in correlation length (2.0 um against 3.6 and 1.0).
12. Orientation spans the same range as alpha: b_half along the flow is 1.06 um with the disc across the vessel and
    3.26 um with the disc plane along the flow.
13. Orientation in vessels:
    - In single file, cells are ordered by the flow, not randomly oriented. Skalak & Branemark: the capillary
      "parachute" is the biconcave disc with its upstream end flattened. Fedosov et al.: parachutes mainly in narrow
      channels, slippers in wider ones.
    - The speed and diameter thresholds for retinal capillaries are not checked.
    - In arterioles, alignment and deformation grow with shear (Friebel et al., discussion).
14. Whole blood:
    - Friebel et al. found alpha 1.7 for flowing blood: Hct 42.1 %, wall shear 600 /s in a 116 um layer chosen to mimic
      arterioles, 250-1100 nm, no wavelength dependence. A Henyey-Greenstein function gave no successful fit.
    - Hammer et al. 2001 found alpha 0.49 for static washed cells at 514 nm.
    - So for arterioles, alpha 1.7 is the better-founded kernel, and with it model R holds (step 2).
    - For capillaries, the cells' own kernel, with the flow-set orientation and deformed shape, is the right input.
      Step 1's discrete cells were round (face-on-like).

Caveats of step 3:
- Undeformed discs; parachute and slipper shapes are cupped and folded.
- Karlsson's 633 nm refractive indices are used at 840 and 1060 nm. The haemoglobin index in the near infrared is not
  checked.
- The thin screen is approximate beyond about 15-30 deg; 0.8-4.5 % of the scattered power lies beyond 30 deg.
- No dependent scattering between cells.
- The cell is in plasma (n 1.345), while the GK rows use the runs' tissue index 1.38.
- The tube work (gated MC, model C, CTE) uses alpha 0.49 in both model and MC, so its validation cannot test the
  value. A note with an estimate went to the CTE thread on 8 Dec; nothing was run here.

## Step 4: static scattering tissue around the vessel (14 Dec 2026)

Gijs asked to include static scattering layers in model R, either sandwiching the vascular layer (retina) or under it
(brain). Models doc, retina tab: "Static scattering tissue around the vessel" and Figures R.5 (the geometries, to scale, with the
optical properties per layer: `tissue_geometry.py` -> `tissue_geometry.png`, 15 Dec 2026) and R.6 (results).

Geometry and model:
- Tissue below: static, forward-scattering tissue fills the space between the vessel and each plane (a vessel on top of
  the tissue, as a pial vessel on cortex). Tissue above: a static layer of thickness t_A above the vessel (the vascular
  layer inside the tissue, as in the retina). Both are stacks of thin Gaussian phase screens, identical in the two
  acquisitions, with the small-angle part (within 30 deg) of the tissue's phase function; the rest is a uniform loss.
- Field simulation (`retina_field.py --tis-mus-a --tis-ta --tis-mus-b --tis-g --tis-alpha --tis-thc --tis-dz`): the
  same exact shared-path signal as before, now with the static screens in the split-step.
- Model R (`retina_model_r.py`, docstring has the formulas). Gamma0[x'] = second moment of the vessel alone at offset
  x' from the beam axis (the model of step 1).
  - Tissue below multiplies the Fourier transform of Gamma by M_B(kappa) = exp(-sum_i s_i^2 [1 - b_t(kappa (h - z_i) / k)])
    (s_i^2 = phase variance of screen i at depth z_i, b_t = tissue screen correlation).
  - Tissue above turns the beam into an incoherent mixture of shifted, tilted beams. A beam shifted by s meets the
    vessel at x_v - s_x, so Gamma is a weighted sum of Gamma0 at a row of vessel offsets (1 um bins), each convolved
    with the distribution of where that light lands. The weights follow in closed form from the tissue's b_t.
  - Coherent field c: the vessel's c times exp(-tau / 2), tau = sum of s_i^2 over all static screens.
  - Rule: G = int [2 Gamma^2 - |c|^4] as before (`G_rule`), and with the static screens' non-circular term
    Pi = <U^2> = c^2 exp(-sum_i s_i^2 beta_i), beta(z) = <exp(-i q^2 z / k)> over the screen's angular spectrum
    (`G_pi`; the tables and figure use it). Pi matters for screens within the Fresnel distance of the tissue's
    correlation length from the plane: a few um for g = 0.9, tens of um for g = 0.97.
  - `--gpu` runs model R with CuPy (seconds to 2 min per case); `--xv` gives beam offsets other than the field run's.

Runs (`run_field_tissue.sh`, `run_modelr_tissue.sh`, `run_modelr_lateral.sh`, `run_tissue_retina.sh`,
`run_tissue_checks.sh`; `tissue_compare.py` -> `tissue_compare.md/.png`): 840 nm, blood GK alpha 1.7, mus 80/mm, g 0.98
(as step 2); N 1024, dx 0.25 um, 400 realisations, about 3.5 min per run on the A4500; screens at most 12.5 um apart;
t_A = 100 um. Two tissues, both Henyey-Greenstein:
- Retina-like: mus 2.3/mm, g 0.97, above and below. From Hammer et al. 1995 (doi 10.1088/0031-9155/40/6/001; checked on
  7 Dec, models doc): retina ex vivo mus about 23/mm at 780 nm, g 0.97, which the authors cut to 10 % to match fundus
  reflectance. 0.22 scattering events per 100 um in the screens. In vivo OCT attenuation of the inner retina is
  0.06-0.4/mm outside the RNFL (Kuebler et al. 2021, doi 10.1364/BOE.440574); an attenuation coefficient is not mus,
  but it does not suggest more scattering than this.
- Strongly scattering: mus 10/mm, g 0.9, below only and above and below. A placeholder for tissue like cortex, not
  sourced (see caveats). 0.85 scattering events per 100 um in the screens.

Checks:
- Without tissue the code paths are unchanged: field run bit-identical to the previous code (Gaussian and GK kernel,
  small grid, CPU); model R reproduces modelr_cap_gauss.npz bit for bit.
- Tissue only (vessel mus = 0): |g| = 1 at all displacements.
- Tissue below only: the h = 0 check against the analytic value still holds (logs).
- Second moment: P of the EHF (integral of Gamma^2) from model R against the field's sample moments, capillary with
  strong tissue above and below: 0.337 / 0.290 / 0.179 / 0.143 (model) against 0.337 / 0.290 / 0.180 / 0.144 (mean of
  5 field runs) at h = 0 / 25 / 75 / 250 um; power within 1.4 % in the three runs compared. So Gamma, including the
  mixture for the layer above, is exact within the noise.
- Convergence of model R (capillary, strong tissue above and below, beam centred): screens 6.25 um apart, shift bins
  0.5 um, window 512 um (N 2048) each change |g| by at most 0.0015.
- Field noise and window: P from 3 seeds at N 1024 and 2 at N 2048 has a seed-to-seed sd of 0.002-0.008, and the two
  window sizes agree within 0.005. Screens 6.25 um apart: P within 0.003.

Results. P = 1 - |g| on the plateau (u T = 48-64 um), field simulation:

| vessel, beam | tissue | h = 25 um | 75 um | 150 um | 250 um |
|---|---|---|---|---|---|
| capillary 6 um, centred | none | 0.452 | 0.233 | 0.098 | 0.050 |
| | retina-like, above and below | 0.423 | 0.213 | 0.102 | 0.066 |
| | strong, below | 0.410 | 0.203 | 0.128 | 0.127 |
| | strong, above and below | 0.356 | 0.215 | 0.163 | 0.165 |
| arteriole 30 um, centred | none | 0.989 | 0.959 | 0.881 | 0.785 |
| | retina-like, above and below | 0.988 | 0.957 | 0.894 | 0.835 |
| | strong, below | 0.989 | 0.958 | 0.931 | 0.936 |
| | strong, above and below | 0.985 | 0.964 | 0.950 | 0.950 |
| arteriole, beam at its edge (x_v = 15 um) | none | 0.507 | 0.302 | 0.161 | 0.101 |
| | retina-like, above and below | 0.479 | 0.293 | 0.173 | 0.127 |
| | strong, below | 0.466 | 0.291 | 0.226 | 0.242 |
| | strong, above and below | 0.449 | 0.343 | 0.308 | 0.348 |

d_half (um) below the capillary at h = 25 / 75 / 150 / 250 um: none 1.2 / 1.9 / 3.2 / 5.2; retina-like 1.2 / 1.9 / 2.8 /
3.5; strong below 1.2 / 1.8 / 1.9 / 1.7; strong above and below 1.2 / 1.6 / 1.6 / 1.5.

15. Retina-like tissue changes the projection little: P within 0.03 of the tissue-free value down to 150 um; at 250 um
    0.066 against 0.050 below the capillary and 0.835 against 0.785 below the arteriole. The tissue-free model R of
    steps 1-3 is therefore a fair description of the inner retina, if these optics are right.
16. With strongly scattering tissue the projection stops fading with depth. Below a capillary it levels off at 0.13
    (tissue below) or 0.16 (above and below) from 150 um, where without tissue it falls to 0.05 at 250 um; below the
    arteriole it stays at 0.93-0.95. Close to the vessel (25-50 um) the tissue lowers it slightly. Reading: without
    tissue the unscattered beam stays focused while the vessel's scattered light spreads, so the static plane's signal
    is more and more carried by light the vessel did not touch; tissue scatters that beam as well, and the share stops
    falling.
17. In strong tissue the displacement scale stays short: d_half is 1.5-1.9 um at 150-250 um, against 3.2-5.2 um
    without tissue (2.8-3.5 um retina-like). A clinical u T of about 6 um is then well beyond d_half at every depth.
18. Lateral reach (model R, checked against the field at three offsets per case). Tissue below alone does not widen the
    projection: in a forward-only model a beam that misses the vessel cannot pick it up. A strong layer above does,
    weakly: P = 0.001 at 16 um from a capillary (75 um below) and 0.003 at 250 um; 0.002 and 0.009 at 15 um outside
    the arteriole's edge. Without tissue, and with the retina-like layers, these are at most 0.0001.
19. The EHF with independent legs comes closer to the exact value where tissue scatters: P_EHF / P_exact below the
    capillary at 250 um is 0.54 without tissue, 0.62 retina-like, 0.83 with strong tissue below, 0.87 with strong
    tissue above and below. Where little coherent light is left, the double passage changes the power (factor 2) but
    hardly the normalised g.
20. Model R accuracy with tissue (rule with Pi, against single field runs).
    - Strong tissue (g 0.9): |g| within 0.024 from h = 10 um (below) and from 25 um (above and below; up to 0.06 at
      10 um). P is low by 0.010-0.017, 5-9 % of P (capillary, above and below, mean of 5 field runs, standard error
      0.001-0.003). The Pi term brings |g| closer by up to 0.012 at 10-50 um and nothing deeper.
    - Retina-like tissue (g 0.97, b_t still 0.57 at 2 um): the circular rule alone is off by up to 0.042 from 25 um;
      with Pi |g| is within 0.023 from 25 um (0.05 at 10 um) and P is low by 0.006-0.017 (0.022 below the arteriole at
      250 um). Here the Pi term is needed.
    - At h = 0 the rule fails as it does without tissue.
    - The second moment is exact (check above) and the circular rule built from the field's own sample moments gives
      model R's circular values, so the remainder is in the Gaussian rule: with strong tissue the static speckle's
      fourth moment is 3-7 % above 2 Gamma^2 + |Pi|^2 - 2 |c|^4 at 25-250 um.

Caveats of step 4:
- Tissue optics. The retina-like values rest on one ex vivo study and its authors' own correction; the phase function
  shape (Henyey-Greenstein) is assumed. The strong tissue (10/mm, g 0.9) was a placeholder; step 4b has the sourced
  grey-matter value (7.0/mm, g 0.90 at 840 nm, one in vitro study) and the runs with it. Plexus depths in um and pial
  vessel sizes are still not sourced.
- Forward-only, paraxial, no coherence gate. Scattering beyond 30 deg is loss, backscattered and delayed paths are
  absent. That is reasonable for a few scattering events (retina); for cortex at several mean free paths the wide,
  delayed paths carry signal and need the gated Monte Carlo. Finding 18's "tissue below does not widen" is a property
  of this model, not of tissue.
- One thickness above, 840 nm only, continuum blood kernel (no discrete cells). The RNFL (attenuation 2.3-3.1/mm in
  vivo) and the RPE are not modelled as separate layers.
- Window 256 um: 10-16 % of the power reaches the outer band at 250 um with strong tissue above; the 512 um window
  gives the same P within the noise (capillary).
- The static screens draw from CuPy's generator on the GPU, so runs are reproducible on the same library version only.

### Step 4b: cortex-like tissue with sourced values (15 Dec 2026)

Gijs supplied the papers the lookup of 14 Dec could not open (folder `literature/`, not in git). Read from the PDFs
(text extracted with pdftotext; Yaroslavsky's Table 1 and Srinivasan's Eqs. 1-10 and Figs. 8 and 10 checked afterwards
on pages rendered with pdftoppm; the PRE paper in that folder was left unread, it
belongs to the CTE thread):

| source | sample, method | reported | as mus or mus' |
|---|---|---|---|
| Yaroslavsky et al. 2002, Phys Med Biol 47:2059, Table 1 | human grey matter, native, in vitro, cryosections 100-200 um; integrating sphere + collimated transmission, inverse MC with Henyey-Greenstein | mus 8.4/mm, g 0.90 at 670 nm; 5.7/mm, g 0.90 at 1064 nm (white matter 34.2/mm, g 0.88 at 850 nm) | about 7.0/mm at 840 nm (own power-law interpolation between 670 and 1064 nm, exponent 0.84), g 0.90; the text quotes mu_t 7.68/mm at 800 nm, which puts 840 nm at about 7.3/mm, 4 % above the value used |
| Jacques 2013, Phys Med Biol 58:R37, Tables 1-2 | fits mus' = a (lambda/500 nm)^-b: cortex frontal / temporal lobe (Bevilacqua et al. 2000 as cited there), mean of 8 brain data sets | a 10.9/cm, b 0.334; a 11.6/cm, b 0.601; mean a 24.2/cm (SD 11.7), b 1.611 (SD 1.063) | mus' 0.92, 0.85, 1.05/mm at 840 nm (own evaluation); mus 8.5-10.5/mm if g = 0.90 |
| Kobat et al. 2009, Opt Express 17:13354 | mouse cortex in vivo, decay of two-photon fluorescence with depth | attenuation length 131 um at 775 nm, 285 um at 1280 nm (authors: close to the scattering mean free path); they quote about 200 um at 830 nm in rat cortex (Kleinfeld and Denk, not read) | 7.6/mm at 775 nm, 3.5/mm at 1280 nm |
| Wang et al. 2017, Biomed Opt Express 8:5617 | human visual cortex ex vivo, OCT 1300 nm, high NA, single-scattering model with confocal function | mus 6.99/mm mean of six cortical layers, 7.54/mm grey matter overall, 14.1-17.7/mm white matter | 7.0-7.5/mm at 1300 nm |
| Srinivasan et al. 2012, Opt Express 20:2220 | rat cortex in vivo, OCM 1310 nm, NA 0.8, slope of the signal at the focus | means of 17 rats (Fig. 10a, read from the bars): 0.045 dB/um layer I, 0.019 II/III, 0.0245 IV, 0.018 V; example of Fig. 8: 0.063 (IA), 0.032 (IB), 0.019, 0.026, 0.018; authors: mu_t = a(g) mus | 2.0-2.8/mm per unit depth in layers II-V, 5.1/mm in layer I (means). Convention, checked on the rendered pages: the plots are 20 log10 of the amplitude against the translation Z of the focusing assembly; amplitude ~ exp(-int mu_t f n_brain dz') (Eqs. 7-9), focus depth = Z n_brain / n_water (n_water 1.324, f 1.02, n_brain about 1.35, Fig. 10b). The authors' own mu_t is per unit group path, 1/(f n_brain) of the decay per depth: 1.5-2.0/mm and 3.7/mm |

Geometry: Campbell et al. 2017 (Sci Rep 7:42201) place the plexuses by retinal layer, not in um (SVP inner 80 % of the
ganglion cell complex; ICP outer 20 % of it to the inner half of the INL; DCP outer half of the INL plus OPL). Baran et
al. 2017 (J Biophotonics 10:1421; mouse cortex, 1340 nm, about 7 um lateral resolution, depth of focus 0.12 mm):
forward scattering still strong 90-150 um under large surface vessels, capillaries under them lost to about 150 um.
Li and Tang 2022 (Neurophotonics 9:021906): review of mechanism and remedies, no numbers of use here. No paper gives
pial vessel diameters; plane depths in um remain unsourced.

Notes. Both OCT papers are high NA (Gijs): with confocal gating their attenuation lies close to mus, which is what the
model needs as input. Only Yaroslavsky gives g (0.90, with the Henyey-Greenstein shape assumed in the inversion). At
1300 nm: extrapolating Yaroslavsky's power law gives about 4.8/mm, in vivo values are 2-3.5/mm (Srinivasan 2.0-2.8, Kobat 3.5), no g beyond 1100 nm;
a brain case at 1300 nm also needs blood optics there (not sourced).

Runs (`run_tissue_cortex.sh`, about 20 min GPU): tissue Henyey-Greenstein g 0.90, mus 7.0/mm, 840 nm, otherwise as
step 4; `cxb` = below only, `cxs` = 100 um above and below. `tissue_compare.py ... cortex` -> `tissue_compare_cortex.md/.png`
(models doc Figure R.7), `tissue_geometry.py ... cortex` -> `tissue_geometry_cortex.png`. h = 0 check of the below-only
runs: sim matches analytic within noise.

P field (single runs), h = 25 / 75 / 150 / 250 um:

| vessel, beam | none | grey matter below | grey matter above and below |
|---|---|---|---|
| capillary, centred | 0.452 / 0.233 / 0.098 / 0.050 | 0.421 / 0.207 / 0.116 / 0.099 | 0.377 / 0.214 / 0.142 / 0.129 |
| arteriole, centred | 0.989 / 0.959 / 0.881 / 0.785 | 0.990 / 0.957 / 0.919 / 0.909 | 0.987 / 0.963 / 0.940 / 0.937 |
| arteriole, edge | 0.507 / 0.302 / 0.161 / 0.101 | 0.475 / 0.291 / 0.203 / 0.192 | 0.457 / 0.324 / 0.255 / 0.260 |

21. The placeholder (10/mm, g 0.9) was about 40 % high in mus and right in g. With 7/mm the picture is the same with a
    lower plateau: capillary 0.10 (below) / 0.13 (above and below) from 150 um, against 0.13 / 0.16 with 10/mm and
    0.05 without tissue at 250 um; arteriole 0.91-0.94.
22. d_half below the capillary at 150 / 250 um: 2.2 / 2.0 um (below), 1.9 / 1.7 um (above and below); 3.2 / 5.2 without.
23. Lateral (model R with Pi): layer above gives P 0.0006 (75 um) and 0.0012 (250 um) at 16 um from a capillary,
    0.0009 and 0.0029 at 15 um outside the arteriole's edge; below only at most 0.0001.
24. EHF / exact below the capillary at 250 um: 0.75 (below), 0.78 (above and below).
25. Model R with Pi: abs(g) within 0.022 from 25 um in both arrangements (0.06 at 10 um with the layer above); P low by
    0.008-0.019, up to 12 % at 250 um (against single field runs, seed spread 0.002-0.008).

## Reproduce

    python results_retina/dp_rule_splitstep.py results_retina/dp_rule_splitstep.md
    sh results_retina/run_field_v1.sh            (PY = the env.bat python; GPU, about 5 min in all)
    python retina_model_r.py --like results_retina/field_<case> --out results_retina/modelr_<case>   (CPU, 2-3 min each)
    python results_retina/summarise_field.py results_retina/SUMMARY_field_tables.md results_retina/field_cap_gauss \
        results_retina/field_cap_cellkernel results_retina/field_cap_rbc results_retina/field_art30_gauss results_retina/field_ves80_gauss
    python results_retina/plot_projection.py results_retina/projection.png
    sh results_retina/run_field_gk.sh; sh results_retina/run_field_gk1060.sh            (GPU, about 3 min per run)
    python retina_model_r.py --like results_retina/field<1060>_<case> --out results_retina/modelr<1060>_<case> --dmin 32
    python results_retina/kernel_compare.py results_retina/kernel_compare
    python results_retina/kernel_compare.py results_retina/kernel_compare1060 1060
    python results_retina/rbc_single_cell.py results_retina/rbc_single_cell            (CPU, about 25 min at Idle priority)
    sh results_retina/run_field_tissue.sh            (GPU, about 3.5 min per run, 4 runs)
    sh results_retina/run_modelr_tissue.sh; sh results_retina/run_modelr_lateral.sh            (GPU, model R, about 8 min in all)
    sh results_retina/run_tissue_retina.sh            (GPU, retina-like tissue: 2 field runs and model R, about 12 min)
    sh results_retina/run_tissue_checks.sh            (GPU, convergence and seeds, about 20 min)
    sh results_retina/run_tissue_cortex.sh            (GPU, grey-matter tissue 7/mm: 4 field runs and model R, about 20 min)
    python results_retina/tissue_compare.py results_retina/tissue_compare
    python results_retina/tissue_compare.py results_retina/tissue_compare_cortex cortex
    python results_retina/tissue_geometry.py results_retina/tissue_geometry_cortex cortex
    python results_retina/tissue_geometry.py results_retina/tissue_geometry    (geometry figure, from the runs' own arguments)
