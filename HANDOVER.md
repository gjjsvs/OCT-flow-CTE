# Handover: OCT decorrelation under multiple forward scattering and flow

Written 20 Oct 2026 at the end of Perplexity Computer session 90d79c33-835a-48bb-8a92-9953f726569c
(load that session in a new task for the full discussion). The session sandbox has been unavailable since
19 Oct; everything below lives on verasonics3 in this folder.

## Working arrangement (updated 24 Nov 2026)

- Machine, from about 3 Dec 2026: verasonics3 again (Windows 11, Xeon W-2275 with 14 cores / 28 threads, RTX A4500 20 GB); the project
  was moved back from HPZ4Calculator with the same paths (`D:\Users\Gijs\Flow`, environment `flowenv` verified there on
  10 Dec 2026: NumPy 2.5.5, SciPy 1.17.1, CuPy 14.2.0, GPU visible). The move was around 3 Dec 2026 and GPU jobs have run here since (Gijs, 10 Dec). From 24 Nov to then the machine was
  HPZ4Calculator (RTX 3090 24 GB, 12 CPU cores); "HPZ4Calculator", run times and GPU batch sizes in the sections below refer
  to that machine.
- Python: Miniforge environment `D:\Users\Gijs\Flow\flowenv` (Python 3.12, NumPy 2.5, SciPy 1.17, Matplotlib 3.11, CuPy 14.2,
  CUDA runtime 13.2), created by `D:\Users\Gijs\Flow\setup_env.bat`. Every run_*.bat starts with
  `call D:\users\Gijs\Flow\env.bat`, which activates it. The old `octsim` venv is unused (it pointed to Anaconda on verasonics3).
- Checks: `check_env.bat` (writes env_report.txt), `run_bench.bat` (GPU smoke test; nk=96 bench about 8 s on the 3090 vs 10 s on the A4500 of verasonics3).
- Assistant: Claude (claude.ai project "Flow"), since 24 Nov 2026. It can read and write this folder but cannot run anything on
  HPZ4Calculator; Gijs runs the .bat files. Claude runs Python (CPU) in its own workspace on staged copies of the data.
- Batch files: CRLF, `@echo off`, `call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)`, `cd /d "%~dp0"`, end with `pause`.
- Style: no emojis, no exclamation points, candour about errors.
- The Perplexity sessions are transcribed as Claude docs ("Perplexity thread 1: Rytov-EHF formalism ...", 44 exchanges, session
  90d79c33; "Perplexity thread 2: Monte Carlo validation ...", session 80d3d4c2), plus a review doc
  ("OCT flow decorrelation: review of the Perplexity approach").

## Problem setting

- Gaussian beam, w0 = 30 um, f = 10 mm, lambda = 1.31 um, n = 1.326 (k = 6.3599 um^-1), zR = 2862 um, focus zf = 1000 um.
- 2 mm channel, parabolic transverse flow, vmax = 5 mm/s. Monochromatic (nk = 1), no coherence gate, double backscattering ignored.
- Media: PS-like spheres g = 0.98 with mus = 1, 5, 10 /mm; whole blood mus = 35 /mm, g = 0.96.
- Phase screens: Gaussian-correlated, variance mus*dz per layer, correlation exp(-s^2/rho0^2), rho0 = 2/(k sqrt(2(1-g))) = 1.572 um (g 0.98), 1.11 um (g 0.96).
- Geometry: screen j at (j+1/2)dz; backscattering plane at (j+1)dz moves with v[j]. dz = 10 um, nz = 200 (blood: dz = 5 um, zmax = 600 um). Lx = 4096 um, absorber edge at 0.8 Lx/2.
- Lags: 0 plus 26 log-spaced from 2 us to 20 ms. Rate = 1/tau at the 1/e crossing of |g| (NaN below about 50 s^-1).
- Regime bands in mus z: single < 0.09, weak 0.09-0.3, gap 0.3-2.5, EHF small-angle 2.5 to Theta^2 = 2 mus(1-g)z = 0.4, transport beyond. Blood: EHF band 70-140 um.

## Code

| file | role |
|---|---|
| `splitstep_gpu.py` | Split-step simulation. `--focus {virtual,true}` (default virtual for reproducibility; use true), `--zmax`, `--prop {parax,wide}`, `--pair corr indep` (shared vs independent in/out screens). npz stores focus, dz, w0, zf, Dch, vmax, Lx. |
| `ehf_core.py` | Shared module: `EHF(mus,g,dz,nz,w0,zf,focus,xp).curve(j,v,taus,kinds=('full','quad'))`, `meta`, `rate`, `bands`, `medium_label`. |
| `compare_focus.py` | Full / quadratic EHF vs split-step, focused beam. Output in `results_focus/`. |
| `invert_peel.py` | Layer-peeling flow retrieval with EHF forward model (see results: fails). |
| `analyse*.py`, `ehf_model.py`, `ehf_diag.py` | Earlier analyses (cutoff sweep, wide angle, regimes, EHF vs sim, mus = 10 diagnostic). |
| `run_focus.bat`, `run_compare_focus.bat`, `run_inverse.bat` | Latest runs. Older: run_sweep, run_thcut, bench_thcut, run_wide, run_regimes, run_ehf, run_diag. |

## Bugs found and fixed (do not reuse affected results)

1. Half screen variance in the first sandbox runs: "mus = 5" was effectively 2.5 (see README.md).
2. Beam: U0 = exp(-ikx^2/2q0) with q0 = -zf + i zR made the beam diverge from a virtual waist at -1 mm (widths 31.8/36.6/43.5 um at 0/1/2 mm instead of 31.8/30/31.8). Fixed by `--focus true` (q0 = zf + i zR). Focused vs virtual: rates up to 26% lower at mus = 1, 1.9 mm.
3. Old "closed form" in analyse.py was a reduced formula (sqrt(P mus/rho0^2 Sum w (y-cs)^2), linear shear removed, no beam/ballistic terms, no in/out coupling, P = 4 by hand), compared against the half-variance sandbox run. That explains the old split-step vs closed-form discrepancy.
4. N = 8192, mus = 10: spurious g dips at 55 and 80 us lags make a jump at 1.63-1.68 mm (cause unidentified; not the absorber window). Retire N = 8192 mus = 10 results deeper than about 1.3 mm; N = 16384 is clean.

## Key results (results_focus, focused beam, N = 16384 / 32768 blood)

Forward model (SUMMARY_compare_focus.md):
- Full-structure-function EHF vs independent-screen simulation: rate within 0.3-3% in all bands for mus 1, 5, 10 and blood (paraxial); power within about 1.5%. Self-test of the model passes exactly.
- Quadratic structure function / simulation: about 6-7x at mus = 1; 1.25-1.37 in the EHF band; about 1.1 in transport. Empirical error roughly (1.5-2)/(mus z), not the 1/(4 mus z) estimated earlier.
- Shared / independent screens: rate 1.22-1.29 in the gap (mus 1-5), 1.00-1.04 in the EHF band; power ratio tends to 2 (reciprocal path pairs). The model has no shared-path term.
- Blood: wide / paraxial rate 0.92 in the EHF band, 0.72 in transport; EHF full / wide 1.05 and 1.40. Paraxial physics is inadequate beyond about 0.14 mm.

Inversion (SUMMARY_invert_full.md, layer peeling, full SF, prior sv = 2000 um/s):
- mus = 1 independent: median error +0.5% of vmax, rms 7.8%; degrades only near 1.6 mm. Shared: +16% bias in the gap (missing shared-path term).
- mus = 5, 10: breaks down from 0.1-0.3 mm. Noise-free self-test (mus = 10, 40 layers) also failed, max error 3.1 mm/s.
- Blood: -4% up to 0.14 mm; transport -12% (paraxial run), -35% (wide-angle run).
- Diagnosis: at depth the rate is set by velocity of the scatterer relative to shallower screens (mus 5, 1.6 mm: rate 3314 s^-1 vs v/w0 = 108 s^-1). This gives (a) a near-degenerate constant offset, fixed only by the small transit term v/w0, and (b) two solutions per layer (above/below the weighted mean of shallower layers), with vanishing sensitivity near the centreline. mus = 5 indep shows the true shape shifted by an almost constant -1.9 to -2.25 mm/s around the centre, then a branch switch deeper. At mus = 1 the transit term is comparable to the shear term, so peeling works.

Earlier results worth keeping: regime-mixture prediction holds in the weak band (1.02-1.06), fails in the gap (0.6-0.76); F_b 0.78-0.87 in the single-scattering band; wide/paraxial and gated/ungated within about 5% for PS spheres; wide-angle effect about 5% deep at mus = 5. Terminology: Thrane's shower-curtain effect is distinct from the double-passage (shared-screen) correlation.

## Update 20 Oct 2026 (session 80d3d4c2-7705-4913-8588-81ce189cdfb3): 2D vs 3D, Monte Carlo stage A

The sandbox works again (file transfer and Python in the sandbox; still no Python on verasonics3 from the assistant).

- Both splitstep_gpu.py and the EHF model so far are 2D: one transverse coordinate x plus depth z. Not flagged earlier.
- `ehf_core.EHF(..., geom='3d')` adds two transverse coordinates (isotropic screens, flow along x). Default stays '2d'
  (bit-identical code path; pre-change copy in `ehf_core_before3d.py`). Quadratic SF gives identical rates in 2D and 3D,
  as it must (x and y separate).
- `mc_core.py`: phase-space (Wigner) Monte Carlo, independent in/out photon populations, G = Int A_in A_det d^2x,
  phase per path psi = K_x0 v_j + Sum dK_x,l (v_j - v_l). Stage A physics = split-step physics (paraxial rays, Gaussian
  kernel, Poisson(mus dz) kicks at the screen planes, var 2/rho0^2 per axis). `mc_stageA.py` / `run_mc_stageA.bat`.
- Sandbox CPU test (1e5 photons, every 10th plane): MC vs EHF within about 1% in rate and power in 2D and 3D,
  for mus 1, 5, 10 and blood, including absolute power. So the 3D EHF result is confirmed independently.
- 3D / 2D rate (full EHF; MC agrees): mus 1: 0.97 (0.2 mm), 0.84 (0.5), 0.81 (1.0), 0.60 (1.5), 0.07 (1.9; g has a
  slow plateau, 1/e metric exaggerates). mus 5: 0.74 (0.2), 0.60 (0.5), 0.81 (1.0), 0.94 (1.5), 0.98 (1.9).
  mus 10: 0.86 (0.2), 0.81 (0.3), 0.96 (1.0), 0.99 (1.9). Blood: 0.93-0.95 to 0.2 mm, 0.99 at 0.6 mm.
  Cause: in 3D scattered light dilutes over two transverse axes, so unscattered / low-order light keeps a larger signal
  share (unscattered share mus 1, 1.5 mm: 0.57 in 3D vs 0.26 in 2D).
- Consequences: gap-regime numbers, regime boundaries and the mus = 1 inversion success are 2D-specific. Deep EHF band /
  transport results hold within a few percent. Split-step vs EHF agreement is a consistency check of one model
  (EHF = exact second moment of the split-step), not validation; inversion of indep split-step data with EHF is close
  to an inverse crime.
- Monte Carlo cannot represent double passage (shared screens, wave effect): split-step stays the reference in the gap.

Plan agreed: stage A (validate MC; done in sandbox, full run on verasonics3 optional), stage B (exact 3D kinematics:
rotation at fixed |k|, backward light), stage C (real phase functions: HG / Mie spheres g 0.98, Mie or Gegenbauer
for blood), then rerun inversion tests on MC data.

### Stage B code (written 20 Oct, sandbox-tested on CPU at 1e5 photons, every 20th plane; not yet run on verasonics3)

- `mc_transport.py` (class MCT): continuous-path 3D Monte Carlo. kin='parax' = continuum limit of the screens
  (events anywhere, local v(z), plane moves with v(Z)); kin='exact' = 3D rays, rotation at fixed |k| with the exact
  scalar Born phase function of the Gaussian-correlated medium, p(q) ~ q exp(-q^2 rho0^2/4), q = 2k sin(theta/2)
  (same g as the screens), path-length event rate, upward light, fluence weight 1/|s_z|. Photons below zstop dropped.
- `mc_stageB.py` / `run_mc_stageB.bat`: A (screens, = stage A 3D) vs P (continuous paraxial) vs X (exact), plus EHF 3D.
- Free beam: P and X reproduce EHF within 1% (offset from plane velocity v(Z) vs v(Z - dz/2)).
- Layering error (P/A, confirmed by EHF with dz 10 -> 1.25 um, first order in dz): the 10 um screen model lets the
  plane move with the last layer velocity v(Z - dz/2); shallow rates too low by about 12% at 0.1 mm (mus 5, 10),
  4% at 0.3 mm, none at 1 mm, about 2% at 2 mm. Affects split-step and EHF alike; fix = plane velocity v(Z) or smaller dz.
- Kinematics (X/P, preliminary): rms angle saturates (about 0.72 rad at mus 10, 2 mm vs 0.90 paraxial; 0.75-0.8 in blood).
  Rate X/P: mus 1 within 1%; mus 5 about 0.97-1.0 deep; mus 10 0.95-0.97, 0.90 at 2 mm; blood 0.96 in the EHF band,
  0.82 median in transport, 0.64 at 0.6 mm (0.69 with zstop 1500). Power X/P up to 1.13 (mus 10), 1.2-1.3 (blood).

### Stage B run (verasonics3, 20 Oct, 1e6 photons, stride 2): see results_mc/SUMMARY_mc_stageB.md

A/EHF within 0.2%. Layering P/A: +15% at 0.1 mm (mus 5), +12% (mus 10), +24% at 30 um (blood), ~1% deep.
Kinematics X/P: mus 5 0.97-0.99, mus 10 0.96-0.98 (0.89 at 2 mm), blood 0.965 / 0.83 / 0.65 at 0.6 mm.

### Stage C (21 Oct, session 80d3d4c2): realistic phase functions, results_mcC/SUMMARY_mc_stageC.md

New: phasefn.py (GaussBorn, HG, GK with exact inverse CDF, Mie table, verified against miepython), mc_stageC.py,
run_mc_stageC.bat, fit_effective_ehf.py; ehf_core curve(..., vplane=) (layering fix); mc_transport pf=, mua=.
4 um PS: n_PS 1.5744 (Ma 2003), n_m 1.326, cv 2%: Mie g = 0.925 (earlier 'sphere' runs used g = 0.98!).
Blood: GK alpha = 1 (Roggan 1999), gGK = 0.874 for <cos> = 0.96. Same mus and g for all phase functions of a medium.
- P/EHF (EHF 3D with plane velocity v(Z)) = 1.000 +- 0.002 everywhere: layering fix verified.
- At fixed g, the shape dominates. Rate ratio XM/XG (realistic / Gauss-Born, both exact): PS mus 1: 1.05-1.09;
  PS mus 5: 1.2 in the gap, then 0.44-0.65 deep; PS mus 10: 0.73-0.76; blood GK: 0.67-0.79 (HG: 0.42-0.54).
- Total error of the paraxial Gaussian EHF forward model, XM/EHF: PS mus 1: 1.04-1.14; PS mus 5: 1.2-1.3 (0.2-0.5 mm),
  0.44 at 1 mm, 0.6 deep; PS mus 10: 0.47-0.76; blood: 0.57-0.69. Signal power XM/EHF up to 2.2-2.5.
- rms sin(theta) at the plane saturates at 0.75-0.8 for all exact models, yet rates differ 2x: the rate is set by
  which paths reach the detection overlap (forward peak keeps light quasi-ballistic), not by the angle spread.
- Effective paraxial EHF (fit_effective_ehf.py, fit mus_eff and g_eff to XM): PS mus 1 0.7% rms (0.90 mus, g 0.985);
  blood 4% rms (0.75 mus, g 0.977); PS mus 5: 10% rms, max 20%; PS mus 10: 14% rms, max 48%. One-parameter
  (g_eff only): PS1 2%, blood 5%, PS5/10 18-22%. Similarity scaling (mus(1-g) fixed) fails.
- Blood result depends on the GK alpha: HG-like shape (Hammer 2001, alpha 0.49) gives about 0.6-0.7x the GK rate.

## Update 24 Nov 2026 (Claude): real phase function in EHF, global inversion

### Forward model: the stage C discrepancy was the Gaussian kernel, not EHF

The EHF formalism (session 90d79c33, first answer) has per-layer structure function 1 - b(rho), with b the 2D Fourier (Hankel)
transform of the small-angle phase function. The code only ever used b = exp(-rho^2/rho0^2) (Gaussian-Born screens). With the real
b (forward hemisphere; backward fraction acts as loss), the paraxial 3D EHF with plane velocity v(Z) matches the stage C
exact-kinematics MC:

| medium | old Gaussian EHF / XM | real-b EHF / XM |
|---|---|---|
| PS mus 5 (0.2-1.9 mm) | 0.78-2.29 | 0.94-1.05 |
| PS mus 10 (0.1-1.5 mm) | 1.31-2.14 | 0.88-1.02 |
| blood GK alpha 1 (30-300 um) | 1.46-1.60 | 0.94-1.04 |
| deepest planes (PS mus 10 1.9 mm, blood 0.6 mm) | 1.7-1.8 | 1.30-1.33 |

HG against XH agrees equally well. Remaining error is exact kinematics (angle saturation), deep in the transport band. Signal power
excess at moderate depth is largely reproduced; deep power is underpredicted. Files: `ehf_phasefn.py` (direct 3D evaluation,
NumPy only, CPU), `run_ehf_phasefn.bat`, `results_ehfpf/SUMMARY_ehf_phasefn.md`.

`ehf_fast.py`: same model with b fitted as a sum of 20 Gaussians (max error < 0.01), which keeps the 3D integral separable as a
matrix product; reproduces the direct evaluation (e.g. PS mus 5, 1 mm: 1901 s^-1 both) and ehf_core 3D exactly for the Gaussian
kernel. About 0.05 s per g(tau) curve on CPU.

### Global inversion from whole g(tau) curves (`invert_global.py`)

All planes fitted at once (every 5th MC plane, all 26 lags), |g| residuals weighted by MC noise (from Im g) plus a 0.005 floor.
v(z) = clamped cubic B-spline, 10 inner knots, v = 0 at the wall(s) (blood: z = 0 only); weak second-difference penalty.
Levenberg-Marquardt with finite-difference Jacobian, started from a one-parameter generic shape (amplitude by grid search) and
grown in depth (shallow third, two thirds, all planes). The true profile is used only for scoring.

Error v_est - v_true, % of v_max, median (rms) per band in mus z:

| data | model | < 2.5 | 2.5-10 | > 10 |
|---|---|---|---|---|
| PS mus 5, EHF-real synthetic + noise 0.01 | EHF real | -0.4 (0.4) | -0.3 (0.4) | - |
| PS mus 1 MC (Mie) | EHF real | -0.0 (0.1) | - | - |
| PS mus 5 MC (Mie) | EHF real | -1.7 (1.8) | -1.0 (1.9) | - |
| PS mus 10 MC (Mie) | EHF real | -6.1 (6.0) | -7.9 (7.6) | +8.1 (30.5) |
| blood MC (GK alpha 1) | EHF real | -2.5 (2.5) | -3.0 (3.1) | -8.3 (9.5) |
| blood MC (GK alpha 0.49) | EHF real alpha 0.49 | -3.4 (3.5) | -3.7 (3.6) | -5.5 (6.4) |
| PS mus 5 MC paraxial Gaussian (P) | EHF Gaussian | -0.0 (0.0) | -0.1 (0.1) | - |
| PS mus 5 MC (Mie) | EHF Gaussian (old) | -1.8 (2.1) | -30.2 (29.7) | - |
| blood MC (GK alpha 1) | EHF Gaussian (old) | +0.6 (1.2) | -8.6 (11.2) | -61.9 (65.9) |
| blood MC (GK alpha 0.49) | EHF real assuming alpha 1 | +2.9 (3.1) | -6.8 (9.7) | -51.6 (53.6) |

- Peeling failed because of the optimiser, not missing information: in the self-test chi2/n is 0.80 for the true profile and 5.99
  for true - 1 mm/s, so the absolute level is fixed by the data. A plain global LM fit from a flat start stalled at chi2/n about 10
  (12% errors); the depth continuation reaches the true solution.
- Remaining errors coincide with exact-kinematics effects: PS mus 10 fails from about 1.4 mm; blood drifts to -16% at 0.6 mm.
- The blood phase-function shape (GK alpha) matters deep: alpha mismatch gives > 50% error beyond mus z about 10.
- Files: `invert_global.py`, `plot_invglobal.py`, `run_invert_global.bat`, `results_invglobal/` (invert_global.png,
  SUMMARY_invert_global.md, invg_*.npz). CPU only; serial on Windows (no fork), roughly 10-30 min for all cases.
- Not yet inverted: `results_mcC_zstop` (blood with the medium continuing below 0.6 mm; commented line in the batch file).

## Open next steps (updated 24 Nov 2026)

1. Kinematic (wide-angle) correction to the real-b EHF for the transport band (mus z above about 10; blood beyond about 0.3 mm),
   then rerun the global inversion. Invert `results_mcC_zstop` as well.
2. Coherence gate / axial blur with realistic scattering: add path-length tracking to the MC (mc_transport.py) and assign signal by
   optical path, before inverting real data. The only gating test so far (results_thcut) used paraxial Gaussian screens.
3. Blood phase function: fit GK alpha (or g2) together with v(z), or constrain it independently.
4. Optional: shared-path (double-passage) term for the gap regime (about +25% in rate at mus z 0.3-2.5).
5. Not yet checked on HPZ4Calculator: that old results reproduce with NumPy 2.5 / CuPy 14.2 (e.g. rerun run_ehf_phasefn.bat or
   run_invert_global.bat and compare). analyse*.py, ehf_diag.py, mc_stageA.py were not checked for NumPy 2 issues.
6. mc_stageC.py still lacks the `--zmax` option for a deeper blood run (edit given in Perplexity thread 2, exchange 9).

Superseded items from the 20-21 Oct list: global inversion and extended self-test (done, above); the forward model for the
inversion now includes the phase function analytically, so the MC path library is not needed for mus z up to about 10.
The verbatim transcript of session 90d79c33 now exists as a Claude doc (without figures).

## Key references

- Thrane et al., JOSA A 17, 484 (2000): https://pubmed.ncbi.nlm.nih.gov/10708029/
- Thrane thesis: https://backend.orbit.dtu.dk/ws/files/7810773/827B3d01.pdf
- Yura: https://pubmed.ncbi.nlm.nih.gov/20119152/
- Charnotskii: https://pubmed.ncbi.nlm.nih.gov/26367166/
- Yakushkin / Dashen path-integral treatment: https://www.arxiv.org/pdf/quant-ph/0604213
- Priyadarshi, A review of ionospheric scintillation models, Surv. Geophys. 36, 295 (2015), covers Rytov and phase-screen methods (link labelled "Rytov review" before 1 Dec 2026): https://link.springer.com/article/10.1007/s10712-015-9319-1
- Strong-fluctuation transition (GJI): https://academic.oup.com/gji/article/155/1/139/711276
- Lewis moments (Geant4 manual): https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/electromagnetic/elastic_scattering/msc.html
- Boas & Yodh, JOSA A 14, 192 (1997): https://web.sas.upenn.edu/yodh-lab/files/2019/11/JOSAA_vol14p192_1997.pdf
- Zhang & Lo, Non-invasive blood flow speed measurement using optics, Sensors 22, 897 (2022), an original article deriving the correlation transfer and diffusion equations (labelled "Correlation transfer review" before 1 Dec 2026): https://pmc.ncbi.nlm.nih.gov/articles/PMC8838687/
- Yadlowsky: https://pubmed.ncbi.nlm.nih.gov/21060400/
- Karamata et al., JOSA A 22, 1369: https://opg.optica.org/josaa/abstract.cfm?uri=josaa-22-7-1369
- Knepp 1983 (phase-screen simulation): https://sites.bc.edu/ies2015/wp-content/uploads/sites/196/2015/05/038-Knepp-Paper.pdf
- Schmidt, Numerical Simulation of Optical Wave Propagation (2010): https://www.spiedigitallibrary.org/ebooks/PM/Numerical-Simulation-of-Optical-Wave-Propagation-with-Examples-in-MATLAB/eISBN-9780819483270/10.1117/3.866274
- Sampling limits for split-step: https://arxiv.org/pdf/2208.03831
- Bosschaart et al., blood optical properties (Lasers Med Sci 29:453, 2014): https://doi.org/10.1007/s10103-013-1446-7
  (appendix table, hct 45 %, 1310 nm: compiled mu_s 44.2 /mm, g 0.978; theory 36.4 /mm, g 0.963; mu_a 0.21 /mm)
- Gong et al., OCT attenuation review (J Biomed Opt 25:040901, 2020; quotes the blood values 35 /mm, g 0.96 used here;
  table of arterial attenuation coefficients): https://repub.eur.nl/pub/126176/Repub_126176_O-A.pdf
  (this link was listed as "Bosschaart et al." until 7 Dec 2026; it is the review)
- Full list: see session 90d79c33.

## Update 26 Nov 2026 (Claude): coherence-gated MC, backscatter lobe, spikes, 12 mm run

Full discussion: Claude artifact https://claude.ai/artifact/NQ1MS7UT3Kr6BqyxCoBbwh
(replaces the deleted doc "Flow: chat transcript, 24-26 Nov 2026"). Parts 1-2b are verbatim; from part 2b item 3 onward the chat had been
compacted, so those parts are faithful reconstructions (user messages verbatim, replies condensed).

### Observables and terminology (agreed)
- G(Z,tau) = <i(t) i*(t+tau)>; G(Z,0) = <|i|^2> (Thrane's mean power); g = G/G(0).
- OCT measures only the optical path length L; gate depth Z_g = L/(2n). The turnaround depth z_m (deepest point of a path)
  is not observable. EHF assumes z_m = Z_g; the old plane-model MC (mc_transport, stage B/C) fixes z_m and has no gate.
  Real OCT fixes only Z_g. Indices: gamma path, e event, l EHF layer, j plane.

### Gated MC (`mc_gated.py`, `run_mc_gated.py`, GPU via CuPy, falls back to NumPy)
- Gaussian coherence window, 100 nm FWHM at 1310 nm, n = 1.326: |gamma_c|^2 FWHM 4.04 um in depth.
- Next-event estimator (`run_nee`) failed: variance from the forward peak, p(0)/p(pi) ~ 3e3 (PS Mie), 1e5 (GK blood).
- Junction estimator (`run`): independent source walk and detector walk (reverse-propagated detection mode), joined at the
  path's unique deepest vertex z_j. Pair weight mus p(-d_a.d_b) (x track lengths, below), Z_g = (L_a + L_b)/2 (geometric),
  Omega = Omega_a + Omega_b + k(-d_bx - d_ax) v(z_j). Pairs formed within (junction slab, lateral sinh bin) cells,
  bin_a = 10 um, bin_dt = 0.05 (0.5 um on axis, 1.6 um at 30 um, 49 um at 1 mm). Random plane offset u0 per batch
  (removed a comb bias, G0 0.82 of analytic).
- Default estimator now `estimator='track'`: new-depth flight pieces <= hp = 2.5 um, weight = length; pair weight
  mus p l_a l_b / (A dz). Junction cap `cap_deg` (15 deg in the 12 mm run): p replaced by p(15 deg) for smaller turns;
  removed weight in `cap_lost`. Validation: single-scattering G(Z,0) within 1 % of analytic, g within 1.5 % of EHF.
- Path cut-off: L_max = 2(Z_max + 6 sigma); lateral kill when (r_perp - 150 um) > (L_max - L).
- Bottom: `bottom='matched'` (transparent, index-matched; current) or `'static'` (same scattering, v = 0; next).
- Options of run_mc_gated.py: --media --nphot --batch --bottom --gk-alpha --dlam --dzj --cap-deg --zgmax --out --check
  --pconst (backscatter p = p(180) for every turn, diagnostic) --cpu. Output mcC_GX_<tag>.npz.
- Results (results_mcG, plane-crossing estimator without cap; treat blood with care, see spikes):
  shallow PS rates 15-20 % lower than the plane-model MC/EHF, caused by the Mie backscatter angular dependence (confirmed
  with --pconst). Deep, the gate lowers rates. Signal-weighted <z_m>/Z_g at 1.9 mm: 0.90 (PS 5), 0.74 (PS 10), 0.57 (blood).
- Kalkman-type shift: present in the signal-weighted <v(z_m)> vs Z_g (peak 1000 -> 1030 um PS 5, 1130 um PS 10; far-wall
  value 0.42 and 0.73), not visible as such in fitted decorrelation profiles. Ref: Kalkman, Bykov, Faber, van Leeuwen,
  Opt. Express 18(4), 3883-3892 (2010), doi:10.1364/OE.18.003883.

### Spikes (results_spikes/SUMMARY_spikes.md)
Single junction pairs carrying 10-60 % of a gate's signal (near-forward turn plus grazing plane crossing) broke the shallow
blood fit (chi2/n 24.9 vs 23.4 for the true profile). Track estimator + 15 deg cap: planes with plateau excess > 0.03 from
60 to 4; cap power bias 0.1 / 1.2 / 3.4 / 3.8 % (0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm), rates unchanged; fit to 0.6 mm converges
(chi2/n 4.68, true 27.3; error +0.4 / -0.9 / -6.5 % by mus z band).

### EHF with angle-dependent backscatter (`ehf_backscatter.py`, results_backscatter/SUMMARY_backscatter.md)
G = Int d2Delta P(Delta) J(x_d + Delta), P = 2D FT of p(pi - psi)/p(pi), J the EHF integral with the 2D separation
(x_d + Delta_x, Delta_y) at the backscattering plane. PS Mie lobe: radial kernel oscillates, integral 0.245; Gauss-Legendre
panels of 1 um to 16 um, 2-4 angles (`panel_nodes`), 100-260 J evaluations. Blood (GK 0.49): flat, no correction.
Forward test MC/(EHF+lobe) 1.00-1.01 where the gate has not moved light (PS 1; PS 5 to ~1 mm; PS 10 to ~0.5 mm).
Inversion via `iterate_lobe.py`: C = |g_lobe|/|g_EHF| from the plain-EHF estimate, data / C, refit.

Error, % of v_max, median per band (0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm), global fits on gated data:
| case | plain EHF | EHF + lobe |
|---|---|---|
| PS 1/mm | -2.7 / -4.9 / -5.2 / -2.5 | 0.0 / +0.1 / +1.9 / +3.1 |
| PS 5/mm | -10.2 / -12.8 / -8.0 / +41.4 | -4.5 / -4.7 / -5.7 / +7.6 |
| PS 10/mm (to 1.3 mm) | -6.2 / -10.1 / -6.9 / - | -1.7 / -7.6 / -4.1 / - |
| blood (to 1 mm) | -2.0 / -16.3 / - / - | (not needed) |
The remainder is the coherence gate (oblique paths assigned too deep). Peeling on gated data is unstable.
Full tables: results_invgated/SUMMARY_invgated.md.

### 12 mm run (done 26 Nov, see below and results_mcG12/SUMMARY_*.md): `run_mcG12.bat` -> `run_mcG12.py --jobs 6`
Gated MC for blood, PS 5, PS 10 with gates to 6 mm (paths to 12 mm), matched backdrop, track estimator, 15 deg cap,
batch 16384, into results_mcG12; then parallel global fits (results_mcG12/fits), the lobe iteration for PS, and
plot_mcG12_fits.py. With a transparent backdrop the gates <= 2 mm are unaffected by the extension.

### Code added 25-26 Nov
`mc_gated.py`, `run_mc_gated.py/.bat`, `plot_mc_gated.py`, `run_invgated.py/.bat`, `plot_invgated.py`, `peel_real.py`
(5th case field gk_alpha, 6th argv zmax), `invert_global.py` (--zfit; medium tags like ps5_pconst), `ehf_backscatter.py`,
`test_backscatter_forward.py`, `iterate_lobe.py` (<medium> <start npz> <iterations> [zfit] [stride] [procs] [src_dir]
[src_tag] [out_dir]), `run_mcG12.py/.bat`, `plot_mcG12_fits.py`.

### Open choices and next steps (26 Nov)
1. Cap angle (15 deg now; 5 deg halves the power bias but lets more variance through).
2. Run run_mcG12.bat; check the blood fits to 2 mm and the A-line tail beyond the channel.
3. Path-length (gate) correction of the small-angle model (candidate A: Fermi-Eyges transport with path delay) for the
   remaining -5 % (PS 5) and the deep errors; then candidates B-D (wide-angle events, CTE, correlation diffusion) against
   the gated MC.
4. Static diffusely scattering backdrop (`--bottom static`) once the matched case is understood.
5. Faster lobe quadrature if the lobe EHF is used inside the fit rather than as an iterated correction.

## Update 27 Nov 2026 (Claude): large-angle candidates A-C (results_models/SUMMARY_models.md)

Choices (Gijs): A both versions (exact for a quadratic structure function, Gaussian-cumulant with the real kernel); B split
at 60 deg, n <= 3 wide events; C full CTE solver. Reference: 12 mm gated MC (results_mcG12, `_zg6000_cap15`, 15 deg cap);
the 4 mm run (results_mcG) under-samples the far end of the channel for blood and PS 10.

### Models
- A (`ehf_delay.py`, `run_model_a.py` -> results_modelA): paraxial EHF plus the small-angle path delay
  sigma = 1/2 int theta_s^2 dz on each leg, so the gate selects L = 2 z_m + 2 sigma. Per start separation xi, mean and
  variance of the delay from the Rytov generating function; delay density Gaussian (exact Riccati + FFT version for
  quadratic b); G(Z_g) = int dz_m D(z_m, Z_g - z_m) with the coherence window.
- B (`model_b.py`, `run_model_b.py` -> results_modelB): n = 1 is A with b_<60; 2 and 3 wide events (> 60 deg) by QMC
  with paraxially dressed legs, Doppler phase at the wide events, leg decorrelation and beam transit factors.
  Normalised to the EHF (K = 1.0002).
- C (`model_c.py`, `SlabCTE`): discrete ordinates in transverse Fourier kappa and path-length Fourier omega.
  n = 1 matches the EHF to 5-9 %, but n = 2 depends on the azimuth count (ray effects: e^{-i kappa.s_perp l} with
  kappa l ~ 200 does not cancel as J0 does on a discrete azimuth set; slab/B 3.9-11.7 at 16 azimuths, 0.6-2.4 at 96).
  Paused by Gijs. Options: P_N in azimuth, or a QMC path integral to all orders.

### Forward results (results_models/models_forward_mcG12.*), rate model / gated MC
| medium | Z_g (um) | EHF | A | B |
|---|---|---|---|---|
| PS 5 | 1000 / 1600 / 1900 | 1.03 / 1.18 / 1.63 | 0.99 / 0.98 / 1.11 | 1.01 / 1.00 / 1.11 |
| PS 10 | 700 / 1000 / 1300 / 1900 | 1.07 / 1.06 / 0.90 / 2.17 | 1.13 / 1.20 / 1.11 / 1.10 | 1.13 / 1.20 / 1.09 / 1.07 |
| blood | 1000 / 1600 / 1900 | 1.37 / 1.21 / 2.72 | 1.49 / 1.50 / 1.41 | 1.38 / 1.24 / 1.31 |
The path delay removes the far-wall rate excess of the EHF; mid-channel in PS 10 and blood A and B raise the rate above
the MC (also with the exact quadratic delay, so not an artefact of the cumulant approximation). Signal: in blood B reaches
0.67 (1 mm) and 0.31 (1.9 mm) of the MC, PS 10 0.6 at 1.9 mm; B under-weights multi-wide paths by ~30 % in PS 5 at
1.7 mm, and its series does not converge in blood (G3/G1 ~ G2/G1 ~ 1.2-1.6). Neither A nor B contains enough large-angle
scattering.

### Inversions (`iterate_model.py`, results_modelfits, results_models/model_fits.*)
Additive correction D = |g_model| - |g_EHF| at the current estimate (start: plain-EHF fit), refit of |g| - D with the
plain EHF, 2 iterations. (A ratio correction, as in iterate_lobe.py, reached its clip value 10 in blood; abandoned.)
Error, % of v_max, median per band (0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm); chi2/n of the true profile:
| case | plain EHF | EHF + lobe | A | B |
|---|---|---|---|---|
| PS 5 | -9.4 / -12.1 / -6.1 / +49.2 (68) | -4.4 / -4.7 / -5.0 / +8.5 | -9.0 / -10.7 / -8.0 / +55.9 (44) | -8.8 / -10.7 / -8.6 / +56.6 (38) |
| PS 10 (to 1.3 mm) | -6.2 / -10.3 / -7.1 / - (13.7) | -1.8 / -7.8 / -4.3 / - | -5.4 / -11.8 / -12.4 / - (24.5) | -5.2 / -11.8 / -11.6 / - (23.5) |
| blood (to 2 mm) | -3.4 / -18.0 / -13.3 / +29.0 (228) | - | -2.6 / -21.5 / -23.9 / +7.7 (429) | -2.7 / -17.6 / -33.3 / +21.7 (264) |
A and B do not improve the retrieval; EHF + lobe remains the best for PS. The PS 5 iteration oscillates at the far wall
(1.5-2 mm: -12 % at it1, +56 % at it2), not converged.

### Code added 26-27 Nov
`ehf_delay.py`, `run_model_a.py`, `model_b.py`, `run_model_b.py`, `model_c.py`, `iterate_model.py`
(<A|B> <medium> <start npz> <nit> [--zfit --stride --procs --src --tag --out --dzc]), `plot_models_fwd.py`,
`plot_model_fits.py`. Typecheck: `uvx pyright` (pyrightconfig.json, 0 errors).

### Open next steps (27 Nov)
1. Large-angle multiple scattering is still missing (signal deficit and mid-channel rates in PS 10 and blood): a model to
   all orders in wide events (QMC path integral, or C with P_N in azimuth).
2. Damped or converged iteration for PS 5 at the far wall; or a lobe + A combination for PS.
3. Items 1, 4, 5 of the 26 Nov list (cap angle, static backdrop, faster lobe quadrature) remain open.

### Working arrangement from here
Recommended: Claude Code on HPZ4Calculator in this folder (it can run the .bat/.py jobs and read logs directly; see
CLAUDE.md). The folder is a git repository; commit after each validated step.

## Update 27 Nov 2026, later (Claude Code on HPZ4Calculator): model C as a path integral (results_modelC/SUMMARY_modelC.md)

Choice (Gijs): replace the slab CTE solver by a real-space path integral over wide events, to all orders. P_N in azimuth
was not pursued, because J_m(kappa s_perp l) needs m up to about kappa l ~ 150-200, which is as expensive as the
discrete azimuths that failed.
- Code: `model_c_path.py` (`WidePaths`, GPU via CuPy) and `run_model_c.py` (output in results_modelC; n = 1 and the EHF
  come from results_modelB). `compare_orders_c.py` compares order fractions with the MC tally `Hwide`. `model_c.py`
  (SlabCTE) is kept for reference.
- Method: analog Markov chains of wide (> 60 deg) events with the same dressed legs, overlap X, gamma and Doppler
  factors as B. Each vertex n >= 2 scores into a Z_g histogram. 2^24 chains take about 2 min per medium.
- Validation: n = 2, 3 reproduce B within the MC error (G and g(tau)); the sampled wide fraction equals 1 - b_f(0).
- Blood: the wide-order mix now matches the MC at all depths (n >= 4 is 0.49 vs 0.43 at 1.9 mm). Signal / MC goes from
  0.31 to 0.61 at 1.9 mm and from 0.67 to 0.77 at 1 mm. Rates are unchanged from B (1.27-1.35 times the MC from 0.7 mm).
- PS: C = B. The multi-wide orders are about 1/3 too weak relative to n = 1 (a per-order normalisation, not truncation).
- Conclusion: the remaining errors are per order (leg dressing, gamma, overlap), not in the number of wide events.
  An inversion with C was not run, since its rates equal B's.

### Open next steps (27 Nov, later)
1. Per-order diagnosis: an MC tally of G(Z_g, tau) split by wide count would show whether the blood rate excess sits in
   n = 1 or in all orders. This needs an mc_gated.py change and a GPU rerun; ask Gijs about run length.
2. Test the per-order hypotheses in C: (a) lateral forward spreading of the mid-legs in X, (b) the path delay on the
   in/out legs for n >= 2, (c) exact kinematics (angle saturation) of the legs for the rate.
3. Earlier items remain open: damped iteration for PS 5 at the far wall, lobe + A for PS, cap angle, static backdrop,
   faster lobe quadrature.

## Update 27 Nov 2026, evening (Claude Code): theta_c scan of model C (results_modelC/SUMMARY_thc_scan.md)

- Split angle theta_c = 60 / 45 / 30 / 20 deg for PS 5, PS 10 and blood. `run_model_c.py` now computes the n = 1 term
  itself (model A with b_<theta_c; 12 CPU jobs) and runs the chains on the GPU: 37 min in total.
- Power is now compared on the absolute scale, from the MC's single-scattering normalisation, with no fitted factor.
  The earlier one-scale comparisons (MC / EHF over 100-200 um) absorbed a factor 0.81 / 0.74 / 1.10 (PS 5 / PS 10 /
  blood) of the absolute scale.
- Blood: the 30-60 deg paraxial band caused the rate excess and the signal deficit. At 30 deg the rate is 1.01-1.13
  times the MC and the absolute signal 0.90-1.01, from 0.1 to 1.9 mm (60 deg: 1.20-1.35 and 0.54-0.92). At 20 deg the
  rate is 0.94-1.04. The order mix matches the MC tally.
- PS: the remaining excess is the n = 1 term (1.2-1.5 times the MC, the Mie backscatter lobe for light within the
  forward cone). The multi-wide terms are 0.9-1.0 at 30 deg. This corrects the earlier reading of a "multi-wide
  deficit". PS 10 mid-channel rate: 1.21 (60 deg) -> 1.06 (30) -> 0.96 (20).
- Not converged in theta_c: from 30 to 20 deg the blood rate drops by another 7-10 %. The statistical error at 20 deg is
  2-5 % (up to 14 %) with 2^24 chains.
- Frozen-path libraries (2^22 chains, pruned to 99.9 %) are in results_modelC/paths (2.2 GB, git-ignored, reproducible
  from the seed). `WidePaths.eval_paths(paths, vfun, taus, ...)` gives G(Z_g, tau) for any v(z). Validated against the run
  to 3e-5 unpruned and 8e-4 pruned.

### Open next steps (27 Nov, evening)
1. Settle convergence in theta_c: a quieter 20 deg run (2^26 chains, or variance reduction for the heavy-tailed scores)
   and 15 deg. Ask Gijs about GPU time.
2. PS: apply the backscatter-lobe correction (ehf_backscatter.py) to the n = 1 term within the forward cone.
3. Inversion with C: frozen-path G_wide(v) with an analytic Jacobian inside invert_global.py. The bottleneck is the n = 1
   term (model A, 5-8 min CPU per evaluation); options are a faster delay quadrature, the fixed-correction iteration of
   iterate_model.py, or scoring n = 1 from the same chains.
