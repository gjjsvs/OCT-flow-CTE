# CLAUDE.md: OCT flow decorrelation under multiple scattering

Project goal: a physical model of the OCT signal with multiple scattering and flow, and a validated inversion that
reconstructs the flow profile in blood to about 2 mm depth from g(tau) curves (A-lines up to 6 mm). The coherence-gated
Monte Carlo (`mc_gated.py`) is the validation standard; the EHF/Rytov model (with real phase function) is the baseline
inversion model; large-angle models (candidates A-D in HANDOVER.md) are to be benchmarked against the gated MC.

Read HANDOVER.md first (history, results, open choices). The full discussion is in the Claude artifact
https://claude.ai/artifact/NQ1MS7UT3Kr6BqyxCoBbwh.

## Environment (HPZ4Calculator, Windows 11, RTX 3090 24 GB, 12 cores)
- Activate: `call D:\users\Gijs\Flow\env.bat` (Miniforge env `D:\Users\Gijs\Flow\flowenv`: Python 3.12, NumPy 2.5,
  SciPy 1.17, Matplotlib 3.11, CuPy 14.2, CUDA runtime 13.2). `check_env.bat` writes env_report.txt.
  Always run Python through env.bat (`cmd /c "call D:\users\Gijs\Flow\env.bat && python ..."`): the bare
  `flowenv\python.exe` crashes (0xC06D007F) at the first NumPy matrix product, because `Library\bin` (MKL) is not on PATH.
  env.bat changes the working directory: `cd /d` to the project folder after calling it (as the batch-file convention
  below does), otherwise relative paths fail. A helper .bat that forwards arguments must use `%*`, not `%1`.
- No fork on Windows: parallel fits run as separate processes (see run_mcG12.py, `--jobs`), not multiprocessing pools
  that rely on fork.
- GPU memory: gated MC batch 16384 is safe; 32768 was used for the plane-crossing estimator. Lean dtypes in
  `_walks_track` (float32/int16/uint8) are deliberate.
- Batch files: CRLF, `@echo off`, `call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)`, `cd /d "%~dp0"`, end with `pause`.
- Long runs: write logs to `results_*/logs`, check progress there; do not start a second GPU job while one is running.
- Do not fill the cores with CPU batches (parallel solver parts, CPU MC seeds) while a GPU job is running: at most about
  6 processes, at Idle priority (`(Get-Process -Id ..).PriorityClass = 'Idle'`). On 3 Dec 2026, 24 CPU processes at
  normal priority slowed the gated MC about six times; Idle priority alone did not bring it back to its normal pace.

## Current code
| file | role |
|---|---|
| `mc_gated.py` | Coherence-gated MC, class `MCG`; junction estimator (`run`, default `estimator='track'`, `cap_deg`), NEE (`run_nee`, failed, kept for reference) |
| `run_mc_gated.py` | CLI for MCG (--media --nphot --batch --bottom --gk-alpha --dlam --dzj --cap-deg --zgmax --out --check --pconst --cpu --dch --vmax --skew: channel depth, max velocity, asymmetric profile; --profile skewexp/blunt3: out-of-family profiles of kernel_closure.xprofile; --mus-bottom: static bottom with its own mu_s, two-layer free paths, track estimator only; --seed) |
| `test_mc_gated_layers.py`, `run_mc_xprof.bat` | CPU checks of --profile and --mus-bottom (defaults bit-identical to the previous code, profiles against xprofile, two-layer free paths, single scattering with two layers; log in results_mcG12_cases); the 12 mm MC runs of skewexp / blunt3 (matched and static bottom) and of the Poiseuille profile with a static bottom of half mu_s (seed 2) |
| `ehf_fast.py` | 3D paraxial EHF with real phase function (20-Gaussian kernel), plane velocity v(Z) |
| `ehf_backscatter.py` | EHF with angle-dependent backscatter lobe (`EHFback`, `panel_nodes`) |
| `invert_global.py` | Global B-spline LM inversion with depth continuation (--zfit) |
| `iterate_lobe.py` | Iterated lobe correction of gated data, then refit |
| `peel_real.py` | Layer peeling (unstable on gated data; reference only) |
| `run_mcG12.py/.bat` | 12 mm gated MC (gates to 6 mm) + fits + plots |
| `plot_mc_gated.py`, `plot_invgated.py`, `plot_mcG12_fits.py` | Figures |
| `model_c_path.py`, `run_model_c.py`, `compare_orders_c.py` | Model C: wide events to all orders (path integral, GPU; `PathEval` for repeated library evaluation); stages n1 / n1lobe (PS backscatter lobe) / wide / combine, --label, --dch/--vmax/--skew, --zgate (gates below the medium), --mus (wide stage at another homogeneous mu_s, 1/mm); libraries also store the lateral distance d of each vertex from the beam axis (`test_model_c_d.py`: sampling unchanged, W recomputed from z1, zn, d); order fractions vs MC |
| `plot_thc_scan.py`, `results_modelC/paths/` | Model C split-angle scan vs MC (absolute power scale); frozen-path libraries (git-ignored) for inversion |
| `invert_model_c.py`, `run_invert_c.py` | Global inversion with model C (frozen-path library, n = 1 correction from model A, control-variate chain run per outer iteration) or the plain EHF; driver running the cases one GPU job at a time |
| `sigma_invert_c.py`, `chi2_true_own.py` | Formal sigma_v of a finished model-C fit; objective at the estimate vs the true profile with the fit's own model, and the split of the model difference into n = 1 and wide parts (CPU; `--lib-chunk` for 2^24-chain libraries). Checks of why the exact-model test fails at the far half: `results_modelC/fits/checks/` (modulus_bias.py, rate_seeds.py, rate_step.py; SUMMARY_smooth.md) |
| `jac_farwall.py` | Jacobian column norms per gate band for chosen spline coefficients at the true profile (which gates see the far wall; CPU, no fit needed) |
| `make_synth.py` | Synthetic MC-format data from a model-C forward run (other chain seed than the fit's library) with the MC noise level, for the exact-model inversion test (`--smooth-wide`: truth smoothed as the fit's model) |
| `lib_noise_check.py` | Noise of the library's v-dependence G_lib(v) - G_lib(v_k), from two half libraries (even / odd chain id) evaluated at a fit's estimate and the true profile (CPU), with and without smoothing |
| `test_patheval_chunk.py` | Chunked library evaluation (`PathEval(chunk=)`, `WidePaths.eval_paths_chunked`, `chain_cuts`) against the unchunked one (CPU); `--lib-chunk` in run_model_c.py / invert_model_c.py / run_invert_c.py for libraries much larger than 2^22 chains (off by default) |
| `test_model_noise.py`, `plot_noise_remedies.py` | CPU checks of `invert_model_c.py --model-noise kappa` (option 4: residuals weighted by sigma(Z)^2 + kappa var_cv, var_cv the chain noise of the model's modulus of g from the two halves of each control-variate run; off by default); comparison of the chain-noise remedies (2^22 library as run, 2^24 library, smoothing, model-noise weights) on the synthetic and MC data |
| `smooth_noise_check.py` | Chain noise of model C (two seeds) against the data noise per depth band, and the noise and bias of `invert_model_c --smooth-wide` (wide part smoothed over gates; off by default) |
| `compare_legdiff.py`, `test_model_c_legdiff.py` | Band means of rate and signal ratio C / MC for model-C variants (theta_c, seeds, narrow-angle options); CPU checks of the options `WidePaths(leg_diff=, end_delay=)` (off = previous code bit for bit; chain transport rate = mu_s (1 - g) with leg_diff) |
| `plot_chain_conv.py`, `test_chain_checkpoints.py` | Model C at the true profile vs the gated MC against the number of chains N (rate and signal ratio, chi2 per point against the MC data, chain noise from two seeds); chains from `run_model_c.py --checkpoints` (running wide histogram at given chain counts, H_cp / n_cp), the library's Hs and full runs; CPU check that checkpoints leave the sampling unchanged |
| `model_d.py`, `test_model_d.py`, `compare_model_d.py` | Model D: deterministic path-length-resolved correlation diffusion (shear absorption K0^2 tau^2 l2 v'^2 / 15, matched or static backdrop; CPU, no chains); checks (image solution, Doppler-phase MC); comparison with the gated MC and model C (results_modelD/SUMMARY_modelD.md: the local shear term overestimates the phase variance of detected paths 1.6-1.8 times; the 3-5 % agreement with the static MC from 3 mm is a cancellation of errors; not usable as built) |
| `model_c_forced.py`, `test_model_c_forced.py` | Forced detection for model C (subclass ForcedPaths; same chains as WidePaths.run, analog H and forced Hf from one run): unbiased, but only 1.1-1.8 times less variance because the tail moves to final turns just above theta_c (results_modelC/forced/SUMMARY_forced.md); not adopted |
| `chain_noise_anatomy.py` | Where model C's chain noise comes from (CPU; results_modelC/chain_noise/SUMMARY_chain_noise.md): heavy tails from the beam overlap X of chains returning near the axis; integrating the last leg (forced detection onto the beam line) estimated to cut the variance 10-100 times at 1-2.5 mm |
| `kernel_closure.py`, `kernel_analyse.py` | Doppler-variance kernel of model C (deterministic alternative, models doc section 12; CPU): per-score tau^2 and tau^4 coefficients from a frozen-path library, kernel K(Z_g) in the fits' B-spline basis, exact library evaluations at test profiles (`--bfix`: b_c series below 0.25 um, `--half`; out-of-family profiles skewexp, blunt3, tube18 in `xprofile`), `scalar_moments` (tau^2 / tau^4 scalars at one profile, for kappa; `--check-scalar`), kernel in the parametric family's own basis for an assumed wall other than 2 mm (`--basis-dfit`); closure test (Gaussian, fourth cumulant, Pade, deepest-vertex mixture), half-library split, Fisher analysis, LM fits with the kernel model (results_kernel/SUMMARY_kernel.md) |
| `kernel_param.py`, `plot_kernel_param.py`, `plot_kernel_param2.py`, `param_misspec_check.py` | Parametric profiles with the kernel model (walls known; v = (1 - u^2)(a0 + a1 u + a2 u^2 + a3 u^3), K = 1..4: v_max / v_mean, skew, bluntness, second asymmetry; CPU): Fisher precision, fits of exact-model and MC data (Poiseuille, skew 0.8, out-of-family profiles), kappa from a reference profile or the data's own, `--outer N` (kappa recomputed at the estimate), `--dfit` (assumed far wall; needs `kernel_closure.py --basis-dfit`), `--case static` (MC data with blood at rest below the channel; kernel from the static model-C library, `kernel_closure.py --case static --moments`; Delta, reference kappa and W0 from the static model-C runs; n = 1 EHF in the 3 mm medium); `--moments f1,f2,.. [--pool-below Z] [--mtag]` (kernel from several libraries pooled, e.g. seeds; static pooled with matched libraries only in the gate bins shallower than 2 mm, where the backdrop does not enter; with `--kappa own`, no `--outer`); family error and closure error of the out-of-family tests (results_kernel/param/SUMMARY_param.md) |
| `kernel_mus.py`, `test_kernel_mus.py`, `validate_kernel_mus.py`, `kernel_param_mu.py`, `run_lib_d.bat`, `run_lib_static_seeds.bat` | Kernel model at other scattering coefficients mu_1 (channel, z < 2 mm) and mu_2 (below) by importance reweighting of a library with d stored (`run_lib_d.bat`: seed-2 libraries with d, and a 30/mm static library for validation; `run_lib_static_seeds.bat`: five more static libraries with d, seeds 8-12, for pooling, since one library's kernel has heavy-tailed chain noise, results_kernel/mus/SUMMARY_mus.md); `moments_mu` (kernel moments at (mu_1, mu_2)), layered dressed beams, `EHFlayer` (n = 1 EHF with two layers); CPU checks on small libraries (`test_kernel_mus.py`), validation on the full libraries (`validate_kernel_mus.py` -> results_kernel/mus/validate.md: identity at the reference, mu_2 = 0 against the matched library, 35 -> 30/mm against the sampled library); fits of the profile with mu_1, mu_2 (`kernel_param_mu.py`: kernel interpolated on a mu grid; `--pool`: gate bins shallower than 2 mm pooled with the matched seeds, mu_1 fixed at 35/mm) |
| `cte_slab.py`, `test_cte_slab.py`, `test_cte_adjoint.py`, `cte_slab_mc.py`, `compare_cte_slab.py` | Correlation transfer without chains, first step (models doc section 12b; CPU): laterally integrated slab (transverse wavenumber 0, broad detection, no beam and no gate estimator yet), moments <Omega^2>, <Omega^4> of the Doppler frequency of the detected light per path length from six plane-parallel transport solves per Laplace variable (class `SlabCTE`: discrete ordinates, delta-M, exact eigenmodes in z, backdrop matched or static; `moments`, `density` (adjoint: depth density of the phase variance), `kernel_basis` (profile-independent kernel of <Omega^2> in a basis of v), `pgrid` / `to_path` (path-length inversion)); checks (analytic limits, two collisions, small MC; adjoint and kernel); reference MC with tallies per path length and depth (same walk as results_modelD/checks/slab_doppler_mc.py); comparison on the blood slab (`--stage solve --part i/n` in parallel processes with MKL_NUM_THREADS=1, then `--stage report` -> results_cte/SUMMARY_cte.md, compare_slab.md/.png). Second step (`test_cte_dir.py`, `compare_cte_gate.py`): `moments(muo=, pdf=)` resolves the exit direction (exact phase function for backward scattering at the last collision, because the truncated series rings at single backward angles); plane wave in and exit along the normal = transverse wavenumber 0 of the OCT geometry, at Z_g = l / 2; `cte_slab_mc.py --cones / --wlat / --profile` (exit cones, Gaussian lateral weights, other flow profiles); comparison with the gated MC per gate for Poiseuille, skew0.8, skewexp, blunt3 and the 1 mm channel (`--stage solve --profile ..`, `--stage report` -> compare_gate.md/.png): the beam's lateral selection changes <Omega^2> by 9-36 % from 0.5 mm and by a factor that depends on the profile within the channel (same to 2.5 % only below it), so laterally integrated moments times a beam factor are not a model of the gate. Third step (`cte_beam.py`, `test_cte_beam.py`, `compare_cte_beam.py`): the transport solution at a transverse wavenumber k (class `BeamCTE`: azimuthal orders 0..M coupled by the lateral streaming term, stacked into one system and solved with SlabCTE's routines; flow along and across k; matched backdrop, second moment), lateral weight exp(-rho^2 / w^2) as an integral over k (`lateral_weight`); `--stage solve --part i/n [--kmid]` then `--stage report` -> compare_beam.md/.png. First attempt with k to 0.02 /um (w = 960, 480, 240 um), N = 32: agrees with the slab MC with lateral weights once the MC is smoothed in path length as the Laplace inversion is (200 um rms is too coarse below 1 mm); along z with w = 240 um within 1 % of the gated MC from 1.3 to 6 mm (k = 0: 10-25 % low). Fourth step (`run_cte_beam.py`, `report_cte_beam.py` -> compare_beam2.md/.png; BeamCTE with the half-size eigenproblem, static backdrop, fourth moment, several profiles per solve, modes shared between cases): `run_cte_beam.py --set full|lean --N --kmax --s [--pmin i: extend the Bromwich line] [--kfrom k: extend the wavenumbers] --part i/n`, then `report_cte_beam.py [--kext 0.08] [--fine 50]`. With w = 60-120 um within 1 % of the gated MC from 0.7 to 6 mm for Poiseuille, skew0.8, skewexp, blunt3, both backdrops (kurtosis within 0.03); N = 32, 48, 64 agree to 6e-5 from 0.5 mm; range of k about 2.4 / w, orders grow with log k above 0.02 /um; w = 30 um (k to 0.08 /um) within 1 % from 0.5 mm, 3 % at 0.3-0.4 mm, 7-13 % low at 0.1-0.2 mm (not converged in N there). Nine solver processes run 2.6 times slower each than one alone |
| `plot_ps_phasefn.py` | Mie phase functions of 4 and 5 um PS at 1310 nm (polar and Cartesian; n_m = 1.326 as in the runs, water n_m = 1.3202 in the table for comparison) -> results_mcC/ps_phasefn_4_5um.png/.md |
| `mc_transport.py`, `mc_stageC.py`, `phasefn.py`, `ehf_core.py` | Plane-model MC (fixed turnaround, no gate), phase functions, older EHF |

Model-C chain runs with the same seed and batch size are nested (chain sampling does not depend on v): the library and the
control-variate run are the first 2^22 / 2^25 chains of the forward run they come from. Use another seed for independent estimates.
model_c_path options `leg_diff` (narrow-angle diffusion in the mid legs) and `end_delay` (delay of the dressed in/out legs)
are off by default and not yet adopted (see results_modelC/deep6_blood/SUMMARY_deep6.md); runs with them draw more random numbers,
so they are not nested with runs without them.
Chain noise of model C exceeds the data noise beyond 1 mm (2-13 x in variance at 2^25 control-variate chains); the exact-model
test fails at the far wall because of it. `invert_model_c.py --smooth-wide 200` smooths the wide part over gates from 1 mm
(results_modelC/fits/SUMMARY_smooth.md); off by default.
`invert_model_c.py --model-noise 1` instead weights the residuals by data plus control-variate chain noise (chi2 then also reported with the data noise only, `chi2_data`); off by default.

## Conventions
- Units: um, us, um/s internally; v_max = 5 mm/s, channel 2 mm, w0 = 30 um, focus 1000 um, lambda 1.31 um, n = 1.326.
- Media tags: ps1, ps5, ps10 (4 um PS Mie), blood (GK; alpha 0.49 in the gated runs), suffixes _static, _pconst, _zg<..>, _cap<..>.
- Symbols (keep consistent): G(Z,tau) = <i(t) i*(t+tau)>, g = G/G(0); Z_g = L/(2n) gate depth; z_m turnaround depth;
  gamma path, e event, l EHF layer, j plane; Omega path Doppler frequency; x_d = -v(Z) tau; p phase function per sr.
- Errors are reported as median (rms) of v_est - v_true in % of v_max per depth band 0-0.5 / 0.5-1 / 1-1.5 / 1.5-2 mm.

## Validation habits
- Every new estimator or model: single-scattering / analytic limit first (`--check`), then compare with the previous
  estimator on the same walks, then with the EHF where it should hold.
- Converge quadratures (refine until the result stops changing) before reporting a number.
- Inversions: score against the true profile only; report chi2/n of the fit and of the true profile.
- Write a SUMMARY_*.md in each results folder with the numbers and the caveats.
- Commit to git after each validated step; do not overwrite results that earlier summaries cite.

## Style
- No emojis, no exclamation marks; candour about errors, including own earlier mistakes.
- References: give them for scientific claims, never invent one, verify each (DOI or publisher page) before citing.
- Introduce symbols on first use and keep them consistent with the list above.
- Ask Gijs before choices that change the physics or cost hours of GPU time (cap angle, backdrop, run length).
