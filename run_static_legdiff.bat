@echo off
rem Static backdrop with narrow-angle transport in the model-C chains, gates to 6 mm (4 Dec 2026, asked by Gijs).
rem Model C with straight legs responds 1.4-3 times too strongly to the backdrop at 2.25-3 mm, in power and in rate
rem (results_kernel/mus/SUMMARY_mus.md, power_match.md); with --leg-diff --end-delay the matched depth shape of the power
rem is flat to 6 mm (results_modelC/deep6_blood/fwd_legdiff.md). This run is the static counterpart of the matched run
rem results_modelC/deep6_blood/modelC_blood_th20_n25lde.npz: theta_c 20, 2^25 chains, seed 2, static medium (blood,
rem v = 0 below the 2 mm channel) to 6 mm, gates to 6 mm; n = 1 term (model A, 300 planes, CPU, about 1 h) computed
rem alongside the chains. No library. Estimated about 1 h. One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
if not exist results_modelC\case_static6\logs mkdir results_modelC\case_static6\logs
python -u run_model_c.py --media blood --thc 20 --nchain 33554432 --seed 2 --label _n25lde --leg-diff --end-delay --nstore 0 --jobs 1 --reuse-n1 --out results_modelC/case_static6 --zmax 6000 --ref results_mcG12_cases --suffix _static_zg6000_cap15 > results_modelC\case_static6\logs\run_lde.log 2>&1
echo static leg-diffusion run done, exit code %errorlevel%
pause
