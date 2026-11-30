@echo off
rem Forward test of narrow-angle transport in the model-C chains (1 Dec 2026). The theta_c scan with gates to 6 mm
rem (fwd_deep6_thc.md) shows a deep rate excess of model C that grows with theta_c; the chains between wide events are
rem straight, so their transport rate lacks the narrow part D_th / 2 (0.195/mm of mu_s (1 - g) = 1.40/mm at 20 deg,
rem 0.315/mm at 30 deg). Runs with --leg-diff (narrow-angle diffusion in the mid legs) and --end-delay (path delay of
rem the dressed in/out legs), theta_c 20 and 30, and --leg-diff alone at 20 deg; 2^25 chains, seed 2, no library.
rem If the fix is right the theta_c dependence of the deep rate excess disappears. One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
python -u run_model_c.py --media blood --thc 30 20 --nchain 33554432 --seed 2 --label _n25lde --leg-diff --end-delay --nstore 0 --jobs 1 --reuse-n1 --out results_modelC/deep6_blood --zmax 2000 --zgate 6000 > results_modelC\deep6_blood\logs\run_lde.log 2>&1
python -u run_model_c.py --media blood --thc 20 --nchain 33554432 --seed 2 --label _n25ld --leg-diff --nstore 0 --jobs 1 --reuse-n1 --out results_modelC/deep6_blood --zmax 2000 --zgate 6000 > results_modelC\deep6_blood\logs\run_ld.log 2>&1
python -u compare_legdiff.py --src results_modelC/deep6_blood --runs "th20_n26:C 20, straight legs" "th30_n26:C 30, straight legs" "th20_n25lde:C 20, leg diffusion + end delay" "th30_n25lde:C 30, leg diffusion + end delay" "th20_n25ld:C 20, leg diffusion only" --noise th20_n26,th20_n26s3 --out results_modelC/deep6_blood/fwd_legdiff > results_modelC\deep6_blood\logs\compare_legdiff.log 2>&1
pause
