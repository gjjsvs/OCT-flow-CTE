@echo off
rem Same-chain test of model C's response to the backdrop below the 2 mm channel (4 Dec 2026, agreed by Gijs).
rem The independent static and matched leg-diffusion runs (results_modelC/case_static6/SUMMARY_static6_legdiff.md) are
rem too noisy at 2-3 mm. Here one static run tags every score whose path has been deeper than 2 mm (--tag-below 2000,
rem model_c_path WidePaths.run zbelow; test_model_c_tag.py): H - Hbelow is the same chains' matched-backdrop estimate,
rem so the share of the power from below the wall comes without the noise of two independent runs.
rem (1) straight legs, seed 8, medium to 3 mm, 2^22 chains: the chains of the static library seed 8
rem     (results_modelC/libd_static); H must equal that run's H bit for bit, and the share must equal the kernel
rem     reweighting of that library to mu_2 = 0 (results_kernel/mus/kc_n22s8_static_mu35_*). About 5 min.
rem (2) leg diffusion + end delay, seed 3 (independent of the seed-2 run), static medium to 6 mm, gates to 6 mm,
rem     2^24 chains; n = 1 term reused from results_modelC/case_static6. About 25 min.
rem One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
if not exist results_modelC\tag_below\logs mkdir results_modelC\tag_below\logs
python -u run_model_c.py --stage wide --media blood --thc 20 --nchain 4194304 --nstore 0 --seed 8 --label _n22s8tag --tag-below 2000 --out results_modelC/tag_below --zmax 3000 --ref results_mcG12_cases --suffix _static_zg6000_cap15 > results_modelC\tag_below\logs\wide_n22s8tag.log 2>&1
echo straight seed-8 tagged run done, exit code %errorlevel%
python -u run_model_c.py --media blood --thc 20 --nchain 16777216 --seed 3 --label _n24s3lde_tag --leg-diff --end-delay --tag-below 2000 --nstore 0 --jobs 1 --reuse-n1 --out results_modelC/case_static6 --zmax 6000 --ref results_mcG12_cases --suffix _static_zg6000_cap15 > results_modelC\case_static6\logs\run_n24s3lde_tag.log 2>&1
echo leg-diffusion tagged run done, exit code %errorlevel%
pause
