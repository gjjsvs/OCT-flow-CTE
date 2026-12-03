@echo off
rem Path libraries with the lateral distance d stored (3 Dec 2026), for reweighting the kernel model to other scattering
rem coefficients in the channel and below it (Gijs: fit the flow profile and mu_s of flow and background with the kernel
rem model). Same seed, batch, medium and path cap as the seed-2 libraries, so the chains are the same (nested): the
rem first 2^22 chains of results_modelC/case_static (static bottom, medium to 3 mm) and of results_modelC/deep_blood
rem (matched bottom, medium to 2 mm, gates to 3 mm); model_c_path.py stores d without changing the sampling
rem (test_model_c_d.py). Wide stage only, a few minutes each. New folders: the cited libraries are not overwritten.
rem Then, to validate the reweighting (kernel_mus.py): the static medium sampled directly at a homogeneous 30/mm
rem (seed 3, independent chains), against the 35/mm library reweighted to (30, 30).
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
if not exist results_modelC\libd_static\logs mkdir results_modelC\libd_static\logs
if not exist results_modelC\libd_deep\logs mkdir results_modelC\libd_deep\logs
if not exist results_modelC\libd_static30\logs mkdir results_modelC\libd_static30\logs
python -u run_model_c.py --stage wide --media blood --thc 20 --nchain 4194304 --nstore 4194304 --seed 2 --label _n26 --out results_modelC/libd_static --zmax 3000 --ref results_mcG12_cases --suffix _static_zg6000_cap15 > results_modelC\libd_static\logs\wide.log 2>&1
python -u run_model_c.py --stage wide --media blood --thc 20 --nchain 4194304 --nstore 4194304 --seed 2 --label _n26 --out results_modelC/libd_deep --zmax 2000 --zgate 3000 > results_modelC\libd_deep\logs\wide.log 2>&1
python -u run_model_c.py --stage wide --media blood --thc 20 --mus 30 --nchain 4194304 --nstore 4194304 --seed 3 --label _n22 --out results_modelC/libd_static30 --zmax 3000 --ref results_mcG12_cases --suffix _static_zg6000_cap15 > results_modelC\libd_static30\logs\wide.log 2>&1
pause
