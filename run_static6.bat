@echo off
rem Static backdrop with gates to 6 mm (1 Dec 2026, asked by Gijs). (1) Model C forward at the true profile with the
rem static medium (blood, v = 0 below the 2 mm channel) to 6 mm: n = 1 term (model A, 300 planes, CPU) and 2^26
rem chains, seed 2, with a 2^22-chain library (path length cap 12.1 mm; library checks in blocks). (2) Inversion from
rem the generic start with gates to 6 mm, as the static fit to 3 mm (..._z3000_n26g); library evaluation in blocks.
rem Estimated 1-1.5 h for (1) and 8-12 h for (2) (model A to 6 mm in every outer iteration). One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
if not exist results_modelC\case_static6\logs mkdir results_modelC\case_static6\logs
if not exist results_modelC\case_static6\modelC_blood_th20_n26.npz python -u run_model_c.py --media blood --thc 20 --nchain 67108864 --seed 2 --label _n26 --jobs 1 --lib-chunk 20000000 --out results_modelC/case_static6 --zmax 6000 --ref results_mcG12_cases --suffix _static_zg6000_cap15 > results_modelC\case_static6\logs\run.log 2>&1
python -u run_invert_c.py --spec results_modelC/static6_spec.json --thc 20 --label _n26 --outer 3 --wide-chains 33554432 --generic --skip-ehf --lib-chunk 10000000 > results_modelC\fits\run_invert_static6.log 2>&1
pause
