@echo off
rem Three new blood cases (30 Nov 2026): gated MC, model C forward runs and libraries, plain-EHF and model-C inversions.
rem One GPU job at a time. Logs in results_mcG12_cases\ and results_modelC\case_*\logs, results_modelC\fits.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
if not exist results_mcG12_cases mkdir results_mcG12_cases
rem start test for the model-C fit: generic shape + depth continuation (PS 10, baseline data)
python -u run_invert_c.py --cases ps10 --thc 20 --label _n26 --outer 3 --wide-chains 33554432 --generic --skip-ehf > results_modelC\fits\run_invert_c_ps10_generic.log 2>&1
python -u run_mc_gated.py --media blood --skew 0.8 --zgmax 6000 --cap-deg 15 --nphot 10000000 --batch 16384 --out results_mcG12_cases > results_mcG12_cases\mc_skew.log 2>&1
python -u run_mc_gated.py --media blood --dch 1000 --vmax 10000 --zgmax 6000 --cap-deg 15 --nphot 10000000 --batch 16384 --out results_mcG12_cases > results_mcG12_cases\mc_D1000.log 2>&1
python -u run_mc_gated.py --media blood --bottom static --zgmax 6000 --cap-deg 15 --nphot 10000000 --batch 16384 --out results_mcG12_cases > results_mcG12_cases\mc_static.log 2>&1
python -u run_model_c.py --media blood --thc 20 --nchain 67108864 --seed 2 --label _n26 --reuse-n1 --jobs 1 --out results_modelC/case_skew --skew 0.8 --ref results_mcG12_cases --suffix _skew0.8_zg6000_cap15 > results_modelC\case_skew\logs\run.log 2>&1
python -u run_model_c.py --media blood --thc 20 --nchain 67108864 --seed 2 --label _n26 --reuse-n1 --jobs 1 --out results_modelC/case_D1000 --dch 1000 --vmax 10000 --zmax 1000 --ref results_mcG12_cases --suffix _D1000_v10_zg6000_cap15 > results_modelC\case_D1000\logs\run.log 2>&1
python -u run_model_c.py --media blood --thc 20 --nchain 67108864 --seed 2 --label _n26 --reuse-n1 --jobs 1 --out results_modelC/case_static --zmax 3000 --ref results_mcG12_cases --suffix _static_zg6000_cap15 > results_modelC\case_static\logs\run.log 2>&1
rem the case inversions (run_invert_c.py --spec results_modelC/cases_spec.json) are started separately
pause
