@echo off
rem Inversions of the three new blood cases (30 Nov 2026): plain EHF (continuation from the generic shape), then model C
rem (theta_c 20 deg, frozen-path library, 3 outer iterations, 2^25-chain control variate) started from the EHF fit.
rem Needs results_mcG12_cases\mcC_GX_*.npz and results_modelC\case_*\ (run_cases_new.bat). One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
python -u run_invert_c.py --spec results_modelC/cases_spec.json --thc 20 --label _n26 --outer 3 --wide-chains 33554432 > results_modelC\fits\run_invert_cases.log 2>&1
pause
