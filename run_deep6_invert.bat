@echo off
rem Baseline blood (MC data), model C with gates to 6 mm (1 Dec 2026), library deep6_blood, start = plain-EHF fit to
rem 2 mm. Needs run_deep6_fwd.bat first. One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
python -u run_invert_c.py --spec results_modelC/deep6_spec_blood.json --thc 20 --label _n26 --outer 3 --wide-chains 33554432 > results_modelC\fits\run_invert_deep6_blood.log 2>&1
pause
