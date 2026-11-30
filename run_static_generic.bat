@echo off
rem Static-backdrop case, model C to 3 mm, started from the generic shape with depth continuation (30 Nov 2026).
rem The first fit (start = plain-EHF fit to 3 mm) ended in a wrong basin: the EHF start had a negative layer near the
rem surface and 30 % of the amplitude. Output invc_blood_static_zg6000_cap15_C_th20_z3000_n26g (the first fit is kept).
rem One GPU job at a time: start after run_deep_gates.bat has finished.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
python -u run_invert_c.py --spec results_modelC/static_generic_spec.json --thc 20 --label _n26 --outer 3 --wide-chains 33554432 --generic --skip-ehf > results_modelC\fits\run_invert_static_generic.log 2>&1
pause
