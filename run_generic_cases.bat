@echo off
rem Model C from the generic start (half-sine on the known channel, amplitude by grid search, depth continuation) for
rem the matched backdrop and the skewed profile, gates to 3 mm (1 Dec 2026, asked by Gijs). Same library, chain counts
rem and outer iterations as the static retry (invc_blood_static_zg6000_cap15_C_th20_z3000_n26g), so that matched and
rem static backdrops are compared on equal terms; the skewed profile tests the start when the half-sine prior is off
rem (peak at 0.7 mm). Outputs invc_..._C_th20_z3000_n26g; the fits from the plain-EHF start are kept. About 3 h each.
rem One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
python -u run_invert_c.py --spec results_modelC/generic_spec_cases.json --thc 20 --label _n26 --outer 3 --wide-chains 33554432 --generic --skip-ehf > results_modelC\fits\run_invert_generic_cases.log 2>&1
pause
