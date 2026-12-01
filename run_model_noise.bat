@echo off
rem Option 4 (1 Dec 2026, asked by Gijs): model C with residuals weighted by data + model chain noise
rem (invert_model_c.py --model-noise 1: sigma_tot^2 = sigma(Z)^2 + var_cv, var_cv from the two halves of each
rem control-variate run). Same cases, library, start and chain counts as the unweighted fits with gates to 3 mm:
rem synthetic data (exact-model test, unsmoothed truth) and the MC data, matched backdrop. Outputs ..._z3000_n26mn.
rem About 2-3 h each. One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
python -u run_invert_c.py --spec results_modelC/model_noise_spec.json --thc 20 --label _n26mn --outer 3 --wide-chains 33554432 --model-noise 1 > results_modelC\fits\run_invert_model_noise.log 2>&1
pause
