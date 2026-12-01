@echo off
rem Static backdrop, model C, generic start, gates only to 2.4 mm (Gijs, 1 Dec 2026). Below 2.4 mm the static and matched
rem MC data are practically the same (light from below the channel 0 % of the signal to 2.25 mm). If the far half stays
rem as good as with gates to 3 mm, the static fit's better far half comes from its library (chain noise), not from light
rem below the channel. Same library and model as run_static_generic.bat. Output invc_blood_static_zg6000_cap15_C_th20_z2400_n26g.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
python -u run_invert_c.py --spec results_modelC/static_g24_spec.json --thc 20 --label _n26 --outer 3 --wide-chains 33554432 --generic --skip-ehf > results_modelC\fits\run_invert_static_g24.log 2>&1
pause
