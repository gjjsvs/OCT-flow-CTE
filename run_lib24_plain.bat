@echo off
rem Dropped by Gijs on 2 Dec 2026 (the smoothed 2^24 fits already fail at the far half); delete the next line to run it.
echo run_lib24_plain dropped (Gijs, 2 Dec 2026) & pause & exit /b 0
rem 2^24-chain library without smoothing (1 Dec 2026), for the comparison asked by Gijs: library size alone against
rem the 2^22 fits as run (run_lib24.bat has the smoothed fits). Synthetic data (unsmoothed truth) and MC data, gates
rem to 3 mm, plain-EHF start; needs the library made by run_lib24.bat. Outputs ..._z3000_n26L24p. About 3-4 h each.
rem One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
if not exist results_modelC\deep_blood\paths\paths_blood_th20_n24L.npz (echo library missing & pause & exit /b 1)
python -u run_invert_c.py --spec results_modelC/lib24_plain_spec.json --thc 20 --label _n26L24p --outer 3 --wide-chains 33554432 --lib-chunk 10000000 > results_modelC\fits\run_invert_lib24_plain.log 2>&1
pause
