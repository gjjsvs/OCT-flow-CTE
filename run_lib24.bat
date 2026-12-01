@echo off
rem Queued 1 Dec 2026 (approved by Gijs), after the leg-diffusion test and before run_smooth_wide.bat. Library of 2^24 chains instead of 2^22 (gates to 3 mm), with the wide
rem part smoothed (w1 = 200 um). The half-library check (results_modelC/fits/SUMMARY_smooth.md) puts the library noise of
rem the v-dependence at 0.6-7.5 per point (against the data noise) at 1-3 mm with 2^22 chains and smoothing, and at
rem 0.2-1.9 with 2^24 chains. (1) forward run of 2^24 chains, seed 2 (nested with the existing runs), storing all
rem chains as the library (about 170 M vertices before pruning, 92 M after, 2.4 GB), chunked library checks; about
rem 40 min. (2) exact-model test and (3) MC data, gates to 3 mm, smoothed, with this library and --lib-chunk (the
rem evaluation is about 4 times slower; perhaps 3-4 h per fit). One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
if not exist results_modelC\deep_blood\paths\paths_blood_th20_n24L.npz python -u run_model_c.py --media blood --thc 20 --nchain 16777216 --nstore 16777216 --lib-chunk 20000000 --seed 2 --label _n24L --jobs 1 --reuse-n1 --out results_modelC/deep_blood --zmax 2000 --zgate 3000 > results_modelC\deep_blood\logs\run_n24L.log 2>&1
python -u run_invert_c.py --spec results_modelC/lib24_spec_blood.json --thc 20 --label _n26w200L24 --outer 3 --wide-chains 33554432 --smooth-wide 200 --smooth-from 1000 --lib-chunk 10000000 > results_modelC\fits\run_invert_lib24.log 2>&1
pause
