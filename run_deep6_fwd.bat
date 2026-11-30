@echo off
rem Model C with gates to 6 mm (1 Dec 2026; Gijs: use the long paths, the MC rate keeps rising to 6 mm). Medium
rem (channel + matched backdrop) to 2 mm, gates to 6 mm (path length cap 12100 um), 2^26 chains each:
rem  - theta_c 20, seed 2, with library (for the inversions to 6 mm)
rem  - theta_c 20, seed 3, no library (synthetic data for the exact-model test; independent of the seed-2 library)
rem  - theta_c 15 / 25 / 30, seed 2, no library (does the rate excess below the channel depend on theta_c?)
rem One GPU job at a time: start after the running GPU job has finished.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
if not exist results_modelC\deep6_blood\logs mkdir results_modelC\deep6_blood\logs
python -u run_model_c.py --media blood --thc 20 --nchain 67108864 --seed 2 --label _n26 --jobs 1 --out results_modelC/deep6_blood --zmax 2000 --zgate 6000 > results_modelC\deep6_blood\logs\run_th20.log 2>&1
python -u run_model_c.py --media blood --thc 20 --nchain 67108864 --seed 3 --label _n26s3 --nstore 0 --jobs 1 --reuse-n1 --out results_modelC/deep6_blood --zmax 2000 --zgate 6000 > results_modelC\deep6_blood\logs\run_th20s3.log 2>&1
python -u run_model_c.py --media blood --thc 15 25 30 --nchain 67108864 --seed 2 --label _n26 --nstore 0 --jobs 3 --out results_modelC/deep6_blood --zmax 2000 --zgate 6000 > results_modelC\deep6_blood\logs\run_scan.log 2>&1
python -u plot_thc_scan.py --src results_modelC/deep6_blood --media blood --runs 15:_n26 20:_n26 25:_n26 30:_n26 --zmax 6000 --out results_modelC/deep6_blood/fwd_deep6_thc --title "blood, gates to 6 mm" > results_modelC\deep6_blood\logs\plot.log 2>&1
python -u plot_thc_scan.py --src results_modelC/deep6_blood --media blood --runs 20:_n26s3 --zmax 6000 --out results_modelC/deep6_blood/fwd_deep6_seed3 --title "blood, gates to 6 mm, seed 3" >> results_modelC\deep6_blood\logs\plot.log 2>&1
pause
