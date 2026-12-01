@echo off
rem Model C forward accuracy against the number of chains (1 Dec 2026, asked by Gijs). Blood, theta_c 20, gates to
rem 6 mm, true profile, matched backdrop; seeds 2 and 3, 2^26 chains each without library, the running wide histogram
rem saved at 2^22, 2^23, 2^24, 2^25 and 2^26 chains (run_model_c.py --checkpoints). Seed 2 repeats the chains of
rem wide_blood_th20_n26 and seed 3 those of wide_blood_th20_n26s3: plot_chain_conv.py stops if their 2^26 (and the
rem library's 2^22) values differ. About 26 min GPU per seed. One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
set CP=4194304 8388608 16777216 33554432 67108864
python -u run_model_c.py --media blood --thc 20 --nchain 67108864 --seed 2 --label _n26cp --nstore 0 --checkpoints %CP% --jobs 1 --reuse-n1 --out results_modelC/deep6_blood --zmax 2000 --zgate 6000 > results_modelC\deep6_blood\logs\run_th20cp.log 2>&1
python -u run_model_c.py --media blood --thc 20 --nchain 67108864 --seed 3 --label _n26s3cp --nstore 0 --checkpoints %CP% --jobs 1 --reuse-n1 --out results_modelC/deep6_blood --zmax 2000 --zgate 6000 > results_modelC\deep6_blood\logs\run_th20s3cp.log 2>&1
python -u plot_chain_conv.py --src results_modelC/deep6_blood --wide th20_n26 th20_n26s3 th20_n26cp th20_n26s3cp --out results_modelC/deep6_blood/fwd_chain_conv > results_modelC\deep6_blood\logs\plot_chain_conv.log 2>&1
pause
