@echo off
rem Which part of model C is off (1 Dec 2026, asked by Gijs; checks #2 and #3 of SUMMARY_deep6.md):
rem #2 the two narrow-angle options separately at theta_c 30 (leg diffusion alone, end delay alone), and end delay
rem    alone at 20 (leg diffusion alone and both exist), 2^25 chains, seed 2, gates to 6 mm; about 20 min each;
rem #3 the blood gated MC rerun with an Hwide tally at 20 deg (same arguments and seed as results_mcG12, so the walks
rem    are the same; check_mc_reproduce.py compares), about 1.6 h;
rem then the absolute signal per number of wide events, model C / MC, at 30 and 20 deg (compare_orders_abs.py).
rem One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
set D=results_modelC\deep6_blood
python -u run_model_c.py --media blood --thc 30 --nchain 33554432 --seed 2 --label _n25ld --leg-diff --nstore 0 --jobs 1 --reuse-n1 --out results_modelC/deep6_blood --zmax 2000 --zgate 6000 > %D%\logs\run_ld30.log 2>&1
python -u run_model_c.py --media blood --thc 30 20 --nchain 33554432 --seed 2 --label _n25ed --end-delay --nstore 0 --jobs 1 --reuse-n1 --out results_modelC/deep6_blood --zmax 2000 --zgate 6000 > %D%\logs\run_ed.log 2>&1
if not exist results_mcG12_w20 mkdir results_mcG12_w20
if not exist results_mcG12_w20\mcC_GX_blood_zg6000_cap15.npz python -u run_mc_gated.py --media blood --zgmax 6000 --cap-deg 15 --nphot 10000000 --batch 16384 --wide 20 30 60 --out results_mcG12_w20 > results_mcG12_w20\mc_blood.log 2>&1
python -u check_mc_reproduce.py results_mcG12_w20/mcC_GX_blood_zg6000_cap15.npz results_mcG12/mcC_GX_blood_zg6000_cap15.npz > results_mcG12_w20\check_reproduce.log 2>&1
python -u compare_orders_abs.py --thr 30 --runs "th30_n26:straight legs" "th30_n25ld:leg diffusion" "th30_n25ed:end delay" "th30_n25lde:both" --out %D%/orders_abs_th30_split > %D%\logs\orders_abs.log 2>&1
python -u compare_orders_abs.py --ref results_mcG12_w20 --thr 20 --runs "th20_n26:straight legs" "th20_n25ld:leg diffusion" "th20_n25ed:end delay" "th20_n25lde:both" --out %D%/orders_abs_th20 >> %D%\logs\orders_abs.log 2>&1
pause
