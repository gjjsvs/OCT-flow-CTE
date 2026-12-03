@echo off
rem Five more static-geometry path libraries with d (3 Dec 2026, agreed by Gijs; replaces the legacy model-C runs
rem run_static6, run_order_checks and run_static_g24 in the queue). Static medium (blood to 3 mm, v = 0 below the 2 mm
rem channel), 35/mm, theta_c 20 deg, 2^22 chains each, new seeds 8-12 (independent of every library so far). With d
rem stored they can be reweighted to other (mu_1, mu_2) (kernel_mus.py), to mu_2 = 0 for the matched backdrop, and pooled
rem with the seed-2 static library (and, for gates shallower than 2 mm, with the matched seeds 2, 4-7): a single library's
rem kernel carries heavy-tailed chain noise (results_kernel/mus/SUMMARY_mus.md: one chain makes <Q> 31 % high at
rem 1.5-2 mm). Wide stage only, about 8 min each. Output results_modelC/libd_static/paths/paths_blood_th20_n22s<seed>.npz.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
if not exist results_modelC\libd_static\logs mkdir results_modelC\libd_static\logs
for %%s in (8 9 10 11 12) do (
  python -u run_model_c.py --stage wide --media blood --thc 20 --nchain 4194304 --nstore 4194304 --seed %%s --label _n22s%%s --out results_modelC/libd_static --zmax 3000 --ref results_mcG12_cases --suffix _static_zg6000_cap15 > results_modelC\libd_static\logs\wide_s%%s.log 2>&1
  call echo static library seed %%s done %%date%% %%time%%
)
pause
