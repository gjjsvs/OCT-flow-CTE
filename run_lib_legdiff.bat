@echo off
rem Leg-diffusion kernel libraries (4 Dec 2026, agreed by Gijs). The same-chain test (results_modelC/tag_below) showed
rem that narrow-angle diffusion in the legs with end delay (--leg-diff --end-delay) brings model C's response to the
rem backdrop at 2-3 mm close to the MC's (rate) or halfway there (power). The kernel libraries so far have straight legs.
rem Static medium (blood to 3 mm, v = 0 below the 2 mm channel), 35/mm, theta_c 20 deg, 2^22 chains each, seeds 2 and
rem 8-12 as the straight static set (for pooling), b_f table on 0.005 um (--bf-nr 40001, results_modelC/x_floor).
rem The libraries store zdeep (deepest point of each leg), so kernel_mus cuts them exactly to the matched backdrop
rem (mu_2 = 0); other mu_s cannot be reached by reweighting with leg diffusion (results_kernel/mus_ld/SUMMARY_mus_ld.md).
rem Wide stage only, about 12 min each. Output results_modelC/libld_static/paths/paths_blood_th20_n22s<seed>lde.npz.
rem One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
if not exist results_modelC\libld_static\logs mkdir results_modelC\libld_static\logs
for %%s in (2 8 9 10 11 12) do (
  python -u run_model_c.py --stage wide --media blood --thc 20 --nchain 4194304 --nstore 4194304 --seed %%s --label _n22s%%slde --leg-diff --end-delay --bf-nr 40001 --out results_modelC/libld_static --zmax 3000 --ref results_mcG12_cases --suffix _static_zg6000_cap15 > results_modelC\libld_static\logs\wide_s%%s.log 2>&1
  call echo leg-diffusion static library seed %%s done, exit code %%errorlevel%%, %%date%% %%time%%
)
pause
