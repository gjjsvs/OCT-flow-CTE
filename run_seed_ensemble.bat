@echo off
rem Seed ensemble of model C (2 Dec 2026, agreed with Gijs). All earlier fits share the seed-2 chains (library and
rem control-variate runs are nested), and all exact-model tests show the same dip at 1.1-1.4 mm. Independent seeds
rem 4-7 (seed 3 made the synthetic data, so it is excluded) give the spread of the retrieved profile from chain noise.
rem Per seed: (1) model C forward at the true profile, blood, theta_c 20, 2^26 chains, gates to 3 mm, with its own
rem 2^22-chain library (as run_deep_gates.bat for seed 2; n = 1 part reused), about 0.45 h; (2) the exact-model test
rem with the smoothed synthetic data and smoothed model (as run_smooth_wide.bat, label _n26w200 for seed 2), library and
rem with the smoothed synthetic data and smoothed model (as run_smooth_wide.bat, label _n26w200 for seed 2), library and
rem control-variate runs from that seed, about 2.3 h. Then (3), after all four synthetic fits (Gijs, 2 Dec 2026): the MC
rem data fitted with each seed's model, same settings as the seed-2 fit invc_blood_zg6000_cap15_C_th20_z3000_n26w200
rem (specs ens_mc_w200_s*.json), about 2.3 h each. Seed 2 is the pair ..._z3000_n26w200. Total about 20 h.
rem One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
for %%s in (4 5 6 7) do (
  if not exist results_modelC\deep_blood\modelC_blood_th20_n26s%%s.npz python -u run_model_c.py --media blood --thc 20 --nchain 67108864 --seed %%s --label _n26s%%s --jobs 1 --reuse-n1 --out results_modelC/deep_blood --zmax 2000 --zgate 3000 > results_modelC\deep_blood\logs\run_n26s%%s.log 2>&1
  python -u run_invert_c.py --spec results_modelC/ens_synth_w200_s%%s.json --thc 20 --label _n26w200s%%s --outer 3 --wide-chains 33554432 --smooth-wide 200 --smooth-from 1000 > results_modelC\fits\run_invert_synth_w200_s%%s.log 2>&1
  call echo seed %%s synthetic done %%date%% %%time%%
)
for %%s in (4 5 6 7) do (
  python -u run_invert_c.py --spec results_modelC/ens_mc_w200_s%%s.json --thc 20 --label _n26w200s%%s --outer 3 --wide-chains 33554432 --smooth-wide 200 --smooth-from 1000 > results_modelC\fits\run_invert_mc_w200_s%%s.log 2>&1
  call echo seed %%s MC done %%date%% %%time%%
)
pause
