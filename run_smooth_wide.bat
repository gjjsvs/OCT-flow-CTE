@echo off
rem Option 2 (1 Dec 2026): the wide part of model C smoothed over neighbouring gates, to cut its chain noise.
rem The exact-model test (run_synth.bat) failed at the far wall (-30 % at 1-1.5 mm, gates to 3 mm) because the chain
rem noise of the model is 2-14 times the data noise variance beyond 1 mm. Smoothing the normalised wide part with a
rem local straight-line fit over a window of 200 um x Z / 1 mm (5 / 9 / 13 gates at 1 / 2 / 3 mm) cuts it 4-10 times
rem at a bias below 0.02 of the data noise variance (results_modelC/fits/SUMMARY_smooth.md).
rem (1) synthetic data from the seed-3 model with the same smoothing, (2) exact-model test with gates to 3 mm,
rem (3) MC data with gates to 3 mm (compare invc_blood_zg6000_cap15_C_th20_z3000_n26, unsmoothed), (4) MC data with
rem gates to 6 mm. One GPU job at a time; about 2 + 2 + 3 h.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
if not exist results_modelC\synth\mcC_GX_blood_synthC20s3w200_zg6000_cap15.npz python -u make_synth.py --mc results_mcG12/mcC_GX_blood_zg6000_cap15.npz --model results_modelC/deep6_blood/modelC_blood_th20_n26s3.npz --out results_modelC/synth/mcC_GX_blood_synthC20s3w200_zg6000_cap15.npz --seed 1 --smooth-wide 200 --smooth-from 1000 > results_modelC\fits\run_make_synth_w200.log 2>&1
python -u run_invert_c.py --spec results_modelC/synth_spec_w200.json --thc 20 --label _n26w200 --outer 3 --wide-chains 33554432 --smooth-wide 200 --smooth-from 1000 > results_modelC\fits\run_invert_synth_w200.log 2>&1
python -u run_invert_c.py --spec results_modelC/deep_spec_blood.json --thc 20 --label _n26w200 --outer 3 --wide-chains 33554432 --smooth-wide 200 --smooth-from 1000 > results_modelC\fits\run_invert_deep_blood_w200.log 2>&1
python -u run_invert_c.py --spec results_modelC/deep6_spec_blood.json --thc 20 --label _n26w200 --outer 3 --wide-chains 33554432 --smooth-wide 200 --smooth-from 1000 > results_modelC\fits\run_invert_deep6_blood_w200.log 2>&1
pause
