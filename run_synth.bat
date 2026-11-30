@echo off
rem Exact-model test (1 Dec 2026): invert synthetic data made from model C itself (theta_c 20, chain seed 3, at the
rem true profile, with the MC noise level added), with the seed-2 library and control-variate runs as for the MC data.
rem What remains of the far-wall error is then due to the Monte Carlo noise of the model and to the information in
rem the gates, not to model physics. Gates to 3 mm (library deep_blood) and to 6 mm (library deep6_blood), both
rem started from the plain-EHF fit to 2 mm of the synthetic data. Needs run_deep6_fwd.bat first. One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
python -u make_synth.py --mc results_mcG12/mcC_GX_blood_zg6000_cap15.npz --model results_modelC/deep6_blood/modelC_blood_th20_n26s3.npz --out results_modelC/synth/mcC_GX_blood_synthC20s3_zg6000_cap15.npz --seed 1 > results_modelC\fits\run_make_synth.log 2>&1
if not exist results_modelC\fits\invc_blood_synthC20s3_zg6000_cap15_ehf_z2000.npz python -u invert_model_c.py --data results_modelC/synth/mcC_GX_blood_synthC20s3_zg6000_cap15.npz --medium blood --model ehf --zfit 2000 --continuation --out results_modelC/fits > results_modelC\fits\run_ehf_synth.log 2>&1
python -u run_invert_c.py --spec results_modelC/synth_spec.json --thc 20 --label _n26 --outer 3 --wide-chains 33554432 > results_modelC\fits\run_invert_synth.log 2>&1
pause
