@echo off
rem Model C with gates beyond the far wall (30 Nov 2026): medium (channel + matched backdrop) to the channel bottom, gates
rem 1 mm deeper (--zgate), so the long paths that turn in the channel are used. Forward runs (n1 on the CPU, 2^26 chains
rem on the GPU, library 2^22 chains), then the inversions (theta_c 20 deg, 3 outer iterations, start from the plain-EHF
rem fit to the channel bottom). One GPU job at a time; start after run_invert_cases.bat has finished or been stopped.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set MKL_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
rem 1. baseline blood: channel 2 mm, gates to 3 mm
python -u run_model_c.py --media blood --thc 20 --nchain 67108864 --seed 2 --label _n26 --jobs 1 --out results_modelC/deep_blood --zmax 2000 --zgate 3000 > results_modelC\deep_blood\logs\run.log 2>&1
python -u run_invert_c.py --spec results_modelC/deep_spec_blood.json --thc 20 --label _n26 --outer 3 --wide-chains 33554432 > results_modelC\fits\run_invert_deep_blood.log 2>&1
rem 2. skewed profile (gates to 3 mm) and 1 mm tube at 10 mm/s (medium 1 mm, gates to 2 mm)
python -u run_model_c.py --media blood --thc 20 --nchain 67108864 --seed 2 --label _n26 --jobs 1 --out results_modelC/deep_skew --zmax 2000 --zgate 3000 --skew 0.8 --ref results_mcG12_cases --suffix _skew0.8_zg6000_cap15 > results_modelC\deep_skew\logs\run.log 2>&1
python -u run_model_c.py --media blood --thc 20 --nchain 67108864 --seed 2 --label _n26 --jobs 1 --out results_modelC/deep_D1000 --zmax 1000 --zgate 2000 --dch 1000 --vmax 10000 --ref results_mcG12_cases --suffix _D1000_v10_zg6000_cap15 > results_modelC\deep_D1000\logs\run.log 2>&1
if not exist results_modelC\fits\invc_blood_D1000_v10_zg6000_cap15_ehf_z1000.npz python -u invert_model_c.py --data results_mcG12_cases/mcC_GX_blood_D1000_v10_zg6000_cap15.npz --medium blood --model ehf --zfit 1000 --zmod 1000 --continuation --out results_modelC/fits > results_modelC\fits\run_ehf_D1000.log 2>&1
python -u run_invert_c.py --spec results_modelC/deep_spec_cases.json --thc 20 --label _n26 --outer 3 --wide-chains 33554432 > results_modelC\fits\run_invert_deep_cases.log 2>&1
pause
