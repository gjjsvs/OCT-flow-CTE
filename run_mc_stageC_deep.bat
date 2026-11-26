@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
rem Blood over the full 2 mm channel: stage C Monte Carlo (exact kinematics, all phase functions), planes every 20 um.
rem If the GPU runs out of memory, add --batch 65536
python mc_stageC.py --media blood --nphot 1000000 --stride 4 --zmax 2000 --zstop 2000 --gk-alpha 0.49 --out results_mcC_deep
rem Global inversion of the deep blood data. The trailing :0.49 makes the EHF kernel use the same Gegenbauer alpha as the MC.
rem Blood needs planes every 20-40 um (stride 1-2); stride 5 (100 um) biases the fit.
python invert_global.py --stride 1 --maxit 15 --zfit 600 --out results_blooddeep_s1 --cases blood:XM:real:results_mcC_deep:0.49
python invert_global.py --stride 2 --maxit 15 --zfit 1000 --out results_blooddeep_s1 --cases blood:XM:real:results_mcC_deep:0.49
python invert_global.py --stride 2 --maxit 15 --out results_blooddeep_s1 --cases blood:XM:real:results_mcC_deep:0.49
python fwd_blooddeep.py
python plot_blooddeep.py
pause
