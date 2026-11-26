@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
rem Stage C Monte Carlo (3D, exact kinematics): Gauss-Born vs Henyey-Greenstein vs Mie (4 um PS) / Gegenbauer kernel (blood).
rem Output in results_mcC\   If the GPU runs out of memory, add  --batch 65536
python mc_stageC.py --nphot 1000000 --stride 2
rem Optional variants (separate output folders):
rem   blood with the medium continuing below 0.6 mm:
rem python mc_stageC.py --media blood --nphot 1000000 --stride 2 --zstop 1500 --out results_mcC_zstop
rem   Gegenbauer kernel with the Hammer et al. 2001 whole-blood shape (alpha 0.49, close to HG):
rem python mc_stageC.py --media blood --nphot 1000000 --stride 2 --gk-alpha 0.49 --out results_mcC_gk049
pause
