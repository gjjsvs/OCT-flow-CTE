@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
rem Stage A Monte Carlo check: 2D and 3D, mus 1, 5, 10 and blood. Output in results_mc\
rem If the GPU runs out of memory, add  --batch 65536  or  --stride 4
python mc_stageA.py --nphot 1000000 --stride 2
pause
