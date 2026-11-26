@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
rem Stage B Monte Carlo (3D): screens (A), continuous paraxial (P), exact kinematics (X). Output in results_mc\
rem Reuses stage-A 3D results from results_mc if present. If the GPU runs out of memory, add  --batch 65536
python mc_stageB.py --nphot 1000000 --stride 2
rem Optional: blood with the medium continuing below the deepest plane (light returning from below 0.6 mm)
rem python mc_stageB.py --mus 35 --nphot 1000000 --stride 2 --zstop 1500 --out results_mc_zstop
pause
