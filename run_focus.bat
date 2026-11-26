@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
rem True-focus split-step runs: 2 mm tube, parabolic flow, focus at 1 mm, PS-like medium g = 0.98
python splitstep_gpu.py --mus 1 5 10 --pair corr indep --nk 1 --N 16384 --nreal 1000 --batch 32 --focus true --out results_focus
rem Whole blood (mus 35/mm, g 0.96): finer grid, limited to 0.6 mm depth
python splitstep_gpu.py --mus 35 --g 0.96 --pair corr indep --nk 1 --N 32768 --dz 5 --zmax 600 --nreal 500 --batch 16 --focus true --out results_focus
python splitstep_gpu.py --mus 35 --g 0.96 --pair corr indep --nk 1 --N 32768 --dz 5 --zmax 600 --nreal 500 --batch 16 --focus true --prop wide --out results_focus
pause
