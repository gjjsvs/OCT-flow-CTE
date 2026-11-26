@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
rem GPU smoke test and speed check; on verasonics3 (A4500) the first line took 8 s, the second 10 s
python splitstep_gpu.py --mus 5 --pair corr --nk 1  --nreal 64 --batch 64 --out bench_hpz4
python splitstep_gpu.py --mus 5 --pair corr --nk 96 --nreal 4  --batch 4  --out bench_hpz4
pause
