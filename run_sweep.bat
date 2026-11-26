@echo off
rem Split-step OCT decorrelation sweep (estimated total ~3 h on RTX A4500)
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
rem 1. Scattering-regime sweep, monochromatic, ideal gate (~50 min)
python splitstep_gpu.py --mus 1 2.5 5 10 --pair corr indep --nk 1 --nreal 2000 --batch 64 --out results
rem 2. Axial blur, spectral synthesis (~2 h)
python splitstep_gpu.py --mus 2.5 5 10 --pair corr indep --nk 96 --nreal 300 --batch 4 --out results
rem 3. Analysis
python analyse.py results
echo Finished.
pause
