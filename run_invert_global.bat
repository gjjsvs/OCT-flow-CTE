@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
rem Global inversion of the stage C Monte Carlo g(tau) curves with the real-phase-function EHF model (about 10-30 min on CPU)
python invert_global.py --stride 5 --maxit 15
rem Optional: blood with the medium continuing below 0.6 mm
rem python invert_global.py --stride 5 --maxit 15 --cases blood:XM:real:results_mcC_zstop
python plot_invglobal.py results_invglobal
pause
