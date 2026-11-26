@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
rem 12-mm gated MC (gates to 6 mm, transparent index-matched backdrop), blood + PS 5 + PS 10, track-length estimator
rem with a 15 deg junction cap; then plain-EHF fits on Z_g ^<= 2 mm and EHF + backscatter lobe fits for PS.
rem Expect several hours: roughly 1-2 h of GPU time per medium, then about an hour of fits. Progress in results_mcG12\logs.
python run_mcG12.py --jobs 6
pause
