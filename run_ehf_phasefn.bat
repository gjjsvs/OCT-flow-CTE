@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
python ehf_phasefn.py ps5 ps10 blood
pause
