@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
python ehf_diag.py . 10
pause
