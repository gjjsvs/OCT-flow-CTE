@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
python ehf_model.py . --focus sim
python ehf_model.py . --focus true
pause
