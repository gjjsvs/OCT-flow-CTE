@echo off
cd /d "%~dp0"
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
python check_env.py
pause
