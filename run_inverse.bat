@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
rem Layer peeling with the full-structure-function EHF model
python invert_peel.py . --sf full
rem Optional: same with the quadratic structure function, for comparison
rem python invert_peel.py . --sf quad --selftest 0
rem Optional: no continuity prior
rem python invert_peel.py . --sf full --sv 0 --selftest 0
pause
