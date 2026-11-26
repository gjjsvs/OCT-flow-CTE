@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
rem Plain-EHF global inversions of the coherence-gated MC data, 7 runs in parallel (each single-process).
rem Logs in results_invgated\logs; ends with results_invgated\invgated_compare.png and SUMMARY_invgated.md.
python run_invgated.py --jobs 7
pause
