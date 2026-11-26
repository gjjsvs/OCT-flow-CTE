@echo off
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
rem Coherence-gated OCT Monte Carlo (mc_gated.py): volume backscattering, 100 nm gate around 1310 nm, heterodyne mode.
rem 1) self-check in the single-scattering limit (prints CHECK lines; g deviation should be < 0.02, G(Z,0) ratio ~1)
rem 2) PS 5 and 10/mm and blood (GK alpha 0.49), index-matched non-scattering bottom; 3) blood with a static scattering bottom
rem 4) diagnostic: PS 5/mm with direction-independent backscatter (as assumed by the EHF and the plane-model MC)
rem Runtime on the 3090 not yet measured: the log prints the time per medium. If a run is too slow, lower --nphot.
python run_mc_gated.py --check --media ps5 ps10 blood --nphot 10000000 --batch 32768 --out results_mcG
python run_mc_gated.py --media blood --bottom static --nphot 10000000 --batch 32768 --out results_mcG
python run_mc_gated.py --media ps5 --pconst --nphot 2000000 --batch 32768 --out results_mcG
python plot_mc_gated.py --dir results_mcG
pause
