@echo off
rem Gated MC with 12 mm paths (gates to 6 mm), blood, 10^7 walk pairs, junction cap 15 deg, batch 16384, as the cases in
rem results_mcG12_cases (asked by Gijs, 3 Dec 2026). Profiles outside the parametric family (kernel_closure.xprofile):
rem skewexp (strongly skewed, steep gradient at the probe-side wall) and blunt3 (1 - |u|^3), each with the matched bottom
rem (index-matched, non-scattering) and the static bottom (blood at rest); then the Poiseuille profile with a static
rem bottom of half the scattering coefficient (17.5/mm; same phase function and refractive index; run_mc_gated.py
rem --mus-bottom, checked in test_mc_gated_layers.py). --seed 2: walks independent of all earlier (seed 1) runs.
rem About 1.1-1.6 h each, 6-8 h in all. One GPU job at a time.
call D:\users\Gijs\Flow\env.bat || (pause & exit /b 1)
cd /d "%~dp0"
set O=results_mcG12_cases
for %%p in (skewexp blunt3) do (
  for %%b in (matched static) do (
    if not exist %O%\mcC_GX_blood_%%p_zg6000_cap15.npz if "%%b"=="matched" python -u run_mc_gated.py --media blood --profile %%p --bottom %%b --seed 2 --zgmax 6000 --cap-deg 15 --nphot 10000000 --batch 16384 --out %O% > %O%\mc_%%p_%%b.log 2>&1
    if not exist %O%\mcC_GX_blood_static_%%p_zg6000_cap15.npz if "%%b"=="static" python -u run_mc_gated.py --media blood --profile %%p --bottom %%b --seed 2 --zgmax 6000 --cap-deg 15 --nphot 10000000 --batch 16384 --out %O% > %O%\mc_%%p_%%b.log 2>&1
    call echo %%p %%b done %%date%% %%time%%
  )
)
if not exist %O%\mcC_GX_blood_static_musb17.5_zg6000_cap15.npz python -u run_mc_gated.py --media blood --bottom static --mus-bottom 17.5 --seed 2 --zgmax 6000 --cap-deg 15 --nphot 10000000 --batch 16384 --out %O% > %O%\mc_static_musb17.5.log 2>&1
echo static bottom with half mus done %date% %time%
pause
