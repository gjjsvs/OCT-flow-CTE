#!/bin/sh
# Model R reference runs, first set (7 Dec 2026): thin vessel over a static plane, GPU, one job at a time.
# Run from the project folder: sh results_retina/run_field_v1.sh  (PY = the env.bat python launcher)
PY=${PY:-python}
H="0 10 25 50 75 150 250"
C="--gpu --N 512 --dx 0.5 --nreal 400 --h $H"
$PY retina_field.py $C --screen gauss --a 3 --mus 80 --g 0.98 --xv 0 4 8 12 --out results_retina/field_cap_gauss > results_retina/logs/field_cap_gauss.log 2>&1
$PY retina_field.py $C --screen rbc --a 3 --phi0 1.0 --s 3.5 --m 8 --lam 0.0833333 --xv 0 4 8 12 --out results_retina/field_cap_rbc > results_retina/logs/field_cap_rbc.log 2>&1
$PY retina_field.py $C --screen gauss --kernel cell --a 3 --mus 80.6 --phi0 1.0 --s 3.5 --m 8 --xv 0 4 8 12 --out results_retina/field_cap_cellkernel > results_retina/logs/field_cap_cellkernel.log 2>&1
$PY retina_field.py $C --screen gauss --a 15 --mus 80 --g 0.98 --xv 0 8 15 22 --out results_retina/field_art30_gauss > results_retina/logs/field_art30_gauss.log 2>&1
$PY retina_field.py $C --screen gauss --a 40 --mus 80 --g 0.98 --xv 0 20 40 55 --out results_retina/field_ves80_gauss > results_retina/logs/field_ves80_gauss.log 2>&1
echo all done
