#!/bin/sh
# Swept-source wavelength (7 Dec 2026): the kernel-shape runs at 1060 nm with the blood optics of Bosschaart et al. 2014
# at 1050 nm (mus 60.15/mm, g 0.980; doi:10.1007/s10103-013-1446-7); w0 kept at 8 um. GK alpha 1.7 and 0.49 and the
# Gaussian-Born kernel; GPU, one job at a time. Run from the project folder (PY = the env.bat python launcher).
PY=${PY:-python}
H="0 10 25 50 75 150 250"
D="0 0.5 1 2 3 4 6 8 12 16 24 32 48 64"
C="--gpu --N 1024 --dx 0.25 --nreal 400 --h $H --d $D --screen gauss --lam0 1.06 --mus 60.15 --g 0.98"
for al in 170 049; do
  A=$(echo $al | sed 's/^\(.\)/\1./')
  $PY retina_field.py $C --kernel gk --thc 30 --alpha $A --a 3 --xv 0 4 8 12 --out results_retina/field1060_cap_gk$al > results_retina/logs/field1060_cap_gk$al.log 2>&1
  $PY retina_field.py $C --kernel gk --thc 30 --alpha $A --a 15 --xv 0 8 15 22 --out results_retina/field1060_art30_gk$al > results_retina/logs/field1060_art30_gk$al.log 2>&1
done
$PY retina_field.py $C --kernel gauss --a 3 --xv 0 4 8 12 --out results_retina/field1060_cap_gauss > results_retina/logs/field1060_cap_gauss.log 2>&1
$PY retina_field.py $C --kernel gauss --a 15 --xv 0 8 15 22 --out results_retina/field1060_art30_gauss > results_retina/logs/field1060_art30_gauss.log 2>&1
echo all done
