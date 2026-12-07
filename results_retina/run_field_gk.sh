#!/bin/sh
# Kernel-shape runs (7 Dec 2026): Gegenbauer kernel alpha 1.7 (Friebel et al. 2006) and 0.49 (Hammer et al. 2001),
# same mus = 80/mm and mean cosine g = 0.98 as the Gaussian-Born runs, cut at 30 deg (retina_kernel.py); GPU, one job at a time.
# Run from the project folder: sh results_retina/run_field_gk.sh  (PY = the env.bat python launcher)
PY=${PY:-python}
H="0 10 25 50 75 150 250"
D="0 0.5 1 2 3 4 6 8 12 16 24 32 48 64"
C="--gpu --N 1024 --dx 0.25 --nreal 400 --h $H --d $D --screen gauss --kernel gk --mus 80 --g 0.98 --thc 30"
for al in 170 049; do
  A=$(echo $al | sed 's/^\(.\)/\1./')
  $PY retina_field.py $C --alpha $A --a 3 --xv 0 4 8 12 --out results_retina/field_cap_gk$al > results_retina/logs/field_cap_gk$al.log 2>&1
  $PY retina_field.py $C --alpha $A --a 15 --xv 0 8 15 22 --out results_retina/field_art30_gk$al > results_retina/logs/field_art30_gk$al.log 2>&1
done
echo all done
