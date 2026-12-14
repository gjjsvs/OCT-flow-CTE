#!/bin/sh
# Lateral profile of the projection with model R only (beam offsets every 2 um), no tissue / below / above and below.
# GPU, one job at a time. Run from the project folder after run_field_tissue.sh.
PY=${PY:-python}
R=results_retina
for v in "cap 0 2 4 6 8 10 12 14 16 18 20 22 24" "art30 0 2 4 6 8 10 12 14 16 18 20 22 24 26 28 30 32 34 36 38 40"; do
  set -- $v; n=$1; shift
  $PY retina_model_r.py --gpu --dmin 32 --like $R/field_${n}_gk170 --xv "$@" --out $R/modelr_${n}_gk170_notis_lat > $R/logs/modelr_${n}_gk170_notis_lat.log 2>&1
  for t in below sand; do
    $PY retina_model_r.py --gpu --dmin 32 --like $R/field_${n}_gk170_$t --xv "$@" --out $R/modelr_${n}_gk170_${t}_lat > $R/logs/modelr_${n}_gk170_${t}_lat.log 2>&1
  done
done
echo all done
