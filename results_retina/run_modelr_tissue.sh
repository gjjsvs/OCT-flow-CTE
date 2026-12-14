#!/bin/sh
# Model R for the static-tissue runs (run_field_tissue.sh) and, as reference, without tissue at the same beam offsets.
# GPU (--gpu), one job at a time; a few minutes each. Run from the project folder after run_field_tissue.sh.
PY=${PY:-python}
for v in "cap 0 8 16" "art30 0 15 30"; do
  set -- $v
  $PY retina_model_r.py --gpu --dmin 32 --like results_retina/field_$1_gk170 --xv $2 $3 $4 --out results_retina/modelr_$1_gk170_notis > results_retina/logs/modelr_$1_gk170_notis.log 2>&1
  for t in below sand; do
    $PY retina_model_r.py --gpu --dmin 32 --like results_retina/field_$1_gk170_$t --out results_retina/modelr_$1_gk170_$t > results_retina/logs/modelr_$1_gk170_$t.log 2>&1
  done
done
echo all done
