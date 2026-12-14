#!/bin/sh
# Static scattering tissue around the vessel (14 Dec 2026): blood as in run_field_gk.sh (840 nm, GK alpha 1.7, mus 80/mm,
# g 0.98, cut 30 deg); tissue Henyey-Greenstein g 0.9, mus 10/mm (placeholder), cut 30 deg, screens at most 12.5 um apart.
#   below: tissue between the vessel and each plane (vessel on top of the tissue, as a pial vessel on cortex)
#   sand:  the same plus a 100 um layer above the vessel (vascular layer inside the tissue, as in the retina)
# GPU, one job at a time, about 20 min per run. Run from the project folder: sh results_retina/run_field_tissue.sh
PY=${PY:-python}
H="0 10 25 50 75 150 250"
D="0 0.5 1 2 3 4 6 8 12 16 24 32 48 64"
C="--gpu --N 1024 --dx 0.25 --nreal 400 --h $H --d $D --screen gauss --kernel gk --mus 80 --g 0.98 --thc 30 --alpha 1.7"
T="--tis-g 0.9 --tis-alpha 0.5 --tis-thc 30 --tis-dz 12.5 --tis-mus-b 10"
for v in "cap 3 0 8 16" "art30 15 0 15 30"; do
  set -- $v
  $PY retina_field.py $C $T --a $2 --xv $3 $4 $5 --out results_retina/field_$1_gk170_below > results_retina/logs/field_$1_gk170_below.log 2>&1
  $PY retina_field.py $C $T --tis-mus-a 10 --tis-ta 100 --a $2 --xv $3 $4 $5 --out results_retina/field_$1_gk170_sand > results_retina/logs/field_$1_gk170_sand.log 2>&1
done
echo all done
