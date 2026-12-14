#!/bin/sh
# Retina-like static tissue (14 Dec 2026): Henyey-Greenstein g 0.97, mus 2.3/mm (Hammer et al. 1995: 23/mm at 780 nm,
# g 0.97, cut to 10 % by the authors to match fundus reflectance), 100 um above the vessel and below it to the planes.
# Blood as in run_field_tissue.sh. Field runs, then model R at the same offsets and on the lateral grid. GPU.
PY=${PY:-python}
R=results_retina
H="0 10 25 50 75 150 250"
D="0 0.5 1 2 3 4 6 8 12 16 24 32 48 64"
C="--gpu --N 1024 --dx 0.25 --nreal 400 --h $H --d $D --screen gauss --kernel gk --mus 80 --g 0.98 --thc 30 --alpha 1.7"
T="--tis-g 0.97 --tis-alpha 0.5 --tis-thc 30 --tis-dz 12.5 --tis-mus-b 2.3 --tis-mus-a 2.3 --tis-ta 100"
$PY retina_field.py $C $T --a 3 --xv 0 8 16 --out $R/field_cap_gk170_ret > $R/logs/field_cap_gk170_ret.log 2>&1
$PY retina_field.py $C $T --a 15 --xv 0 15 30 --out $R/field_art30_gk170_ret > $R/logs/field_art30_gk170_ret.log 2>&1
for v in "cap 0 2 4 6 8 10 12 14 16 18 20 22 24" "art30 0 2 4 6 8 10 12 14 16 18 20 22 24 26 28 30 32 34 36 38 40"; do
  set -- $v; n=$1; shift
  $PY retina_model_r.py --gpu --dmin 32 --like $R/field_${n}_gk170_ret --out $R/modelr_${n}_gk170_ret > $R/logs/modelr_${n}_gk170_ret.log 2>&1
  $PY retina_model_r.py --gpu --dmin 32 --like $R/field_${n}_gk170_ret --xv "$@" --out $R/modelr_${n}_gk170_ret_lat > $R/logs/modelr_${n}_gk170_ret_lat.log 2>&1
done
echo all done
