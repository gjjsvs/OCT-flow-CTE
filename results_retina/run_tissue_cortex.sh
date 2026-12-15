#!/bin/sh
# Cortex-like static tissue with sourced values (15 Dec 2026): Henyey-Greenstein g 0.90, mus 7.0/mm at 840 nm, from
# Yaroslavsky et al. 2002 (Phys Med Biol 47:2059, Table 1, native human grey matter in vitro: mus 8.4/mm, g 0.90 at
# 670 nm and 5.7/mm, g 0.90 at 1064 nm; 7.0/mm is the power-law interpolation to 840 nm). Two arrangements:
# cxb = tissue below the vessel only (pial vessel on cortex), cxs = 100 um above and below (vessel inside cortex).
# Blood as in run_field_tissue.sh. Field runs, then model R at the same offsets and on the lateral grid. GPU.
PY=${PY:-python}
R=results_retina
H="0 10 25 50 75 150 250"
D="0 0.5 1 2 3 4 6 8 12 16 24 32 48 64"
C="--gpu --N 1024 --dx 0.25 --nreal 400 --h $H --d $D --screen gauss --kernel gk --mus 80 --g 0.98 --thc 30 --alpha 1.7"
T="--tis-g 0.90 --tis-alpha 0.5 --tis-thc 30 --tis-dz 12.5 --tis-mus-b 7.0"
for t in "cxb" "cxs --tis-mus-a 7.0 --tis-ta 100"; do
  set -- $t; g=$1; shift
  $PY retina_field.py $C $T "$@" --a 3 --xv 0 8 16 --out $R/field_cap_gk170_$g > $R/logs/field_cap_gk170_$g.log 2>&1
  $PY retina_field.py $C $T "$@" --a 15 --xv 0 15 30 --out $R/field_art30_gk170_$g > $R/logs/field_art30_gk170_$g.log 2>&1
done
for g in cxb cxs; do
  for v in "cap 0 2 4 6 8 10 12 14 16 18 20 22 24" "art30 0 2 4 6 8 10 12 14 16 18 20 22 24 26 28 30 32 34 36 38 40"; do
    set -- $v; n=$1; shift
    $PY retina_model_r.py --gpu --dmin 32 --like $R/field_${n}_gk170_$g --out $R/modelr_${n}_gk170_$g > $R/logs/modelr_${n}_gk170_$g.log 2>&1
    $PY retina_model_r.py --gpu --dmin 32 --like $R/field_${n}_gk170_$g --xv "$@" --out $R/modelr_${n}_gk170_${g}_lat > $R/logs/modelr_${n}_gk170_${g}_lat.log 2>&1
  done
done
echo all done
