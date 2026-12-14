#!/bin/sh
# Convergence checks of the static-tissue runs (capillary, tissue above and below, beam centred): screen spacing
# 12.5 -> 6.25 um, window 256 -> 512 um (N 2048), shift bins of model R 1 -> 0.5 um. GPU, one job at a time.
PY=${PY:-python}
H="0 10 25 50 75 150 250"
D="0 0.5 1 2 3 4 6 8 12 16 24 32 48 64"
C="--gpu --dx 0.25 --nreal 400 --h $H --d $D --screen gauss --kernel gk --mus 80 --g 0.98 --thc 30 --alpha 1.7 --a 3 --xv 0"
T="--tis-g 0.9 --tis-alpha 0.5 --tis-thc 30 --tis-mus-b 10 --tis-mus-a 10 --tis-ta 100"
R=results_retina
$PY retina_field.py $C $T --N 1024 --tis-dz 6.25 --out $R/field_cap_gk170_sand_dz6 > $R/logs/field_cap_gk170_sand_dz6.log 2>&1
$PY retina_field.py $C $T --N 2048 --tis-dz 12.5 --out $R/field_cap_gk170_sand_N2048 > $R/logs/field_cap_gk170_sand_N2048.log 2>&1
$PY retina_model_r.py --gpu --dmin 32 --like $R/field_cap_gk170_sand_dz6 --out $R/modelr_cap_gk170_sand_dz6 > $R/logs/modelr_cap_gk170_sand_dz6.log 2>&1
$PY retina_model_r.py --gpu --dmin 32 --like $R/field_cap_gk170_sand --xv 0 --ds 0.5 --out $R/modelr_cap_gk170_sand_ds05 > $R/logs/modelr_cap_gk170_sand_ds05.log 2>&1
$PY retina_model_r.py --gpu --dmin 32 --like $R/field_cap_gk170_sand_N2048 --out $R/modelr_cap_gk170_sand_N2048 > $R/logs/modelr_cap_gk170_sand_N2048.log 2>&1
echo all done
# Monte Carlo noise of the field runs and the window: other seeds at N 1024 and N 2048 (same case, beam centred)
for s in 2 3; do
  $PY retina_field.py $C $T --N 1024 --tis-dz 12.5 --seed $s --out $R/field_cap_gk170_sand_s$s > $R/logs/field_cap_gk170_sand_s$s.log 2>&1
done
$PY retina_field.py $C $T --N 2048 --tis-dz 12.5 --seed 2 --out $R/field_cap_gk170_sand_N2048_s2 > $R/logs/field_cap_gk170_sand_N2048_s2.log 2>&1
echo seeds done
