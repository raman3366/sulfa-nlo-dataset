#!/bin/bash
# All D2 comparisons (msi, conda env py). usage: bash run_cmp.sh   (from msi:/data/runs/validation/optic_wfk_route)
set -euo pipefail
source /data/miniforge3/etc/profile.d/conda.sh; conda activate py
B=$(pwd); P="python -I $B/cmp_routes.py"
q() { "$@" > /dev/null; }
cd $B/T0; mkdir -p cmp; R=toptic_1o_DS4_EVK.nc,toptic_1o_DS5_EVK.nc,toptic_1o_DS6_EVK.nc
q $P evk $R "A2/t0_a2o_{i}_EVK.nc" --nbs 18 --json cmp/evk_A2_vs_R.json
q $P evk $R "A1/t0_a1o_{i}_EVK.nc" --nbs 18 --match --json cmp/evk_A1_vs_R.json
for t in A1 A2; do for s in "" _nbs18; do q $P optic optic_R$s/optic_R$s.in optic_$t$s/optic_$t$s.in --json cmp/optic_${t}${s}_vs_R${s}.json; done; done
q $P optic optic_R_lin/optic_R_lin.in optic_A3_lin/optic_A3_lin.in --json cmp/optic_A3_lin_vs_R_lin.json
for d in T0b T0b_g32 T0b_g48 T0b_g64; do
  cd $B/$d; mkdir -p cmp
  q $P optic optic_R_lin/optic_R_lin.in optic_A3_lin/optic_A3_lin.in --json cmp/optic_A3_lin_vs_R_lin.json
  python -I $B/starspread.py chain/t0b_chaino_DS4_EVK.nc 14 > cmp/starspread_R.txt
done
for d in T1_KDP_a T1_KDP_a_g96; do
  cd $B/$d/run; mkdir -p ../cmp; R=ddk_xo_EVK.nc,ddk_yo_EVK.nc,ddk_zo_EVK.nc; A4=a4_ddk_xo_EVK.nc,a4_ddk_yo_EVK.nc,a4_ddk_zo_EVK.nc
  q $P evk $R "a2o_{i}_EVK.nc" --nbs 96 --json ../cmp/evk_A2_vs_R.json
  q $P evk $R "a1o_{i}_EVK.nc" --nbs 96 --match --json ../cmp/evk_A1_vs_R.json
  q $P evk $R $A4 --nbs 96 --match --json ../cmp/evk_A4_vs_R.json
  q $P evk $A4 "a1o_{i}_EVK.nc" --nbs 96 --json ../cmp/evk_A1_vs_A4.json
  for t in R_evk A1 A2 A4; do q $P optic optic_R.in optic_$t.in --json ../cmp/optic_${t}_vs_R.json; done
  q $P optic optic_R_lin.in optic_A3_lin.in --json ../cmp/optic_A3_lin_vs_R_lin.json
  q $P optic optic_A4.in optic_A1.in --json ../cmp/optic_A1_vs_A4.json
  q $P optic optic_A3_lin.in optic_A4.in --json ../cmp/optic_A4_vs_A3_lin.json
  q $P optic optic_A3_lin.in optic_A1.in --json ../cmp/optic_A1_vs_A3_lin.json
  python -I $B/starspread.py ddk_xo_EVK.nc 96 > ../cmp/starspread_R.txt
done
python -I $B/starspread.py /data/runs/expedge/KDP_a_Fdd2/ddk_xo_EVK.nc 440 > $B/T1_KDP_a/cmp/starspread_production_KDP_a.txt
echo "all comparisons written"
