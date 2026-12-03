#!/usr/bin/env bash
# Independent merge (verifier): rename <stem>_{lin,shg}<c>_<idx>-X.out -> optic_expedge_<idx>-X.out; inputs/logs kept
set -euo pipefail
W=/data/runs/kdpb_verify_20261124; R=$W/raw; M=$W/repo/results/stage3/KDP_b_ice/expedge_ar1083
mkdir -p $M; : > $W/out/merge_map.tsv
n=0
for f in $(cd $R && ls optic_expedge_lin*_*-linopt.out optic_expedge_shg*_*-Chi*.out); do
  m=$(echo "$f" | sed -E 's/^optic_expedge_(lin|shg)[0-9]+_/optic_expedge_/')
  [ -e "$M/$m" ] && { echo "STOP duplicate $m"; exit 1; }
  cp -p "$R/$f" "$M/$m"
  a=$(md5sum < "$R/$f" | cut -c1-32); b=$(md5sum < "$M/$m" | cut -c1-32)
  [ "$a" = "$b" ] || { echo "STOP md5 $f"; exit 1; }
  printf '%s\t%s\t%s\n' "$b" "$m" "$f" >> $W/out/merge_map.tsv; n=$((n+1))
done
for f in $(cd $R && ls optic_expedge_*.in optic_expedge_*.log); do cp -p "$R/$f" "$M/$f"; printf '%s\t%s\t%s\n' "$(md5sum < "$M/$f" | cut -c1-32)" "$f" "$f" >> $W/out/merge_map.tsv; n=$((n+1)); done
cp -p $W/repo/validation/kdpb_expedge_s5/inputs/e712/scissor_expedge.json $M/
echo "merged lines $n"; ls $M | wc -l
