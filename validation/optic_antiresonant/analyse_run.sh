#!/usr/bin/env bash
# analyse_run.sh RUNDIR STEM KIND OUTDIR  (on piserver; KIND = nlin | nonlin2)
# Links the SHG outputs of one optic run into OUTDIR under the nlinopt names that scripts/optic_analysis.py reads
# (nonlin2: <STEM>_i_j_k-ChiSHGTotRe/Im.out -> <STEM>_i_j_k-ChiTotRe/Im.out; same columns and units) and runs
# optic_analysis.py with the KDP_c_midH system_info.json and gs.abi (frame and point-group check).
# --raw-chi (added 16 Nov 2026 with the SHG-route logic of optic_analysis.py): these 10.0.3 files are analysed as
# written (nonlin2 .FALSE. = R+AR, nlinopt = R), as when the D5 tables were made; the route logic would otherwise stop
# on do_antiresonant .FALSE. with no >= 10.4 optic log.
set -eu
run=$1; stem=$2; kind=$3; out=$4
A=/data/runs/antiresonant/analysis
mkdir -p $out
cp $run/$stem.in $out/
for f in $run/${stem}_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]-Chi*Tot{Re,Im}.out; do
  [ -e "$f" ] || continue
  b=$(basename $f)
  case $kind in
    nlin)    [[ $b == *-ChiTot* ]] && ln -sf $f $out/$b ;;
    nonlin2) [[ $b == *-ChiSHGTot* ]] && ln -sf $f $out/${b/ChiSHGTot/ChiTot} ;;
  esac
done
~/.venvs/sulfa/bin/python $A/repo/scripts/optic_analysis.py $out/$stem.in --raw-chi \
  --system-info $A/repo/systems/KDP_c_midH/system_info.json \
  --structure-abi $A/repo/systems/KDP_c_midH/03_abinit_optics/gs.abi \
  --json $out/${stem}_${kind}_analysis.json > $out/${stem}_${kind}_analysis.txt
