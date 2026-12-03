#!/bin/bash
# One step of the optic normalisation test on msi (run by sulfa-queue; $MPIRUN comes from the runner).
# usage: bash ../step.sh PROGRAM INPUT RUNDIR   (PROGRAM abinit|optic|mrgddb|anaddb; INPUT from ../inputs/)
# Writes RUNDIR/INPUT.log (stdout), INPUT.err and INPUT.time (GNU time -v: wall time, max RSS).
set -euo pipefail
prog=$1; inp=$2; dir=$3
base=/data/runs/validation/optic_normalisation
mkdir -p "$dir"; cd "$dir"
cp -f "$base/inputs/$inp" .
echo "$(date -u +%FT%TZ) start $prog $inp in $dir (NP=${NP:-?})"
rc=0
case "$prog" in
  abinit|optic) /usr/bin/time -v -o "$inp.time" $MPIRUN "$prog" "$inp" > "$inp.log" 2> "$inp.err" || rc=$? ;;
  anaddb)       /usr/bin/time -v -o "$inp.time" anaddb "$inp" > "$inp.log" 2> "$inp.err" || rc=$? ;;
  mrgddb)       /usr/bin/time -v -o "$inp.time" mrgddb < "$inp" > "$inp.log" 2> "$inp.err" || rc=$? ;;
  *) echo "unknown program $prog"; exit 2 ;;
esac
echo "$(date -u +%FT%TZ) end $prog $inp rc=$rc wall=$(grep -m1 'Elapsed (wall' "$inp.time" | awk '{print $NF}') maxrss_kB=$(grep -m1 'Maximum resident' "$inp.time" | awk '{print $NF}')"
exit $rc
