#!/bin/bash
# One step of the D2 optics-route tests on msi (run by sulfa-queue; $MPIRUN comes from the runner).
# usage: bash step.sh PROGRAM INPUT RUNDIR   (PROGRAM abinit|optic; INPUT is taken from ./inputs/)
# Writes RUNDIR/INPUT.log (stdout), INPUT.err, and INPUT.time (GNU time -v: wall time, max RSS of the
# largest process = peak memory of one MPI rank).
set -euo pipefail
prog=$1; inp=$2; dir=$3
mkdir -p "$dir"; cd "$dir"
cp -f "../inputs/$inp" .
echo "$(date -u +%FT%TZ) start $prog $inp in $dir (NP=${NP:-?})"
rc=0
/usr/bin/time -v -o "$inp.time" $MPIRUN "$prog" "$inp" > "$inp.log" 2> "$inp.err" || rc=$?
echo "$(date -u +%FT%TZ) end $prog $inp rc=$rc wall=$(grep -m1 'Elapsed (wall' "$inp.time" | awk '{print $NF}') maxrss_kB=$(grep -m1 'Maximum resident' "$inp.time" | awk '{print $NF}')"
exit $rc
