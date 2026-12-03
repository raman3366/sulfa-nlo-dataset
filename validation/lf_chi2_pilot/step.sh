#!/bin/bash
# One step of the PLAN.md 6.5 step-0 runs (run by sulfa-queue; $MPIRUN comes from the runner).
# Adapted from ../optic_antiresonant/normalisation/step.sh (same layout and logging).
# usage: [MEMLIMIT_KB=N] bash ../step.sh PROGRAM INPUT RUNDIR   (PROGRAM abinit|mrgddb|anaddb; INPUT from ../inputs/)
# Writes RUNDIR/INPUT.log (stdout), INPUT.err and INPUT.time (GNU time -v: wall time, max RSS of the largest process).
# MEMLIMIT_KB (abinit only): every 15 s the summed VmRSS of the abinit ranks (command line starting with
# "abinit INPUT" or ".../abinit INPUT"; never step.sh, time or mpiexec, never another job's abinit) is read from /proc; above the limit they get SIGTERM, INPUT.memkill records it, and the step exits 4.
# This protects the other job on a shared machine (msi: M8) from the kernel OOM killer.
set -euo pipefail
prog=$1; inp=$2; dir=$3
base=/data/runs/validation/lf_chi2_pilot
mkdir -p "$dir"; cd "$dir"
cp -f "$base/inputs/$inp" .
echo "$(date -u +%FT%TZ) start $prog $inp in $dir (NP=${NP:-?}) MEMLIMIT_KB=${MEMLIMIT_KB:-none}"
rc=0
case "$prog" in
  abinit)
    /usr/bin/time -v -o "$inp.time" $MPIRUN abinit "$inp" > "$inp.log" 2> "$inp.err" &
    pid=$!
    pat="(^|/)abinit ${inp//./\\.}( |\$)"
    peak=0
    while kill -0 "$pid" 2>/dev/null; do
      sleep 15
      tot=0
      for p in $(pgrep -f "$pat" || true); do
        r=$(awk '/^VmRSS:/{print $2}' "/proc/$p/status" 2>/dev/null || echo 0)
        tot=$((tot + ${r:-0}))
      done
      [ "$tot" -gt "$peak" ] && peak=$tot
      if [ -n "${MEMLIMIT_KB:-}" ] && [ "$tot" -gt "$MEMLIMIT_KB" ]; then
        echo "$(date -u +%FT%TZ) summed RSS ${tot} kB > MEMLIMIT_KB ${MEMLIMIT_KB}: SIGTERM" | tee "$inp.memkill"
        pkill -TERM -f "$pat" || true
      fi
    done
    wait "$pid" || rc=$?
    echo "summed_rss_peak_kB=$peak (15-s samples)" >> "$inp.time"
    [ -f "$inp.memkill" ] && rc=4
    ;;
  anaddb)       /usr/bin/time -v -o "$inp.time" anaddb "$inp" > "$inp.log" 2> "$inp.err" || rc=$? ;;
  mrgddb)       /usr/bin/time -v -o "$inp.time" mrgddb < "$inp" > "$inp.log" 2> "$inp.err" || rc=$? ;;
  *) echo "unknown program $prog"; exit 2 ;;
esac
echo "$(date -u +%FT%TZ) end $prog $inp rc=$rc wall=$(grep -m1 'Elapsed (wall' "$inp.time" | awk '{print $NF}') maxrss_kB=$(grep -m1 'Maximum resident' "$inp.time" | awk '{print $NF}')"
exit $rc
