#!/bin/bash
# One step of the PLAN.md 6.5 LF chi(2) pilot, step 1 (run by sulfa-queue; $MPIRUN comes from the runner).
# step.sh of step 0 (md5 7e74e8f7) with three changes only:
#   1. the inputs folder is a parameter (4th argument; default inputs_step1; relative to the pilot base);
#   2. an `optic` case (ABINIT 10.0.3 optic of env abinit), sampled and guarded exactly like abinit;
#   3. a stale INPUT.memkill from an earlier attempt in RUNDIR is removed first (else a `sulfa-queue retry` after a
#      guard stop would exit 4 again at once).
# usage: [MEMLIMIT_KB=N] bash /data/runs/validation/lf_chi2_pilot/step1.sh PROGRAM INPUT RUNDIR [INPUTS_DIR]
#   PROGRAM abinit|optic|mrgddb|anaddb; INPUT is copied from INPUTS_DIR into RUNDIR (relative to the job workdir).
# Writes RUNDIR/INPUT.log (stdout), INPUT.err and INPUT.time (GNU time -v: wall time, max RSS of the largest process).
# MEMLIMIT_KB (abinit and optic): every 15 s the summed VmRSS of the ranks (command line starting with
# "PROGRAM INPUT" or ".../PROGRAM INPUT"; never step1.sh, time or mpiexec, never another job's process) is read from
# /proc; above the limit they get SIGTERM, INPUT.memkill records it, and the step exits 4.
# This protects the machine (s5: 16 GB, no swap) from the kernel OOM killer.
set -euo pipefail
prog=$1; inp=$2; dir=$3
base=/data/runs/validation/lf_chi2_pilot
indir=${4:-inputs_step1}
case "$indir" in /*) ;; *) indir=$base/$indir ;; esac
mkdir -p "$dir"; cd "$dir"
cp -f "$indir/$inp" .
rm -f "$inp.memkill"
echo "$(date -u +%FT%TZ) start $prog $inp in $dir (inputs $indir, NP=${NP:-?}) MEMLIMIT_KB=${MEMLIMIT_KB:-none}"
rc=0
case "$prog" in
  abinit|optic)
    /usr/bin/time -v -o "$inp.time" $MPIRUN "$prog" "$inp" > "$inp.log" 2> "$inp.err" &
    pid=$!
    pat="(^|/)$prog ${inp//./\\.}( |\$)"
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
