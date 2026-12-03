#!/bin/bash
# One ABINIT segment of a restartable step of the PLAN.md 6.5 LF chi(2) pilot, Q3 salt part (IPA GS and IBZ NSCF;
# DESIGN_Q3_SA_NO3.md section 3). Run by the job command AFTER `abinit_restart.py STEP --apply` has chosen the input
# (production restart contract, systems/SA_NO3/abinit_restart.py b966ded6). It is step1.sh (39d9ac6b) without the
# input copy (the restart helper decides by input mtime, so the input is never touched here) and with the log name as a
# parameter:
# usage: [MEMLIMIT_KB=N] bash q3_seg.sh INPUT LOG      (in the step directory; $MPIRUN from the runner)
# Writes LOG (stdout+stderr of abinit) and LOG.time (GNU time -v + "summed_rss_peak_kB=" of 15-s samples).
# MEMLIMIT_KB: every 15 s the summed VmRSS of this step's abinit ranks (command line "abinit INPUT" or
# ".../abinit INPUT"; never this script, time or mpiexec, never another job's process) is read from /proc; above the
# limit they get SIGTERM, LOG.memkill records it, and the script exits 4 (the job then fails; no restart of a
# memory-killed segment is attempted by the job command).
# Exit code = abinit's, or 4 after a memory stop.
set -uo pipefail
inp=${1:?usage: q3_seg.sh INPUT LOG}; log=${2:?usage: q3_seg.sh INPUT LOG}
rm -f "$log.memkill"
echo "$(date -u +%FT%TZ) start abinit $inp in $(pwd) (NP=${NP:-?}) MEMLIMIT_KB=${MEMLIMIT_KB:-none} log $log"
/usr/bin/time -v -o "$log.time" $MPIRUN abinit "$inp" > "$log" 2>&1 &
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
    echo "$(date -u +%FT%TZ) summed RSS ${tot} kB > MEMLIMIT_KB ${MEMLIMIT_KB}: SIGTERM" | tee "$log.memkill"
    pkill -TERM -f "$pat" || true
  fi
done
rc=0
wait "$pid" || rc=$?
echo "summed_rss_peak_kB=$peak (15-s samples)" >> "$log.time"
[ -f "$log.memkill" ] && rc=4
echo "$(date -u +%FT%TZ) end abinit $inp rc=$rc wall=$(grep -m1 'Elapsed (wall' "$log.time" | awk '{print $NF}') maxrss_kB=$(grep -m1 'Maximum resident' "$log.time" | awk '{print $NF}') summed_peak_kB=$peak"
exit $rc
