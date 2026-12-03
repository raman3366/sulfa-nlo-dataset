#!/bin/bash
# One abinit/optic step of the LF chi(2) pilot step-1 IPA side on piserver (run by sulfa-queue; $MPIRUN comes from the
# runner). validation/lf_chi2_pilot/step1.sh (md5 39d9ac6b) with the memory guard changed for piserver, which has swap
# (15.6 GiB RAM + 15 GiB swap; s5, for which step1.sh was written, has none):
#   1. the guarded quantity is the summed VmRSS + VmSwap of the ranks (step1.sh: VmRSS only, which stays below the RAM
#      size while a run swaps, so the guard would never fire on piserver);
#   2. a second guard: if the machine's MemAvailable + SwapFree falls below MINFREE_KB (default 1500000 kB), the ranks
#      get SIGTERM too (keeps the kernel OOM killer away from the runner, sshd and the queue);
#   3. a 60-s sample log INPUT.mem (UTC time, summed RSS kB, summed swap kB, MemAvailable kB, SwapFree kB, pswpin,
#      pswpout) and three peak lines in INPUT.time (summed_rss_peak_kB keeps step1.sh's meaning, for
#      mem_extrapolate.py; summed_swap_peak_kB; summed_rss_swap_peak_kB);
#   4. abinit and optic only (no mrgddb/anaddb case).
# Unchanged from step1.sh: arguments, the inputs folder parameter, copying the input into RUNDIR, removal of a stale
# INPUT.memkill, the process pattern ("PROGRAM INPUT" at the start of the command line, never this script, time or
# mpiexec), 15-s sampling, SIGTERM + INPUT.memkill + exit 4, and the "> MEMLIMIT_KB N: SIGTERM" text that
# analyse_step1.py (G7) counts in the queue logs.
# usage: [MEMLIMIT_KB=N] [MINFREE_KB=N] bash ipa_swapguard.sh PROGRAM INPUT RUNDIR [INPUTS_DIR]
set -euo pipefail
prog=$1; inp=$2; dir=$3
base=/data/runs/validation/lf_chi2_pilot
indir=${4:-inputs_step1}
case "$indir" in /*) ;; *) indir=$base/$indir ;; esac
case "$prog" in abinit|optic) ;; *) echo "ipa_swapguard.sh: abinit or optic only, not $prog"; exit 2 ;; esac
minfree=${MINFREE_KB:-1500000}
mkdir -p "$dir"; cd "$dir"
cp -f "$indir/$inp" .
rm -f "$inp.memkill"
echo "$(date -u +%FT%TZ) start $prog $inp in $dir (inputs $indir, NP=${NP:-?}) MEMLIMIT_KB=${MEMLIMIT_KB:-none} (RSS+swap) MINFREE_KB=$minfree"
printf '# utc rss_kB swap_kB MemAvailable_kB SwapFree_kB pswpin pswpout\n' > "$inp.mem"
rc=0
/usr/bin/time -v -o "$inp.time" $MPIRUN "$prog" "$inp" > "$inp.log" 2> "$inp.err" &
pid=$!
pat="(^|/)$prog ${inp//./\\.}( |\$)"
prss=0; pswp=0; ptot=0; n=0
while kill -0 "$pid" 2>/dev/null; do
  sleep 15
  rss=0; swp=0
  for p in $(pgrep -f "$pat" || true); do
    read -r r s < <(awk '/^VmRSS:/{r=$2} /^VmSwap:/{s=$2} END{print r+0, s+0}' "/proc/$p/status" 2>/dev/null || echo "0 0")
    rss=$((rss + ${r:-0})); swp=$((swp + ${s:-0}))
  done
  tot=$((rss + swp))
  [ "$rss" -gt "$prss" ] && prss=$rss
  [ "$swp" -gt "$pswp" ] && pswp=$swp
  [ "$tot" -gt "$ptot" ] && ptot=$tot
  read -r mavail sfree < <(awk '/^MemAvailable:/{a=$2} /^SwapFree:/{s=$2} END{print a+0, s+0}' /proc/meminfo)
  n=$((n + 1))
  if [ $((n % 4)) -eq 1 ]; then
    read -r pin pout < <(awk '/^pswpin /{i=$2} /^pswpout /{o=$2} END{print i+0, o+0}' /proc/vmstat)
    echo "$(date -u +%FT%TZ) $rss $swp $mavail $sfree $pin $pout" >> "$inp.mem"
  fi
  if [ -n "${MEMLIMIT_KB:-}" ] && [ "$tot" -gt "$MEMLIMIT_KB" ]; then
    echo "$(date -u +%FT%TZ) summed RSS+swap ${tot} kB (RSS $rss, swap $swp) > MEMLIMIT_KB ${MEMLIMIT_KB}: SIGTERM" | tee "$inp.memkill"
    pkill -TERM -f "$pat" || true
  elif [ "$tot" -gt 0 ] && [ $((mavail + sfree)) -lt "$minfree" ]; then
    echo "$(date -u +%FT%TZ) MemAvailable+SwapFree $((mavail + sfree)) kB < MINFREE_KB $minfree (ranks RSS $rss, swap $swp): SIGTERM" | tee "$inp.memkill"
    pkill -TERM -f "$pat" || true
  fi
done
wait "$pid" || rc=$?
{ echo "summed_rss_peak_kB=$prss (15-s samples)"; echo "summed_swap_peak_kB=$pswp (15-s samples)"
  echo "summed_rss_swap_peak_kB=$ptot (15-s samples)"; } >> "$inp.time"
[ -f "$inp.memkill" ] && rc=4
echo "$(date -u +%FT%TZ) end $prog $inp rc=$rc wall=$(grep -m1 'Elapsed (wall' "$inp.time" | awk '{print $NF}') maxrss_kB=$(grep -m1 'Maximum resident' "$inp.time" | awk '{print $NF}') summed_rss_swap_peak_kB=$ptot"
exit $rc
