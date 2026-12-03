#!/bin/bash
# Memory sampler for the Q2 DFPT jobs on s6 (validation/q2_SA_Cl_s6; staged as /data/runs/SA_Cl/_q2/memlog.sh).
#   bash memlog.sh OUTFILE [SECONDS]      (started in the background by the job command, killed by its EXIT trap)
# Every SECONDS (default 60) appends one line: UTC time, number of abinit processes whose working directory is the
# caller's directory, their summed and largest RSS (kB), MemAvailable, SwapTotal and SwapFree (kB, /proc/meminfo).
# Read-only: it only appends to OUTFILE. Why: no DFPT RSS was ever measured in this project; ABINIT's estimate is
# exact (dry runs reproduce it), but the 1 Nov 2026 DDK OOMs ran 1.28-1.40x above it (RUNBOOK.md section 2).
out=${1:?usage: memlog.sh OUTFILE [SECONDS]}
dt=${2:-60}
here=$(pwd -P)
echo "# utc n_abinit rss_sum_kB rss_max_kB MemAvailable_kB SwapTotal_kB SwapFree_kB (cwd $here)" >> "$out"
while :; do
  n=0; sum=0; max=0
  for p in $(pgrep -x abinit 2>/dev/null); do
    [ "$(readlink "/proc/$p/cwd" 2>/dev/null)" = "$here" ] || continue
    r=$(awk '/^VmRSS:/ {print $2}' "/proc/$p/status" 2>/dev/null)
    [ -n "$r" ] || continue
    n=$((n + 1)); sum=$((sum + r)); [ "$r" -gt "$max" ] && max=$r
  done
  m=$(awk '/^(MemAvailable|SwapTotal|SwapFree):/ {printf " %s", $2}' /proc/meminfo)
  echo "$(date -u +%FT%TZ) $n $sum $max$m" >> "$out"
  sleep "$dt"
done
