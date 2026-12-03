#!/usr/bin/env bash
# run_m1.sh CASE NP SRCDIR -- one M1 validation run of the ABINIT 10.8.3 optic build on msi (PLAN_2026-11-16 §3).
# Makes $B/runs/CASE/ with links to the md5-checked EVK/GSR files in SRCDIR, copies inputs/CASE.in (MD5SUMS.txt
# checked) and runs the validated binary (md5 c038e3cd...) on NP MPI ranks, 1 thread. Records run_meta.txt (start/end,
# load, CPU package temperature, completion, wall, max RSS), mem_samples.txt (every 30 s: summed optic RSS,
# MemAvailable, SwapFree, package temperature) and CASE.time (GNU time -v).
set -u
B=/data/runs/validation/optic1083/m1
O=/data/build/abinit1083/abinit-10.8.3/build/src/98_main/optic
E=/data/miniforge3/envs/abinit1083
export PATH=$E/bin:$PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
case=$1; np=$2; src=$3; d=$B/runs/$case
[ "$(md5sum < $O | cut -d' ' -f1)" = c038e3cdad60fb1fe4c3d62fb62951ec ] || { echo "optic binary md5 changed"; exit 3; }
want=$(awk -v f="$case.in" '$2==f{print $1}' $B/inputs/MD5SUMS.txt)
[ -n "$want" ] && [ "$(md5sum < $B/inputs/$case.in | cut -d' ' -f1)" = "$want" ] || { echo "input md5 mismatch $case"; exit 4; }
mkdir -p "$d"; cd "$d" || exit 2
for f in ddk_xo_EVK.nc ddk_yo_EVK.nc ddk_zo_EVK.nc nscf_fullbzo_GSR.nc; do ln -sf "$src/$f" "$f"; done
cp -f "$B/inputs/$case.in" .
pkg() { for z in /sys/class/thermal/thermal_zone*; do [ "$(cat $z/type)" = x86_pkg_temp ] && echo "$(( $(cat $z/temp) / 1000 ))C"; done; }
{
  echo "start $(date -u +%FT%TZ) host $(hostname) case $case np $np input md5 $want src $src"
  echo "optic $O (md5 c038e3cdad60fb1fe4c3d62fb62951ec) mpiexec $(command -v mpiexec)"
  echo "before: load $(cut -d' ' -f1-3 /proc/loadavg) pkg_temp $(pkg) MemAvailable $(awk '/MemAvailable/{print $2}' /proc/meminfo) kB"
} > run_meta.txt
(
  echo "# UTC  optic_RSS_sum_kB  MemAvailable_kB  SwapFree_kB  pkg_temp"
  while sleep 30; do
    rss=$(ps -C optic -o rss= 2>/dev/null | awk '{s+=$1} END{print s+0}')
    echo "$(date -u +%FT%TZ) $rss $(awk '/MemAvailable/{print $2}' /proc/meminfo) $(awk '/SwapFree/{print $2}' /proc/meminfo) $(pkg)"
  done
) > mem_samples.txt 2>&1 &
sp=$!
/usr/bin/time -v -o "$case.time" mpiexec -n "$np" "$O" "$case.in" > "$case.log" 2>&1
rc=$?
kill $sp 2>/dev/null
{
  echo "end $(date -u +%FT%TZ) rc $rc"
  echo "after: load $(cut -d' ' -f1-3 /proc/loadavg) pkg_temp $(pkg)"
  echo "wall $(grep -m1 'Elapsed (wall' "$case.time" | awk '{print $NF}') maxrss_kB(largest rank) $(grep -m1 'Maximum resident' "$case.time" | awk '{print $NF}') peak_sum_rss_kB(30 s samples) $(awk 'NR>1 && $2>m{m=$2} END{print m+0}' mem_samples.txt)"
  grep -q 'Calculation completed' "$case.log" && echo "status: Calculation completed" || echo "status: NOT completed"
} >> run_meta.txt
grep -q 'Calculation completed' "$case.log" || exit 1
exit $rc
