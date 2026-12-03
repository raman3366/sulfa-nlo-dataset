#!/usr/bin/env bash
# run_optic_msi.sh TAG -- one optic run of the KDP_a_Fdd2 anti-resonant test on msi, started by sulfa-queue
# ($MPIRUN from the runner: 1 MPI rank, 1 thread). Makes /data/runs/validation/antiresonant_kdpa/TAG/ with links to the
# md5-checked EVK/GSR copies in ../ref_in/, copies ../inputs/optic_kdpa_hse_TAG.in, and records run_meta.txt
# (start/end, host, load, CPU package temperature, completion), mem_samples.txt (every 60 s: optic RSS, MemAvailable,
# package temperature, mean core MHz) and time_v.txt (GNU time -v: wall time, max RSS).
set -u
B=/data/runs/validation/antiresonant_kdpa
tag=$1; inp=optic_kdpa_hse_$tag.in; base=${inp%.in}; d=$B/$tag
mkdir -p "$d"; cd "$d" || exit 2
for f in ddk_xo_EVK.nc ddk_yo_EVK.nc ddk_zo_EVK.nc nscf_fullbzo_GSR.nc; do ln -sf ../ref_in/$f $f; done
cp -f "$B/inputs/$inp" .
pkg() { for z in /sys/class/thermal/thermal_zone*; do [ "$(cat $z/type)" = x86_pkg_temp ] && echo "$(( $(cat $z/temp) / 1000 ))C"; done; }
{
  echo "start $(date -u +%FT%TZ) host $(hostname) input $inp md5 $(md5sum < "$inp" | cut -d' ' -f1)"
  echo "optic: $(command -v optic)  MPIRUN: ${MPIRUN:-unset}  OMP_NUM_THREADS=${OMP_NUM_THREADS:-unset}"
  echo "before: load $(cut -d' ' -f1-3 /proc/loadavg) pkg_temp $(pkg) MemAvailable $(awk '/MemAvailable/{print $2}' /proc/meminfo) kB"
} > run_meta.txt
(
  echo "# UTC  optic_RSS_kB  MemAvailable_kB  pkg_temp  mean_MHz"
  while sleep 60; do
    rss=$(ps -C optic -o rss= 2>/dev/null | awk '{s+=$1} END{print s+0}')
    echo "$(date -u +%FT%TZ) $rss $(awk '/MemAvailable/{print $2}' /proc/meminfo) $(pkg) $(awk '/MHz/{s+=$4;n++} END{printf "%.0f", s/n}' /proc/cpuinfo)"
  done
) > mem_samples.txt 2>&1 &
sp=$!
/usr/bin/time -v -o time_v.txt $MPIRUN optic "$inp" > "$base.log" 2>&1
rc=$?
kill $sp 2>/dev/null
{
  echo "end $(date -u +%FT%TZ) rc $rc"
  echo "after: load $(cut -d' ' -f1-3 /proc/loadavg) pkg_temp $(pkg)"
  echo "wall $(grep -m1 'Elapsed (wall' time_v.txt | awk '{print $NF}') maxrss_kB $(grep -m1 'Maximum resident' time_v.txt | awk '{print $NF}')"
  grep -q 'Calculation completed' "$base.log" && echo "status: Calculation completed" || echo "status: NOT completed"
} >> run_meta.txt
grep -q 'Calculation completed' "$base.log" || exit 1
exit $rc
